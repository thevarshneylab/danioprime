"""A single entry point for the browser build and standalone HTTP server.

The web UI runs this package unmodified under Pyodide (CPython on WebAssembly)
for GitHub Pages static hosting, or natively via ``danioprime serve`` on Cloud
Run / self-hosted servers. Both paths execute the exact same :func:`run`
contract so behaviour is identical everywhere.

All of the glue between a form's worth of strings and the design API lives here
rather than in JavaScript, for one reason: this is the layer most likely to
contain bugs, and here it is reachable by the normal test suite. ``index.html``
only has to hand :func:`run` a dict and render what comes back.
"""

from __future__ import annotations

import json
import traceback
from typing import Any

from .annotation.gtf import canonical_transcript, find_transcripts, parse_annotation
from .assays.arms import design_arms
from .assays.dcaps import design_caps, design_dcaps
from .assays.geneweld import design_geneweld_donor
from .assays.genotyping import design_genotyping, design_junction_pcr
from .assays.hcr import HCR_AMPLIFIERS, design_hcr_probes
from .assays.insitu import design_insitu
from .assays.migrate import audit_primer_pairs, parse_primer_pairs_text
from .assays.multiplex import MultiplexLocus, design_multiplex
from .assays.qpcr import design_qpcr
from .assays.tails import (
    RIBOPROBE_SCHEMES,
    SCHEME_DESCRIPTIONS,
    TAIL_SCHEMES,
    TAILS,
    OrderItem,
    apply_custom_tails,
    pcr_setup_summary,
    reaction_plan,
    tail_style,
)
from .config import PRESET_DESCRIPTIONS, DesignParams, get_preset
from .controls import list_verified_controls
from .design.pipeline import DesignRequest, DesignResult, run_design
from .design.regions import Interval, IntervalSet
from .errors import DanioPrimeError
from .genome.ohnologs import VERIFIED_ZEBRAFISH_OHNOLOG_PAIRS
from .genome.remote import ZEBRAFISH_ASSEMBLIES
from .report.export import (
    build_features_from_design,
    format_crispresso2_batch,
    format_genbank,
)
from .report.writers import (
    format_text,
    result_to_dict,
    write_crispresso_sheet,
    write_idt_plate,
    write_order_sheet,
    write_tsv,
)
from .sequence import SeqRecord, _apply_softmask_case, normalise, parse_fasta, soft_mask_runs
from .specificity.paralog import ParalogPanel, assess_pair, assess_primer
from .thermo.nn import SaltConditions
from .thermo.polymerase import list_polymerases
from .variants.dual_strain import (
    DualStrainComparison,
    compare_strain_loci,
    proof_pair_against_strain,
)
from .variants.vcf import parse_mask_text

MODES = (
    "genotype",
    "qpcr",
    "dcaps",
    "arms",
    "insitu",
    "hcr",
    "junction",
    "multiplex",
    "migrate",
    "batch",
    "design",
    "check",
)

#: Fields of :class:`DesignParams` the UI is allowed to override directly.
TUNABLE = (
    "min_length", "opt_length", "max_length",
    "min_tm", "opt_tm", "max_tm", "max_pair_tm_difference",
    "min_gc", "max_gc",
    "min_product_size", "opt_product_size", "max_product_size",
    "require_gc_clamp", "max_poly_x", "max_pairs",
)

_INT_FIELDS = frozenset(
    {
        "min_length", "opt_length", "max_length", "min_product_size",
        "opt_product_size", "max_product_size", "require_gc_clamp",
        "max_poly_x", "max_pairs",
    }
)


def parse_sequences(text: str, *, default_name: str = "input") -> list[SeqRecord]:
    """Read pasted text as FASTA if it has a header, else as a bare sequence.

    Preserves soft-masked (lower-case) repeat intervals on both FASTA and bare
    sequence inputs so repeat avoidance works consistently everywhere.
    """
    text = (text or "").strip()
    if not text:
        return []
    if text.lstrip().startswith(">"):
        records = list(parse_fasta(text.splitlines()))
        if not records:
            raise DanioPrimeError("the text starts with '>' but holds no FASTA records")
        empty = [r.name or "(unnamed)" for r in records if not r.seq]
        if empty:
            raise DanioPrimeError(
                "these FASTA records have a header but no sequence: " + ", ".join(empty)
            )
        return records
    raw_compact = "".join(text.split())
    return [
        SeqRecord(
            name=default_name,
            seq=normalise(text),
            softmask=soft_mask_runs(raw_compact),
        )
    ]


def parse_one_sequence(text: str, *, what: str, default_name: str = "input") -> SeqRecord:
    records = parse_sequences(text, default_name=default_name)
    if not records:
        raise DanioPrimeError(f"no {what} supplied")
    if len(records) > 1:
        raise DanioPrimeError(
            f"{what} holds {len(records)} sequences; paste only one "
            f"(the first is '{records[0].name}')"
        )
    return records[0]


def build_params(payload: dict[str, Any]) -> DesignParams:
    """Preset plus whatever overrides the form supplied."""
    preset = payload.get("preset") or ""
    params = get_preset(preset) if preset and preset != "default" else DesignParams()

    overrides: dict[str, Any] = {}
    for key, value in (payload.get("overrides") or {}).items():
        if key not in TUNABLE:
            raise DanioPrimeError(f"parameter {key!r} cannot be set from the web form")
        if value in (None, ""):
            continue
        overrides[key] = int(value) if key in _INT_FIELDS else float(value)

    if payload.get("strict_specificity"):
        overrides["reject_paralog_priming"] = True
    if payload.get("allow_paralog_amplicon"):
        overrides["reject_paralog_amplicon"] = False
    if payload.get("reject_variant_overlap"):
        overrides["reject_variant_overlap"] = True

    cond = payload.get("conditions") or {}
    if cond:
        base = params.conditions
        overrides["conditions"] = SaltConditions(
            monovalent_mM=float(cond.get("monovalent", base.monovalent_mM)),
            divalent_mM=float(cond.get("divalent", base.divalent_mM)),
            dntp_mM=float(cond.get("dntp", base.dntp_mM)),
            primer_nM=float(cond.get("primer", base.primer_nM)),
            dmso_pct=float(cond.get("dmso", base.dmso_pct)),
        )

    params = params.replace(**overrides) if overrides else params
    params.validate()
    return params


def build_panel(payload: dict[str, Any]) -> ParalogPanel | None:
    records = parse_sequences(payload.get("avoid") or "", default_name="avoid")
    if not records:
        return None
    for i, rec in enumerate(records, 1):
        if rec.name == "avoid" and len(records) == 1:
            rec.name = "avoid-panel"
        elif not rec.name:
            rec.name = f"avoid{i}"
    return ParalogPanel(records=records)


def build_softmask(record: SeqRecord, payload: dict[str, Any]) -> IntervalSet:
    """Return soft-mask intervals unless explicitly disabled."""
    if payload.get("ignore_softmask") or payload.get("respect_softmask") is False:
        return IntervalSet()
    if not record.softmask:
        return IntervalSet()
    return IntervalSet(Interval(a, b) for a, b in record.softmask)


def build_variants_and_dual_strain(
    template: SeqRecord, payload: dict[str, Any]
) -> tuple[IntervalSet, list[str], SeqRecord | None, DualStrainComparison | None]:
    """Parse pasted VCF/BED variants and optional secondary-strain locus for TU x AB proofing."""
    notes: list[str] = []
    mask = IntervalSet()

    raw_variants = (payload.get("variants") or "").strip()
    if raw_variants:
        strains_raw = payload.get("strain") or ""
        samples = (
            [s.strip() for s in str(strains_raw).replace(",", " ").split() if s.strip()]
            if isinstance(strains_raw, str)
            else list(strains_raw)
        )
        offset = int(payload.get("template_offset") or 0)
        pad = int(payload.get("variant_pad") or 0)
        v_mask, v_list = parse_mask_text(
            raw_variants,
            chrom=(payload.get("variant_chrom") or None),
            samples=samples or None,
            heterozygous_only=bool(payload.get("heterozygous_only")),
            offset=offset,
            pad=pad,
        )
        mask = mask.union(v_mask)
        if v_list:
            notes.append(f"Masked {len(v_list)} VCF variant(s) ({v_mask.total_length} bp).")
        elif v_mask.total_length:
            notes.append(f"Masked {len(v_mask)} BED interval(s) ({v_mask.total_length} bp).")

    secondary: SeqRecord | None = None
    comparison: DualStrainComparison | None = None
    sec_text = (payload.get("secondary_template") or "").strip()
    if sec_text:
        secondary = parse_one_sequence(
            sec_text, what="secondary strain template", default_name="GRCz13ab"
        )
        comparison = compare_strain_loci(template, secondary)
        if payload.get("mask_strain_diffs", True):
            mask = mask.union(comparison.mask)
        notes.append(comparison.summary())
    return mask, notes, secondary, comparison


def _tail_fields(primer: Any, prefix: str) -> dict[str, Any]:
    """Enough for the page to draw the tail without knowing the palette."""
    if not primer.tail:
        return {f"{prefix}_tail": "", f"{prefix}_tail_len": 0}
    style = tail_style(primer.tail_name or "")
    return {
        f"{prefix}_tail": primer.tail_name,
        f"{prefix}_tail_len": len(primer.tail),
        f"{prefix}_tail_light": style.light,
        f"{prefix}_tail_dark": style.dark,
    }


def _tail_shift(scheme: str, *, custom_forward: str = "", custom_reverse: str = "") -> int:
    if scheme == "custom":
        f = "".join(custom_forward.split())
        r = "".join(custom_reverse.split())
        return len(f) + len(r)
    mapping = TAIL_SCHEMES.get(scheme) or {}
    return sum(len(TAILS[t].seq) for t in mapping.values() if t in TAILS)


def _pair_rows(
    result: DesignResult, *, secondary: SeqRecord | None = None
) -> list[dict[str, Any]]:
    """Flat, display-ready rows; the UI should not have to walk nested dicts."""
    rows: list[dict[str, Any]] = []
    params = result.request.params
    masked_template = _apply_softmask_case(result.template.seq, result.template.softmask)
    for pair in result.pairs:
        amp_seq = masked_template[pair.forward.start : pair.reverse.end]
        row: dict[str, Any] = {
            "name": pair.name,
            # Annotated, not ordered: what is shown marks the tail in lower case.
            "forward": pair.forward.annotated_seq,
            "reverse": pair.reverse.annotated_seq,
            # Pure uppercase sequences ready to paste into oligo vendor portals.
            "forward_ordered": pair.forward.ordered_seq.upper(),
            "reverse_ordered": pair.reverse.ordered_seq.upper(),
            "forward_len": len(pair.forward.ordered_seq),
            "reverse_len": len(pair.reverse.ordered_seq),
            "forward_anneal_len": pair.forward.length,
            "reverse_anneal_len": pair.reverse.length,
            "forward_start": pair.forward.start,
            "forward_end": pair.forward.end,
            "reverse_start": pair.reverse.start,
            "reverse_end": pair.reverse.end,
            **_tail_fields(pair.forward, "forward"),
            **_tail_fields(pair.reverse, "reverse"),
            "product_size": pair.product_size,
            "amplicon_seq": amp_seq,
            "amplicon_start": pair.forward.start + 1,
            "amplicon_end": pair.reverse.end,
            "forward_tm": round(pair.forward.tm, 1),
            "reverse_tm": round(pair.reverse.tm, 1),
            "tm_diff": round(pair.tm_difference, 1),
            "forward_gc": round(pair.forward.gc),
            "reverse_gc": round(pair.reverse.gc),
            "forward_pos": pair.forward.footprint.as_one_based(),
            "reverse_pos": pair.reverse.footprint.as_one_based(),
            "hetero_dimer_dg": round(pair.hetero_dimer_dg, 1),
            "softmask_pct": round(
                100.0 * max(pair.forward.softmask_fraction, pair.reverse.softmask_fraction), 1
            ),
            "variants_overlapping": (
                pair.forward.variants_overlapping + pair.reverse.variants_overlapping
            ),
            "specific": pair.is_specific,
            "penalty": round(pair.penalty, 2),
            "penalty_terms": {k: round(v, 2) for k, v in pair.penalty_terms.items()},
            "notes": list(pair.notes)
            + [f"forward: {n}" for n in pair.forward.notes]
            + [f"reverse: {n}" for n in pair.reverse.notes],
            "spans_junction": (
                pair.forward.spans_junction
                if pair.forward.spans_junction is not None
                else pair.reverse.spans_junction
            ),
        }
        if secondary is not None:
            ds = proof_pair_against_strain(
                pair.forward.seq,
                pair.reverse.seq,
                secondary,
                expected_size=pair.product_size,
                rules=result.request.priming_rules(),
                conditions=params.conditions,
            )
            row["dual_strain"] = ds
            row["notes"].append(f"dual-strain ({secondary.name}): {ds['verdict']}")
        rows.append(row)
    return rows


def _package_result(
    result: DesignResult,
    *,
    tails: str = "none",
    custom_forward_tail: str = "",
    custom_reverse_tail: str = "",
    cut_site: int | None = None,
    sgrna_label: str = "",
    sgrna_seq: str = "",
    extra: dict[str, Any] | None = None,
    tables: list[dict[str, Any]] | None = None,
    secondary: SeqRecord | None = None,
    comparison: DualStrainComparison | None = None,
    extra_notes: list[str] | None = None,
) -> dict[str, Any]:
    plan = None
    if result.pairs and tails == "custom":
        plan = apply_custom_tails(
            result.pairs,
            forward_tail=custom_forward_tail,
            reverse_tail=custom_reverse_tail,
        )
    elif result.pairs and tails and tails != "none":
        plan = reaction_plan(result.pairs, scheme=tails)
    else:
        all_items = reaction_plan(result.pairs, scheme="none").oligos if result.pairs else []
    pair_rows = _pair_rows(result, secondary=secondary)

    merged_extra = dict(extra or {})
    if comparison is not None:
        merged_extra["dual_strain_comparison"] = comparison.to_dict()
    if extra_notes:
        merged_extra["mask_notes"] = list(extra_notes)

    tail_shift = _tail_shift(
        tails,
        custom_forward=custom_forward_tail,
        custom_reverse=custom_reverse_tail,
    )
    viz: dict[str, Any] = {
        "template_name": result.template.name,
        "template_length": len(result.template.seq),
        "softmask": [[iv.start, iv.end] for iv in result.request.softmask][:250],
        "variants": [[iv.start, iv.end] for iv in result.request.variants][:250],
        "targets": [[iv.start, iv.end] for iv in result.request.targets][:50],
        "excluded": [[iv.start, iv.end] for iv in result.request.excluded][:50],
        "junctions": list(result.request.junctions),
        "tail_shift": tail_shift,
        "tails": tails,
    }
    if cut_site is not None and 1 <= cut_site <= len(result.template.seq):
        viz["cut_site"] = int(cut_site)
        if sgrna_label:
            viz["sgrna_label"] = sgrna_label

    payload: dict[str, Any] = {
        "ok": True,
        "mode": result.request.context.get("assay", "design"),
        "report": format_text(result, verbose=True, show=len(result.pairs) or 1),
        "pairs": pair_rows,
        "warnings": list(result.warnings),
        "stats": {
            "template": result.template.name,
            "template_length": len(result.template.seq),
            "forward_candidates": result.stats.get("forward_candidates", 0),
            "reverse_candidates": result.stats.get("reverse_candidates", 0),
            "softmask_bases": result.request.softmask.total_length,
            "masked_variant_positions": result.request.variants.total_length,
        },
        "diagnosis": result.diagnosis(),
        "tsv": write_tsv(result.pairs),
        "json": json.dumps(result_to_dict(result, extra=merged_extra or None), indent=2),
        "tables": list(tables or []),
        "viz": viz,
    }
    if result.pairs:
        oligos_for_plate = plan.oligos if plan else all_items
        payload["idt_plate"] = write_idt_plate(oligos_for_plate)
        payload["crispresso_sheet"] = write_crispresso_sheet(result.pairs, result.template.seq)
        payload["crispresso_batch"] = format_crispresso2_batch(
            [
                {
                    "name": pair.name,
                    "amplicon_seq": pair.amplicon_seq(result.template.seq).upper(),
                    "guide_seq": sgrna_seq,
                }
                for pair in result.pairs[:10]
            ]
        )
        snps_for_gb = (
            [
                {"pos": d.start + 1, "ref": d.primary_allele, "alt": d.secondary_allele}
                for d in comparison.differences
            ]
            if comparison is not None and comparison.differences
            else []
        )
        sgrna_feat = (
            {
                "start": max(1, cut_site - 10),
                "end": min(len(result.template.seq), cut_site + 10),
                "strand": "+",
                "pam": sgrna_label or "Cas9",
                "cut": cut_site,
            }
            if cut_site is not None and 1 <= cut_site <= len(result.template.seq)
            else None
        )
        gb_feats = build_features_from_design(
            result.template.seq,
            pairs=pair_rows,
            top_n=3,
            targets=[(iv.start, iv.end) for iv in result.request.targets],
            sgrna_match=sgrna_feat,
            snps=snps_for_gb,
            softmask=[(iv.start, iv.end) for iv in result.request.softmask],
        )
        payload["genbank"] = format_genbank(
            result.template.name,
            result.template.seq,
            definition=result.template.description or f"{result.template.name} ({payload['mode']})",
            features=gb_feats,
        )
        best = result.pairs[0]
        payload["pcr_setup"] = pcr_setup_summary(
            0.5 * (best.forward.tm + best.reverse.tm),
            scheme=tails or "none",
            product_size=best.product_size,
        )
    if plan:
        payload["order_sheet"] = write_order_sheet(plan.oligos)
        payload["order_notes"] = list(plan.notes)
        payload["order_scheme"] = f"{plan.scheme} - {SCHEME_DESCRIPTIONS.get(plan.scheme, '')}"
    if merged_extra:
        payload["extra"] = merged_extra
    if comparison is not None and comparison.differences:
        payload["tables"].append(
            {
                "title": f"Dual-strain differences ({comparison.primary_name} vs {comparison.secondary_name})",
                "columns": ["position", "kind", comparison.primary_name, comparison.secondary_name],
                "rows": [
                    [d.start + 1, d.kind, d.primary_allele, d.secondary_allele]
                    for d in comparison.differences[:40]
                ],
            }
        )
    return payload


def interval_specs(payload: dict[str, Any], key: str) -> IntervalSet:
    """Intervals from a form field, accepting a list or a loose string."""
    raw = payload.get(key) or []
    if isinstance(raw, str):
        raw = [piece.strip() for piece in raw.replace(",", " ").split() if piece.strip()]
    return IntervalSet.from_specs(raw) if raw else IntervalSet()


def _parse_int_list(raw: Any) -> list[int]:
    if raw is None:
        return []
    if isinstance(raw, (list, tuple)):
        return [int(x) for x in raw if str(x).strip().lstrip("-").isdigit()]
    return [
        int(tok)
        for tok in str(raw).replace(",", " ").split()
        if tok.strip().lstrip("-").isdigit()
    ]


def _parse_cut_site(payload: dict[str, Any]) -> tuple[int | None, str]:
    raw = payload.get("cut_site")
    label = str(payload.get("sgrna_label") or "").strip()[:64]
    if raw is None or str(raw).strip() == "":
        return None, label
    try:
        pos = int(str(raw).strip())
        return (pos if pos >= 1 else None), label
    except ValueError:
        return None, label


def _mode_genotype(payload: dict[str, Any]) -> dict[str, Any]:
    template = parse_one_sequence(payload.get("template"), what="template", default_name="locus")
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(template, payload)
    variants, mask_notes, secondary, comparison = build_variants_and_dual_strain(template, payload)
    tails = payload.get("tails") or "none"
    custom_f = str(payload.get("custom_forward_tail") or "")
    custom_r = str(payload.get("custom_reverse_tail") or "")
    cut_site, sgrna_label = _parse_cut_site(payload)
    sgrna_seq = str(payload.get("sgrna") or "").strip().upper()
    is_fluor = (payload.get("preset") == "genotyping-fluorescent") or (tails == "fluorescent")

    design = design_genotyping(
        template,
        params,
        targets=interval_specs(payload, "targets"),
        excluded=interval_specs(payload, "exclude"),
        panel=panel,
        variants=variants,
        softmask=softmask,
        tails="none" if tails == "custom" else tails,
        is_fluorescent=is_fluor,
        name=payload.get("name") or None,
    )
    shift = _tail_shift(tails, custom_forward=custom_f, custom_reverse=custom_r)
    tables = []
    if design.allele_sizes:
        has_shift = shift > 0
        if has_shift:
            tables.append(
                {
                    "title": "Predicted allele sizes (best pair)",
                    "columns": [
                        "allele",
                        "amplicon (bp)",
                        "tailed peak (bp)",
                        "resolvable on a gel",
                    ],
                    "rows": [
                        [
                            r["allele"],
                            r["size"],
                            r["size"] + shift,
                            "yes" if r["resolvable_on_gel"] else "no (use capillary)",
                        ]
                        for r in design.allele_sizes
                    ],
                }
            )
        else:
            tables.append(
                {
                    "title": "Predicted allele sizes (best pair)",
                    "columns": ["allele", "size (bp)", "resolvable on a gel"],
                    "rows": [
                        [r["allele"], r["size"], "yes" if r["resolvable_on_gel"] else "no"]
                        for r in design.allele_sizes
                    ],
                }
            )
    return _package_result(
        design.result,
        tails=tails,
        custom_forward_tail=custom_f,
        custom_reverse_tail=custom_r,
        cut_site=cut_site,
        sgrna_label=sgrna_label,
        sgrna_seq=sgrna_seq,
        extra=design.to_dict(),
        tables=tables,
        secondary=secondary,
        comparison=comparison,
        extra_notes=mask_notes,
    )


def _mode_qpcr(payload: dict[str, Any]) -> dict[str, Any]:
    transcript = parse_one_sequence(
        payload.get("template"), what="transcript", default_name="transcript"
    )
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(transcript, payload)
    variants, mask_notes, secondary, comparison = build_variants_and_dual_strain(transcript, payload)

    model = None
    gtf_text = (payload.get("gtf") or "").strip()
    if gtf_text:
        transcripts = parse_annotation(gtf_text.splitlines())
        if not transcripts:
            raise DanioPrimeError("no exon features with a transcript identifier in that GTF")
        wanted = (payload.get("transcript_id") or "").strip()
        if wanted:
            hits = find_transcripts(transcripts, wanted)
            if not hits:
                raise DanioPrimeError(
                    f"no transcript matching {wanted!r}; the GTF has: "
                    + ", ".join(sorted(transcripts)[:8])
                )
            model = hits[0] if len(hits) == 1 else canonical_transcript(hits)
        else:
            model = canonical_transcript(transcripts.values())

    junctions = tuple(
        int(j) for j in (payload.get("junctions") or []) if str(j).strip() not in ("", "None")
    )
    design = design_qpcr(
        transcript,
        params,
        junctions=junctions,
        transcript_model=model,
        require_junction_spanning=bool(payload.get("require_junction_spanning")),
        junction_flank=int(payload.get("junction_flank") or 60),
        panel=panel,
        variants=variants,
        softmask=softmask,
        name=payload.get("name") or None,
    )
    tables = []
    if design.assessment:
        tables.append(
            {
                "title": "Genomic-DNA protection",
                "columns": ["pair", "protection", "mechanism"],
                "rows": [[r["pair"], r["protection"], r["mechanism"]] for r in design.assessment],
            }
        )
    return _package_result(
        design.result,
        tails=payload.get("tails") or "none",
        extra=design.to_dict(),
        tables=tables,
        secondary=secondary,
        comparison=comparison,
        extra_notes=mask_notes,
    )


def _mode_dcaps(payload: dict[str, Any]) -> dict[str, Any]:
    template = parse_one_sequence(payload.get("template"), what="template", default_name="locus")
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(template, payload)
    variants, mask_notes, _secondary, comparison = build_variants_and_dual_strain(template, payload)

    position = payload.get("variant_position")
    base = (payload.get("variant_base") or "").strip().upper()
    if position in (None, ""):
        raise DanioPrimeError("supply the variant position (1-based)")
    if not base:
        raise DanioPrimeError("supply the variant base (A, C, G or T)")

    pos0 = int(position) - 1
    max_assays = int(payload.get("max_assays") or 8)
    cut_allele = payload.get("cut_allele") or "variant"
    bystanders = [p - 1 for p in _parse_int_list(payload.get("bystanders")) if p > 0]

    # Check for 0-mismatch natural CAPS (RFLP) sites first — balanced agarose bands!
    caps_assays = []
    try:
        caps_assays = design_caps(
            template,
            pos0,
            base,
            params,
            cut_allele="either",
            panel=panel,
            variants=variants,
            softmask=softmask,
            bystander_positions=bystanders,
            max_assays=min(5, max_assays),
            name=payload.get("name") or None,
        )
    except DanioPrimeError:
        caps_assays = []

    assays = design_dcaps(
        template,
        pos0,
        base,
        params,
        cut_allele=cut_allele,
        max_introduced_mismatches=int(payload.get("max_introduced_mismatches") or 2),
        min_mismatch_offset=int(payload.get("min_mismatch_offset") or 1),
        max_assays=max_assays,
        panel=panel,
        variants=variants,
        softmask=softmask,
        bystander_positions=bystanders,
        name=payload.get("name") or None,
    )

    ref = template.seq[pos0]
    lines = [
        f"CAPS / dCAPS design on {template.name} ({len(template.seq):,} nt)",
        f"  variant: position {position} {ref}>{base}, creating a site in the {cut_allele} allele",
    ]
    if caps_assays:
        lines.append(
            f"  natural CAPS (0 mismatches needed): {len(caps_assays)} assay(s) found!"
        )
    lines += ["", f"{len(assays)} dCAPS assay(s):"]

    rows = []
    for a in assays:
        d = a.dcaps_primer
        ref_only, var_only = a.diagnostic_bands
        lines += [
            "",
            f"  {a.name}  {d.enzyme.name} ({d.enzyme.display})  "
            f"{d.mismatches} introduced mismatch(es)  product {a.product_size} bp",
            f"    dCAPS primer ({d.orientation})  {d.seq}  (duplex Tm {d.mismatch_tm:.1f}C)",
            f"    template was              {d.template_seq}",
            f"    mismatch {d.nearest_mismatch_to_3p} nt from the 3' end",
            f"    partner primer ({a.partner.orientation})  {a.partner.seq}",
            f"    digest: reference {sorted(a.reference_fragments, reverse=True)} bp  "
            f"variant {sorted(a.variant_fragments, reverse=True)} bp",
            f"    diagnostic bands: reference-only {sorted(ref_only, reverse=True)}, "
            f"variant-only {sorted(var_only, reverse=True)}",
        ]
        lines += [f"    - {n}" for n in a.notes]
        rows.append(
            [
                a.name,
                d.enzyme.name,
                d.enzyme.display,
                d.orientation,
                d.seq,
                d.mismatches,
                a.partner.seq,
                a.product_size,
                "/".join(str(x) for x in sorted(a.reference_fragments, reverse=True)),
                "/".join(str(x) for x in sorted(a.variant_fragments, reverse=True)),
            ]
        )

    tables: list[dict[str, Any]] = [
        {
            "title": "dCAPS assays",
            "columns": [
                "assay", "enzyme", "site", "orient", "dCAPS primer", "mismatches",
                "partner primer", "product", "reference bands", "variant bands",
            ],
            "rows": rows,
        }
    ]
    if caps_assays:
        tables.append(
            {
                "title": "Natural CAPS / RFLP assays (0 primer mismatches needed!)",
                "columns": [
                    "assay", "enzyme", "site", "cuts", "forward primer", "reverse primer",
                    "product", "reference bands", "variant bands",
                ],
                "rows": [
                    [
                        c.name,
                        c.enzyme.name,
                        c.enzyme.display,
                        c.cut_allele,
                        c.pair.forward.seq,
                        c.pair.reverse.seq,
                        c.product_size,
                        "/".join(str(x) for x in sorted(c.reference_fragments, reverse=True)),
                        "/".join(str(x) for x in sorted(c.variant_fragments, reverse=True)),
                    ]
                    for c in caps_assays
                ],
            }
        )

    best_digest = caps_assays[0] if caps_assays else assays[0]
    order_items = []
    for c in caps_assays:
        order_items.append({"name": f"{c.name}_F", "sequence": c.pair.forward.seq, "note": f"CAPS {c.enzyme.name}"})
        order_items.append({"name": f"{c.name}_R", "sequence": c.pair.reverse.seq, "note": f"CAPS {c.enzyme.name}"})
    for a in assays:
        order_items.append({"name": f"{a.name}_dCAPS_{a.dcaps_primer.orientation}", "sequence": a.dcaps_primer.seq, "note": f"dCAPS {a.dcaps_primer.enzyme.name} ({a.dcaps_primer.mismatches}mm)"})
        order_items.append({"name": f"{a.name}_partner_{a.partner.orientation}", "sequence": a.partner.seq, "note": "dCAPS partner"})

    payload_out: dict[str, Any] = {
        "ok": True,
        "mode": "dcaps",
        "report": "\n".join(lines),
        "pairs": [],
        "warnings": list(mask_notes),
        "stats": {
            "template": template.name,
            "template_length": len(template.seq),
            "natural_caps_count": len(caps_assays),
            "dcaps_count": len(assays),
        },
        "diagnosis": "",
        "tables": tables,
        "idt_plate": write_idt_plate(order_items),
        "extra": {
            "caps_assays": [c.to_dict() for c in caps_assays],
            "digest_preview": {
                "kind": "CAPS" if caps_assays else "dCAPS",
                "name": best_digest.name,
                "enzyme": best_digest.enzyme.name if caps_assays else best_digest.dcaps_primer.enzyme.name,
                "product_size": best_digest.product_size,
                "ref_bands": sorted(best_digest.reference_fragments, reverse=True),
                "var_bands": sorted(best_digest.variant_fragments, reverse=True),
                "het_bands": sorted(
                    set(best_digest.reference_fragments) | set(best_digest.variant_fragments),
                    reverse=True,
                ),
            },
            **(
                {"dual_strain_comparison": comparison.to_dict()}
                if comparison is not None
                else {}
            ),
        },
        "json": json.dumps(
            {
                "assay": "dcaps",
                "template": {"name": template.name, "length": len(template.seq)},
                "variant": {
                    "position_1based": int(position),
                    "reference_base": ref,
                    "variant_base": base,
                },
                "caps_assays": [c.to_dict() for c in caps_assays],
                "assays": [a.to_dict() for a in assays],
            },
            indent=2,
        ),
    }
    header = [
        "assay", "enzyme", "site", "orientation", "dcaps_primer", "mismatches",
        "partner_primer", "product_size", "reference_fragments", "variant_fragments",
    ]
    payload_out["tsv"] = "\n".join(
        ["\t".join(header)] + ["\t".join(str(c) for c in r) for r in rows]
    )
    return payload_out


def _mode_arms(payload: dict[str, Any]) -> dict[str, Any]:
    template = parse_one_sequence(payload.get("template"), what="template", default_name="locus")
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(template, payload)
    variants, mask_notes, _secondary, comparison = build_variants_and_dual_strain(template, payload)

    position = payload.get("variant_position")
    base = (payload.get("variant_base") or "").strip().upper()
    if position in (None, ""):
        raise DanioPrimeError("supply the variant position (1-based)")
    if not base:
        raise DanioPrimeError("supply the variant base (A, C, G or T)")

    assays = design_arms(
        template,
        int(position) - 1,
        base,
        params,
        panel=panel,
        variants=variants,
        softmask=softmask,
        min_band_difference=int(payload.get("min_band_difference") or 50),
        max_assays=int(payload.get("max_assays") or 5),
        name=payload.get("name") or None,
    )

    ref = template.seq[int(position) - 1]
    lines = [
        f"Tetra-Primer ARMS-PCR design on {template.name} ({len(template.seq):,} nt)",
        f"  variant: position {position} {ref}>{base} (enzyme-free single-tube 4-primer gel assay)",
        "",
        f"{len(assays)} assay(s):",
    ]
    rows = []
    order_items = []
    for a in assays:
        lines += [
            "",
            f"  {a.name}  control={a.control_size} bp  WT={a.reference_size} bp  Mut={a.variant_size} bp  "
            f"Tm spread {a.tm_spread:.1f}C  worst dimer {a.worst_dimer_dg:.1f} kcal/mol",
            f"    Outer F (OF)           {a.outer_forward.seq}  ({a.outer_forward.tm:.1f}C)",
            f"    Outer R (OR)           {a.outer_reverse.seq}  ({a.outer_reverse.tm:.1f}C)",
            f"    Inner F ({a.inner_forward.allele_label:9s})  {a.inner_forward.seq}  ({a.inner_forward.tm:.1f}C)",
            f"    Inner R ({a.inner_reverse.allele_label:9s})  {a.inner_reverse.seq}  ({a.inner_reverse.tm:.1f}C)",
        ]
        lines += [f"    - {n}" for n in a.notes]
        rows.append(
            [
                a.name,
                a.outer_forward.seq,
                a.outer_reverse.seq,
                f"{a.inner_forward.seq} ({a.inner_forward.allele_label})",
                f"{a.inner_reverse.seq} ({a.inner_reverse.allele_label})",
                "/".join(str(x) for x in a.wt_bands),
                "/".join(str(x) for x in a.het_bands),
                "/".join(str(x) for x in a.mut_bands),
                f"{a.tm_spread:.1f}C",
            ]
        )
        order_items.extend(
            [
                {"name": f"{a.name}_OF", "sequence": a.outer_forward.seq, "note": "ARMS outer F (0.05-0.1 uM)"},
                {"name": f"{a.name}_OR", "sequence": a.outer_reverse.seq, "note": "ARMS outer R (0.05-0.1 uM)"},
                {"name": f"{a.name}_IF_{a.inner_forward.allele_label}", "sequence": a.inner_forward.seq, "note": "ARMS inner F (0.5 uM)"},
                {"name": f"{a.name}_IR_{a.inner_reverse.allele_label}", "sequence": a.inner_reverse.seq, "note": "ARMS inner R (0.5 uM)"},
            ]
        )

    best = assays[0]
    header = [
        "assay", "outer_F", "outer_R", "inner_F", "inner_R",
        "WT_bands", "Het_bands", "Mut_bands", "Tm_spread",
    ]
    return {
        "ok": True,
        "mode": "arms",
        "report": "\n".join(lines),
        "pairs": [],
        "warnings": list(mask_notes),
        "stats": {"template": template.name, "template_length": len(template.seq), "assays": len(assays)},
        "diagnosis": "",
        "tables": [
            {
                "title": "Tetra-Primer ARMS-PCR assays (single tube, no enzyme)",
                "columns": [
                    "assay", "Outer F", "Outer R", "Inner F", "Inner R",
                    "WT (bp)", "Het (bp)", "Mut (bp)", "Tm spread",
                ],
                "rows": rows,
            }
        ],
        "idt_plate": write_idt_plate(order_items),
        "extra": {
            "digest_preview": {
                "kind": "ARMS-PCR",
                "name": best.name,
                "enzyme": "No enzyme (4-primer PCR)",
                "product_size": best.control_size,
                "ref_bands": best.wt_bands,
                "het_bands": best.het_bands,
                "var_bands": best.mut_bands,
            },
            **(
                {"dual_strain_comparison": comparison.to_dict()}
                if comparison is not None
                else {}
            ),
        },
        "tsv": "\n".join(["\t".join(header)] + ["\t".join(str(c) for c in r) for r in rows]),
        "json": json.dumps(
            {
                "assay": "arms",
                "template": {"name": template.name, "length": len(template.seq)},
                "variant": {
                    "position_1based": int(position),
                    "reference_base": ref,
                    "variant_base": base,
                },
                "assays": [a.to_dict() for a in assays],
            },
            indent=2,
        ),
    }


def _mode_insitu(payload: dict[str, Any]) -> dict[str, Any]:
    template = parse_one_sequence(
        payload.get("template"), what="transcript", default_name="transcript"
    )
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(template, payload)
    variants, mask_notes, secondary, comparison = build_variants_and_dual_strain(template, payload)

    scheme = payload.get("scheme") or "riboprobe-t7"
    design = design_insitu(
        template,
        params,
        scheme=scheme,
        panel=panel,
        variants=variants,
        softmask=softmask,
        targets=interval_specs(payload, "targets"),
        sense_control=not payload.get("no_sense_control"),
        min_identity=float(payload.get("cross_hyb_identity") or 85.0) / 100.0,
        min_block=int(payload.get("cross_hyb_length") or 100),
        name=payload.get("name") or None,
    )

    out = _package_result(
        design.result,
        tails=scheme,
        extra=design.to_dict(),
        secondary=secondary,
        comparison=comparison,
        extra_notes=mask_notes,
    )
    if design.cross_hyb:
        out["tables"].append(
            {
                "title": "Probe cross-hybridisation (whole amplicon, not primer 3' ends)",
                "columns": ["pair", "cross-hybridises", "longest shared block", "verdict"],
                "rows": [
                    [
                        name,
                        "YES" if ch.will_cross_hybridise else "no",
                        (
                            f"{ch.worst.length} nt @ {100 * ch.worst.identity:.0f}% "
                            f"({ch.worst.subject})"
                            if ch.worst
                            else "none"
                        ),
                        ch.verdict(),
                    ]
                    for name, ch in design.cross_hyb.items()
                ],
            }
        )
    if design.sense:
        out["tables"].append(
            {
                "title": "Sense control — order as a separate PCR",
                "columns": ["oligo", "sequence", "length"],
                "rows": [[o.name, o.sequence, o.length] for o in design.sense.oligos],
            }
        )
    return out


def _mode_hcr(payload: dict[str, Any]) -> dict[str, Any]:
    transcript = parse_one_sequence(
        payload.get("template"), what="transcript", default_name="transcript"
    )
    panel = build_panel(payload)
    softmask = build_softmask(transcript, payload)
    variants, mask_notes, _secondary, comparison = build_variants_and_dual_strain(transcript, payload)

    design = design_hcr_probes(
        transcript,
        amplifier=payload.get("amplifier") or "B1",
        max_pairs=int(payload.get("max_probes") or 20),
        min_gc=float(payload.get("hcr_min_gc") or 37.0),
        max_gc=float(payload.get("hcr_max_gc") or 63.0),
        skip_5p=int(payload.get("skip_5p") or 0),
        targets=interval_specs(payload, "targets"),
        panel=panel,
        max_paralog_identity=float(payload.get("max_paralog_identity") or 76.0) / 100.0,
        variants=variants,
        softmask=softmask,
        pool_name=(payload.get("pool_name") or "").strip() or None,
    )

    lines = [
        f"HCR v3.0 split-initiator probes on {design.transcript_name} ({design.transcript_length:,} nt)",
        f"  amplifier: {design.amplifier}  |  oPool: {design.pool_name}",
        f"  selected {len(design.probes)} non-overlapping probe pair(s) ({2 * len(design.probes)} oligos)",
    ]
    if panel:
        lines.append(f"  ohnolog/paralog filter: avoid-panel screened ({len(panel)} sequence(s))")
    rows = []
    for p in design.probes:
        rows.append(
            [
                p.name,
                f"{p.start + 1}-{p.end}",
                p.odd_annotated,
                p.even_annotated,
                f"{p.odd_tm:.1f} / {p.even_tm:.1f}",
                f"{p.gc_percent:.0f}%",
                f"{100.0 * p.paralog_max_identity:.0f}%" if panel else "—",
            ]
        )
        lines.append(
            f"  {p.name} ({p.start + 1}-{p.end})  odd: {p.odd_annotated}  even: {p.even_annotated}"
        )

    opool = design.idt_opool_tsv()
    return {
        "ok": True,
        "mode": "hcr",
        "report": "\n".join(lines),
        "pairs": [],
        "warnings": list(design.warnings) + list(mask_notes),
        "stats": {
            "template": design.transcript_name,
            "template_length": design.transcript_length,
            **design.stats,
        },
        "diagnosis": "" if design.probes else (design.warnings[0] if design.warnings else ""),
        "tables": [
            {
                "title": f"HCR v3.0 {design.amplifier} probe pairs ({len(design.probes)} pairs = {2 * len(design.probes)} oligos)",
                "columns": [
                    "pair", "mRNA pos", "Odd probe P1 (5'->3')", "Even probe P2 (5'->3')",
                    "Tm (P1/P2)", "GC%", "paralog max id",
                ],
                "rows": rows,
            }
        ],
        "order_sheet": opool,
        "order_scheme": f"IDT oPool — {design.pool_name} (Choi et al. 2018 HCR v3.0 {design.amplifier})",
        "order_notes": [
            "Lower-case bases in the table above show the split-initiator overhang + 2-nt spacer; "
            "the IDT oPool download is upper case throughout and ready to paste into IDT's oPool spreadsheet.",
            "Order up to 33 pairs (66 oligos) per pool to stay in IDT's lowest-cost 50 pmol oPool tier.",
        ],
        "tsv": design.probe_tsv(),
        "json": json.dumps(design.to_dict(), indent=2),
        "viz": {
            "template_name": design.transcript_name,
            "template_length": design.transcript_length,
            "softmask": [[iv.start, iv.end] for iv in softmask][:200],
            "variants": [[iv.start, iv.end] for iv in variants][:200],
            "targets": [[p.start, p.end] for p in design.probes],
            "hcr_probes": [[p.start, p.end, p.name] for p in design.probes],
        },
        "extra": {
            "hcr": design.to_dict(),
            **(
                {"dual_strain_comparison": comparison.to_dict()}
                if comparison is not None
                else {}
            ),
        },
    }


def _mode_junction(payload: dict[str, Any]) -> dict[str, Any]:
    genomic = parse_one_sequence(
        payload.get("template"), what="genomic locus", default_name="locus"
    )
    cassette = parse_one_sequence(
        payload.get("cassette"), what="donor cassette", default_name="cassette"
    )
    insert_at = payload.get("insert_at")
    if insert_at in (None, ""):
        raise DanioPrimeError("supply the 1-based genomic insertion point (--insert-at)")
    insert_1based = int(insert_at)
    harm = int(payload.get("homology_arm") or 0)
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(genomic, payload)
    variants, mask_notes, _secondary, _comparison = build_variants_and_dual_strain(genomic, payload)

    designs = design_junction_pcr(
        genomic,
        insert_1based - 1,
        cassette,
        params,
        genomic_flank=int(payload.get("genomic_flank") or 500),
        cassette_depth=int(payload.get("cassette_depth") or 400),
        homology_arm=harm,
        panel=panel,
        variants=variants,
        softmask=softmask,
        name=payload.get("name") or None,
    )
    five, three = designs["5prime"], designs["3prime"]
    all_pairs = [*five.pairs, *three.pairs]
    tails = payload.get("tails") or "none"
    plan = reaction_plan(all_pairs, scheme=tails) if all_pairs and tails != "none" else None
    plate_items = plan.oligos if plan else (reaction_plan(all_pairs, scheme="none").oligos if all_pairs else [])

    # GeneWeld pGTag / PCR-dsDNA / ssODN donor & in-frame homology-arm designer
    donor_dict: dict[str, Any] | None = None
    donor_warnings: list[str] = []
    donor_idt_plate = ""
    sgrna_seq = str(payload.get("sgrna") or "").strip().upper()
    donor_arm = harm if 12 <= harm <= 120 else 24
    try:
        donor = design_geneweld_donor(
            genomic,
            insert_1based,
            arm_length=donor_arm,
            frame_padding=int(payload.get("frame_padding") or 0),
            gene_strand=str(payload.get("gene_strand") or "+"),
            vector_series=str(payload.get("donor_series") or "pgtag"),
            cassette=cassette,
            sgrna=sgrna_seq or None,
            block_pam=bool(payload.get("block_pam", True)),
            name=payload.get("name") or genomic.name,
        )
        donor_dict = donor.to_dict()
        donor_warnings = list(donor.warnings)
        donor_order_items = [
            OrderItem(
                name=o.name,
                sequence=(o.overhang + o.sequence) if o.overhang.startswith("/") else o.sequence,
                length=len(o.sequence),
                role=o.role,
                gc_percent=round(o.gc_pct, 1),
                note=f"GeneWeld {donor.vector_series} donor",
            )
            for o in donor.oligos
        ]
        if donor_order_items:
            donor_idt_plate = write_idt_plate(donor_order_items)
    except DanioPrimeError as exc:
        donor_warnings = [f"Donor oligo preview skipped: {exc}"]

    rows = []
    for label, res in (("5' junction", five), ("3' junction", three)):
        for r in _pair_rows(res):
            r["notes"].insert(0, label)
            rows.append(r)

    report = "\n\n".join(
        [
            "=== 5' junction (genomic upstream -> cassette 5') ===\n"
            + format_text(five, verbose=True, show=len(five.pairs) or 1),
            "=== 3' junction (cassette 3' -> genomic downstream) ===\n"
            + format_text(three, verbose=True, show=len(three.pairs) or 1),
        ]
    )
    warnings = [*mask_notes, *donor_warnings, *five.warnings, *three.warnings]

    # Annotated GenBank (.gb) for the genomic locus + homology arms + insertion site
    gb_feats = build_features_from_design(
        genomic.seq,
        targets=[(max(0, insert_1based - 1), min(len(genomic.seq), insert_1based))],
        donor=donor_dict,
        softmask=[(iv.start, iv.end) for iv in softmask],
    )
    genbank_text = format_genbank(
        genomic.name,
        genomic.seq,
        definition=genomic.description or f"{genomic.name} GeneWeld knock-in locus (cut @ {insert_1based} bp)",
        features=gb_feats,
    )

    # CRISPRessoBatch TSV for top 5' & 3' junction amplicons
    cr_rows: list[dict[str, Any]] = []
    if five.best:
        cr_rows.append({
            "name": f"{genomic.name}_5p_jxn",
            "amplicon_seq": five.best.amplicon_seq(five.template.seq).upper(),
            "guide_seq": sgrna_seq,
            "expected_hdr_amplicon_seq": five.best.amplicon_seq(five.template.seq).upper(),
        })
    if three.best:
        cr_rows.append({
            "name": f"{genomic.name}_3p_jxn",
            "amplicon_seq": three.best.amplicon_seq(three.template.seq).upper(),
            "guide_seq": sgrna_seq,
            "expected_hdr_amplicon_seq": three.best.amplicon_seq(three.template.seq).upper(),
        })

    out: dict[str, Any] = {
        "ok": True,
        "mode": "junction",
        "report": report,
        "pairs": rows,
        "warnings": warnings,
        "stats": {
            "template": genomic.name,
            "template_length": len(genomic.seq),
            "5prime_pairs": len(five.pairs),
            "3prime_pairs": len(three.pairs),
        },
        "diagnosis": "" if rows else f"5': {five.diagnosis()} | 3': {three.diagnosis()}",
        "tables": [
            {
                "title": "Knock-in junction summary",
                "columns": ["junction", "pairs found", "best product (bp)", "boundary offset"],
                "rows": [
                    [
                        "5' junction",
                        len(five.pairs),
                        five.best.product_size if five.best else "none",
                        five.request.context.get("boundary", ""),
                    ],
                    [
                        "3' junction",
                        len(three.pairs),
                        three.best.product_size if three.best else "none",
                        three.request.context.get("boundary", ""),
                    ],
                ],
            }
        ],
        "tsv": write_tsv(all_pairs),
        "idt_plate": write_idt_plate(plate_items) if plate_items else "",
        "donor_idt_plate": donor_idt_plate,
        "genbank": genbank_text,
        "crispresso_batch": format_crispresso2_batch(cr_rows) if cr_rows else "",
        "json": json.dumps(
            {"5prime": result_to_dict(five), "3prime": result_to_dict(three), "donor": donor_dict},
            indent=2,
        ),
    }
    if donor_dict is not None:
        out["donor"] = donor_dict
    if plan:
        out["order_sheet"] = write_order_sheet(plan.oligos)
        out["order_notes"] = list(plan.notes)
        out["order_scheme"] = f"{plan.scheme} - {SCHEME_DESCRIPTIONS.get(plan.scheme, '')}"
    return out


def _mode_multiplex(payload: dict[str, Any]) -> dict[str, Any]:
    records = parse_sequences(payload.get("template") or "", default_name="locus")
    if len(records) < 2:
        raise DanioPrimeError(
            "paste 2 to 6 FASTA loci (with >name headers) to design a staggered multiplex fluorescent PCR"
        )
    params = build_params(payload)
    panel = build_panel(payload)
    ignore_sm = bool(payload.get("ignore_softmask") or payload.get("respect_softmask") is False)
    scheme = payload.get("tails") or "fluorescent"

    # Optional per-locus targets, one line per locus or "name:start-end"
    target_map: dict[str, IntervalSet] = {}
    raw_t = (payload.get("targets") or "").strip()
    if raw_t:
        for idx, line in enumerate(raw_t.splitlines()):
            s = line.strip()
            if not s:
                continue
            if ":" in s and not s[0].isdigit():
                lname, _, spec = s.partition(":")
                target_map[lname.strip()] = IntervalSet.from_specs(
                    [p.strip() for p in spec.replace(",", " ").split() if p.strip()]
                )
            elif idx < len(records):
                target_map[records[idx].name] = IntervalSet.from_specs(
                    [p.strip() for p in s.replace(",", " ").split() if p.strip()]
                )

    loci = [
        MultiplexLocus(
            name=rec.name,
            template=rec,
            targets=target_map.get(rec.name, IntervalSet()),
            panel=panel,
            softmask=IntervalSet() if ignore_sm else None,
        )
        for rec in records
    ]
    custom_f = str(payload.get("custom_forward_tail") or "")
    custom_r = str(payload.get("custom_reverse_tail") or "")
    design = design_multiplex(
        loci,
        params,
        scheme="none" if scheme == "custom" else scheme,
        min_size=int(payload.get("min_size") or 90),
        max_size=int(payload.get("max_size") or 440),
        min_peak_gap=int(payload.get("min_peak_gap") or 40),
    )
    if scheme == "custom" and design.pairs:
        design.plan = apply_custom_tails(
            design.pairs,
            forward_tail=custom_f,
            reverse_tail=custom_r,
        )
        design.scheme = "custom"
        design.tail_shift = _tail_shift("custom", custom_forward=custom_f, custom_reverse=custom_r)

    masked_by_name = {
        rec.name: _apply_softmask_case(rec.seq, rec.softmask) for rec in records
    }
    pair_rows: list[dict[str, Any]] = []
    for pair in design.pairs:
        tpl_masked = masked_by_name.get(pair.name, "")
        amp_seq = tpl_masked[pair.forward.start : pair.reverse.end] if tpl_masked else ""
        pair_rows.append(
            {
                "name": pair.name,
                "forward": pair.forward.annotated_seq,
                "reverse": pair.reverse.annotated_seq,
                "forward_ordered": pair.forward.ordered_seq.upper(),
                "reverse_ordered": pair.reverse.ordered_seq.upper(),
                "forward_len": len(pair.forward.ordered_seq),
                "reverse_len": len(pair.reverse.ordered_seq),
                "forward_anneal_len": pair.forward.length,
                "reverse_anneal_len": pair.reverse.length,
                "forward_start": pair.forward.start,
                "forward_end": pair.forward.end,
                "reverse_start": pair.reverse.start,
                "reverse_end": pair.reverse.end,
                **_tail_fields(pair.forward, "forward"),
                **_tail_fields(pair.reverse, "reverse"),
                "product_size": pair.product_size,
                "amplicon_seq": amp_seq,
                "amplicon_start": pair.forward.start + 1,
                "amplicon_end": pair.reverse.end,
                "forward_tm": round(pair.forward.tm, 1),
                "reverse_tm": round(pair.reverse.tm, 1),
                "tm_diff": round(pair.tm_difference, 1),
                "forward_gc": round(pair.forward.gc),
                "reverse_gc": round(pair.reverse.gc),
                "forward_pos": pair.forward.footprint.as_one_based(),
                "reverse_pos": pair.reverse.footprint.as_one_based(),
                "hetero_dimer_dg": round(pair.hetero_dimer_dg, 1),
                "specific": pair.is_specific,
                "penalty": round(pair.penalty, 2),
                "penalty_terms": {k: round(v, 2) for k, v in pair.penalty_terms.items()},
                "notes": [
                    f"capillary peak ~{pair.product_size + design.tail_shift} bp "
                    f"(+{design.tail_shift} bp tail shift)"
                    if design.tail_shift
                    else f"amplicon {pair.product_size} bp"
                ]
                + list(pair.notes),
                "spans_junction": None,
            }
        )

    peaks = design.peak_sizes()
    lines = [
        f"Multiplex Fluorescent PCR / CRISPR-STAT ({len(design.pairs)} loci in 1 tube)",
        f"  scheme: {design.scheme} (+{design.tail_shift} bp peak shift)  |  "
        f"Tm spread: {design.tm_spread:.1f}C  |  worst cross-dimer: {design.worst_cross_dimer_dg:.1f} kcal/mol",
        "",
    ]
    for p in peaks:
        lines.append(
            f"  {p['locus']:<20} amplicon {p['amplicon_bp']} bp  ->  peak {p['peak_bp']} bp  "
            f"(+/-15 bp window: {p['indel_window_bp']} bp)"
        )

    tables = [
        {
            "title": "Staggered capillary peaks (sorted by migration size)",
            "columns": ["locus", "amplicon (bp)", "peak (bp)", "+/-15 bp indel window", "F / R Tm"],
            "rows": [
                [
                    p["locus"],
                    p["amplicon_bp"],
                    p["peak_bp"],
                    p["indel_window_bp"],
                    f"{p['forward_tm']} / {p['reverse_tm']}C",
                ]
                for p in peaks
            ],
        },
        {
            "title": "Cross-locus primer-dimer matrix (strongest interactions first)",
            "columns": ["oligo pair", "dimer dG (kcal/mol)", "3' dimer score", "verdict"],
            "rows": [
                [r["pair"], f"{r['dimer_dg']:.1f}", f"{r['three_prime_score']:.0f}", r["verdict"]]
                for r in design.interaction_matrix[:24]
            ],
        },
    ]

    plate_items = (
        design.plan.oligos
        if design.plan
        else reaction_plan(design.pairs, scheme="none").oligos
    )
    out: dict[str, Any] = {
        "ok": True,
        "mode": "multiplex",
        "report": "\n".join(lines),
        "pairs": pair_rows,
        "warnings": list(design.warnings),
        "stats": {
            "loci": len(design.pairs),
            "worst_cross_dimer_dg": round(design.worst_cross_dimer_dg, 1),
            "tm_spread": round(design.tm_spread, 1),
        },
        "diagnosis": "",
        "tables": tables,
        "tsv": write_tsv(design.pairs),
        "idt_plate": write_idt_plate(plate_items),
        "crispresso_batch": format_crispresso2_batch(
            [
                {
                    "name": row["name"],
                    "amplicon_seq": row["amplicon_seq"],
                    "guide_seq": "",
                }
                for row in pair_rows
                if row.get("amplicon_seq")
            ]
        )
        if pair_rows
        else "",
        "json": json.dumps(design.to_dict(), indent=2),
        "extra": {
            "multiplex_peaks": peaks,
            "tail_shift": design.tail_shift,
        },
    }
    if design.plan:
        out["order_sheet"] = write_order_sheet(design.plan.oligos)
        out["order_notes"] = list(design.plan.notes)
        out["order_scheme"] = f"{design.plan.scheme} - {SCHEME_DESCRIPTIONS.get(design.plan.scheme, '')}"
    return out


def _mode_migrate(payload: dict[str, Any]) -> dict[str, Any]:
    target = parse_one_sequence(
        payload.get("template"), what="target assembly locus (e.g. GRCz12tu)", default_name="GRCz12tu"
    )
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(target, payload)
    variants, mask_notes, secondary, comparison = build_variants_and_dual_strain(target, payload)

    old_tpl = None
    if (payload.get("old_template") or "").strip():
        old_tpl = parse_one_sequence(
            payload.get("old_template"), what="legacy assembly locus (e.g. GRCz11)", default_name="GRCz11"
        )

    legacy_pairs = parse_primer_pairs_text(payload.get("primers") or "")
    audits = audit_primer_pairs(
        legacy_pairs,
        target,
        params,
        secondary_strain=secondary,
        old_template=old_tpl,
        panel=panel,
        variants=variants,
        softmask=softmask,
        redesign_failed=bool(payload.get("redesign_failed", True)),
    )

    n_pass = sum(1 for a in audits if a.status == "PASS")
    n_warn = sum(1 for a in audits if a.status == "WARN")
    n_fail = sum(1 for a in audits if a.status == "FAIL")
    lines = [
        f"Assembly Primer Audit on {target.name} ({len(target.seq):,} nt)",
        f"  {len(audits)} pair(s) audited: {n_pass} PASS, {n_warn} WARN, {n_fail} FAIL",
    ]
    rows = []
    repl_rows = []
    for a in audits:
        delta_s = f"{a.size_delta:+d}" if a.size_delta is not None else "—"
        mm_s = (
            f"F:{a.forward_site.mismatches if a.forward_site else '-'} / "
            f"R:{a.reverse_site.mismatches if a.reverse_site else '-'}"
        )
        sec_s = a.secondary_strain["status"] if a.secondary_strain else "—"
        rows.append(
            [
                a.name,
                a.status,
                a.product_size if a.product_size is not None else "no product",
                delta_s,
                mm_s,
                f"{max(a.forward_softmask_pct, a.reverse_softmask_pct):.0f}%",
                sec_s,
                "; ".join(a.reasons),
            ]
        )
        lines.append(
            f"  [{a.status}] {a.name}: size={a.product_size or 'NONE'} ({delta_s}) | {'; '.join(a.reasons)}"
        )
        if a.replacement:
            r = a.replacement
            repl_rows.append(
                [
                    a.name,
                    r["name"],
                    r["forward"],
                    r["reverse"],
                    r["product_size"],
                    f"{r['forward_tm']}/{r['reverse_tm']}C",
                ]
            )
            lines.append(
                f"      -> suggested replacement {r['name']} ({r['product_size']} bp): "
                f"F={r['forward']}  R={r['reverse']}"
            )

    tables = [
        {
            "title": f"Primer migration audit ({n_pass} PASS · {n_warn} WARN · {n_fail} FAIL)",
            "columns": [
                "pair", "status", "new size", "Δbp", "mismatches",
                "repeat %", "TU×AB", "findings",
            ],
            "rows": rows,
        }
    ]
    if repl_rows:
        tables.append(
            {
                "title": "Suggested drop-in replacements for FAILed pairs",
                "columns": ["old pair", "new pair", "Forward (5'->3')", "Reverse (5'->3')", "product", "Tm"],
                "rows": repl_rows,
            }
        )

    header = ["pair", "status", "new_size", "delta_bp", "mismatches", "repeat_pct", "tu_ab", "findings"]
    return {
        "ok": True,
        "mode": "migrate",
        "report": "\n".join(lines),
        "pairs": [],
        "warnings": list(mask_notes),
        "stats": {"audited": len(audits), "pass": n_pass, "warn": n_warn, "fail": n_fail},
        "diagnosis": "",
        "tables": tables,
        "tsv": "\n".join(["\t".join(header)] + ["\t".join(str(c) for c in r) for r in rows]),
        "json": json.dumps(
            {
                "assay": "migrate",
                "target": target.name,
                "audits": [a.to_dict() for a in audits],
                **(
                    {"dual_strain_comparison": comparison.to_dict()}
                    if comparison is not None
                    else {}
                ),
            },
            indent=2,
        ),
    }


def _mode_batch(payload: dict[str, Any]) -> dict[str, Any]:
    records = parse_sequences(payload.get("template") or "", default_name="locus")
    if not records:
        raise DanioPrimeError("paste one or more FASTA records (with >name headers) for batch design")
    if len(records) > 96:
        raise DanioPrimeError("batch mode supports up to 96 loci per run (one 96-well plate)")

    params = build_params(payload)
    pairs_per_locus = max(1, min(3, int(payload.get("pairs_per_locus") or 1)))
    batch_params = params.replace(max_pairs=pairs_per_locus)
    panel = build_panel(payload)
    tails = payload.get("tails") or "none"
    custom_f = str(payload.get("custom_forward_tail") or "")
    custom_r = str(payload.get("custom_reverse_tail") or "")
    ignore_sm = bool(payload.get("ignore_softmask") or payload.get("respect_softmask") is False)

    all_pairs = []
    pair_rows: list[dict[str, Any]] = []
    summary_rows = []
    warnings: list[str] = []

    for rec in records:
        sm = IntervalSet() if ignore_sm else IntervalSet(Interval(a, b) for a, b in rec.softmask)
        try:
            res = run_design(
                DesignRequest(
                    template=rec,
                    params=batch_params,
                    softmask=sm,
                    panel=panel,
                    name=rec.name,
                    context={"assay": "batch"},
                )
            )
        except DanioPrimeError as exc:
            summary_rows.append([rec.name, len(rec.seq), "ERROR", "—", str(exc)])
            warnings.append(f"{rec.name}: {exc}")
            continue
        if res.pairs:
            if tails == "custom":
                apply_custom_tails(res.pairs, forward_tail=custom_f, reverse_tail=custom_r)
            elif tails != "none":
                reaction_plan(res.pairs, scheme=tails)
            all_pairs.extend(res.pairs)
            pair_rows.extend(_pair_rows(res))
            best = res.pairs[0]
            summary_rows.append(
                [rec.name, len(rec.seq), "OK", f"{best.product_size} bp", f"penalty {best.penalty:.2f}"]
            )
        else:
            summary_rows.append([rec.name, len(rec.seq), "NO PAIR", "—", res.diagnosis()])
            warnings.append(f"{rec.name}: no pair found")

    if all_pairs and tails == "custom":
        plan = apply_custom_tails(all_pairs, forward_tail=custom_f, reverse_tail=custom_r)
    elif all_pairs and tails != "none":
        plan = reaction_plan(all_pairs, scheme=tails)
    else:
        plan = None
    plate_items = (
        plan.oligos if plan else (reaction_plan(all_pairs, scheme="none").oligos if all_pairs else [])
    )
    out: dict[str, Any] = {
        "ok": True,
        "mode": "batch",
        "report": f"Batch design completed for {len(records)} locus(es): {len(all_pairs)} pair(s) designed.",
        "pairs": pair_rows,
        "warnings": warnings,
        "stats": {"loci": len(records), "pairs_designed": len(all_pairs)},
        "diagnosis": "" if all_pairs else "No pairs found across batch loci.",
        "tables": [
            {
                "title": f"Batch summary ({len(records)} loci -> {len(plate_items)} oligos)",
                "columns": ["locus", "length", "status", "best product", "note"],
                "rows": summary_rows,
            }
        ],
        "tsv": write_tsv(all_pairs),
        "idt_plate": write_idt_plate(plate_items) if plate_items else "",
        "json": json.dumps(
            {
                "assay": "batch",
                "loci": len(records),
                "pairs": [p.to_dict() for p in all_pairs],
            },
            indent=2,
        ),
    }
    if plan:
        out["order_sheet"] = write_order_sheet(plan.oligos)
        out["order_notes"] = list(plan.notes)
        out["order_scheme"] = f"{plan.scheme} - {SCHEME_DESCRIPTIONS.get(plan.scheme, '')}"
    return out


def _mode_design(payload: dict[str, Any]) -> dict[str, Any]:
    template = parse_one_sequence(payload.get("template"), what="template", default_name="template")
    params = build_params(payload)
    panel = build_panel(payload)
    softmask = build_softmask(template, payload)
    variants, mask_notes, secondary, comparison = build_variants_and_dual_strain(template, payload)
    cut_site, sgrna_label = _parse_cut_site(payload)

    result = run_design(
        DesignRequest(
            template=template,
            params=params,
            targets=interval_specs(payload, "targets"),
            excluded=interval_specs(payload, "excludes"),
            variants=variants,
            softmask=softmask,
            panel=panel,
            name=payload.get("name") or template.name,
            context={"assay": "generic"},
        )
    )
    return _package_result(
        result,
        tails=payload.get("tails") or "none",
        custom_forward_tail=str(payload.get("custom_forward_tail") or ""),
        custom_reverse_tail=str(payload.get("custom_reverse_tail") or ""),
        cut_site=cut_site,
        sgrna_label=sgrna_label,
        secondary=secondary,
        comparison=comparison,
        extra_notes=mask_notes,
    )


def _mode_check(payload: dict[str, Any]) -> dict[str, Any]:
    from .design.candidate import Primer, TemplateContext, evaluate_primer
    from .thermo.backend import get_backend
    from .thermo.structure import hetero_dimer, three_prime_dimer_score

    params = build_params(payload)
    panel = build_panel(payload)
    text = (payload.get("primers") or "").strip()
    if not text:
        raise DanioPrimeError("paste at least one primer")

    entries: list[tuple[str, str]] = []
    if text.lstrip().startswith(">"):
        for rec in parse_sequences(text):
            entries.append((rec.name, rec.seq))
    else:
        for piece in text.replace(",", "\n").splitlines():
            piece = piece.strip()
            if not piece:
                continue
            if "=" in piece:
                name, _, seq = piece.partition("=")
                entries.append((name.strip(), normalise(seq.strip())))
            else:
                entries.append((f"primer{len(entries) + 1}", normalise(piece)))
    if not entries:
        raise DanioPrimeError("paste at least one primer")

    backend = get_backend(params.thermo_backend, params.conditions, params.anneal_temp_c)
    rows = []
    evaluated = []
    for name, seq in entries:
        ctx = TemplateContext(seq=seq, params=params, backend=backend, name=name)
        primer = Primer(seq=seq, start=0, end=len(seq), orientation="F")
        evaluate_primer(primer, ctx)
        evaluated.append((name, seq, primer))
        rows.append(
            [
                name, seq, primer.length,
                f"{primer.tm:.1f}" if primer.tm == primer.tm else "n/a",
                f"{primer.gc:.0f}",
                f"{primer.hairpin_dg:.1f}",
                f"{primer.self_dimer_dg:.1f}",
                primer.gc_clamp, primer.poly_x,
            ]
        )

    tables = [
        {
            "title": "Primer properties",
            "columns": ["primer", "sequence", "length", "Tm", "GC%", "hairpin dG",
                        "self-dimer dG", "3' clamp", "poly-X"],
            "rows": rows,
        }
    ]
    lines = [f"Evaluated {len(evaluated)} primer(s)."]

    if len(evaluated) > 1:
        pair_rows = []
        for i in range(len(evaluated)):
            for j in range(i + 1, len(evaluated)):
                an, a_seq, _ = evaluated[i]
                bn, b_seq, _ = evaluated[j]
                hd = hetero_dimer(
                    a_seq, b_seq, temp_c=params.anneal_temp_c, conditions=params.conditions
                )
                pair_rows.append(
                    [
                        f"{an} x {bn}",
                        f"{hd.dg:.1f}",
                        f"{three_prime_dimer_score(a_seq, b_seq):.0f}",
                        "watch" if hd.dg < params.max_hetero_dimer_dg else "ok",
                    ]
                )
        tables.append(
            {
                "title": "Pairwise interactions",
                "columns": ["pair", "dimer dG (kcal/mol)", "3'-end score", "verdict"],
                "rows": pair_rows,
            }
        )

    if panel:
        panel_rows = []
        for name, seq, _ in evaluated:
            report = assess_primer(seq, panel, primer_name=name, conditions=params.conditions)
            panel_rows.append(
                [
                    name,
                    (
                        f"{report.best_site.subject} ({report.best_site.mismatches} mm)"
                        if report.best_site
                        else "none"
                    ),
                    "YES" if report.primes_on_panel else "no",
                    report.verdict(),
                ]
            )
        tables.append(
            {
                "title": f"Against the avoid-panel ({len(panel)} sequence(s))",
                "columns": ["primer", "closest match", "primes?", "verdict"],
                "rows": panel_rows,
            }
        )
        if len(evaluated) >= 2:
            amplicons, _ = assess_pair(
                evaluated[0][1], evaluated[1][1], panel,
                min_size=params.min_product_size,
                max_size=max(params.max_product_size, 5000),
                forward_name=evaluated[0][0], reverse_name=evaluated[1][0],
                conditions=params.conditions,
            )
            if amplicons:
                tables.append(
                    {
                        "title": "Predicted products on the avoid-panel",
                        "columns": ["subject", "size", "forward mm", "reverse mm", "note"],
                        "rows": [
                            [
                                a.subject, a.size,
                                a.forward_site.mismatches, a.reverse_site.mismatches,
                                a.note,
                            ]
                            for a in amplicons
                        ],
                    }
                )
                lines.append("A product IS predicted on the avoid-panel.")
            else:
                lines.append("No product predicted on the avoid-panel.")

    return {
        "ok": True,
        "mode": "check",
        "report": "\n".join(lines),
        "pairs": [],
        "warnings": [],
        "stats": {"primers": len(evaluated)},
        "diagnosis": "",
        "tables": tables,
        "tsv": "\n".join(
            ["\t".join(tables[0]["columns"])]
            + ["\t".join(str(c) for c in r) for r in tables[0]["rows"]]
        ),
        "json": json.dumps(
            {"mode": "check", "tables": tables}, indent=2
        ),
    }


_HANDLERS = {
    "genotype": _mode_genotype,
    "qpcr": _mode_qpcr,
    "dcaps": _mode_dcaps,
    "arms": _mode_arms,
    "insitu": _mode_insitu,
    "hcr": _mode_hcr,
    "junction": _mode_junction,
    "multiplex": _mode_multiplex,
    "migrate": _mode_migrate,
    "batch": _mode_batch,
    "design": _mode_design,
    "check": _mode_check,
}


def run(payload: dict[str, Any] | str) -> dict[str, Any]:
    """Run one design from a JSON-shaped payload and return a JSON-shaped result.

    Never raises: a failure comes back as ``{"ok": False, "error": ...}`` with a
    message meant for the person at the keyboard, because a traceback in a
    browser console helps nobody. The traceback is kept under ``detail`` for bug
    reports.
    """
    if isinstance(payload, str):
        payload = json.loads(payload)
    try:
        mode = payload.get("mode") or "design"
        handler = _HANDLERS.get(mode)
        if handler is None:
            return {
                "ok": False,
                "error": f"unknown mode {mode!r}; choose from {', '.join(MODES)}",
            }
        return handler(payload)
    except DanioPrimeError as exc:
        return {"ok": False, "error": str(exc)}
    except (ValueError, TypeError, KeyError) as exc:
        return {
            "ok": False,
            "error": f"could not read the form input: {exc}",
            "detail": traceback.format_exc(),
        }
    except Exception as exc:  # noqa: BLE001 - last resort, must not escape to JS
        return {
            "ok": False,
            "error": f"unexpected error: {type(exc).__name__}: {exc}",
            "detail": traceback.format_exc(),
        }


def run_json(payload: dict[str, Any] | str) -> str:
    """:func:`run`, serialised. Convenient across the Python/JS boundary."""
    return json.dumps(run(payload))


def ui_metadata() -> dict[str, Any]:
    """Everything the form needs to build itself, so nothing is hard-coded in HTML."""
    from . import __version__

    preset_defaults: dict[str, dict[str, Any]] = {
        "default": {k: getattr(DesignParams(), k) for k in TUNABLE},
    }
    for pname in sorted(PRESET_DESCRIPTIONS):
        p = get_preset(pname)
        preset_defaults[pname] = {k: getattr(p, k) for k in TUNABLE}

    return {
        "version": __version__,
        "modes": list(MODES),
        "presets": [
            {"name": name, "description": desc}
            for name, desc in sorted(PRESET_DESCRIPTIONS.items())
        ],
        "preset_defaults": preset_defaults,
        "tail_schemes": [
            {"name": name, "description": SCHEME_DESCRIPTIONS.get(name, "")}
            for name in sorted(TAIL_SCHEMES)
        ],
        "riboprobe_schemes": [
            {"name": name, "description": SCHEME_DESCRIPTIONS.get(name, "")}
            for name in sorted(RIBOPROBE_SCHEMES)
        ],
        "hcr_amplifiers": sorted(HCR_AMPLIFIERS),
        "assemblies": [info.to_dict() for info in ZEBRAFISH_ASSEMBLIES.values()],
        "polymerases": list_polymerases(),
        "controls": list_verified_controls(),
        "curated_ohnologs": [list(pair) for pair in VERIFIED_ZEBRAFISH_OHNOLOG_PAIRS],
        "tunable": list(TUNABLE),
        "defaults": {k: getattr(DesignParams(), k) for k in TUNABLE},
    }
