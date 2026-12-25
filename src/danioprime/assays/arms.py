"""Tetra-Primer ARMS-PCR for enzyme-free single-tube point-mutation genotyping.

Tetra-Primer ARMS-PCR (Ye et al. 2001, *Nucleic Acids Res.* 29:e88) genotypes a
single-base substitution (base-editor / prime-editor / ENU point mutation) in a
single PCR tube on a standard 2% agarose gel — with **zero restriction enzymes**:

* Two **outer primers** (``OF`` + ``OR``) bracket the variant asymmetrically and
  amplify a constant **control band** in every sample (proving PCR worked).
* One **inner forward primer** (``IF``) terminates at the variant base on the
  plus strand, paired with ``OR`` to amplify one allele (``L_fwd`` bp).
* One **inner reverse primer** (``IR``) terminates at the variant base on the
  minus strand, paired with ``OF`` to amplify the other allele (``L_rev`` bp).
* Both inner primers carry a deliberate destabilising mismatch at position -2
  or -3 from the 3' end (following Ye et al.'s strong/medium specificity rule),
  preventing cross-priming on the wrong allele.

Because ``OF`` and ``OR`` are placed asymmetrically, ``L_fwd``, ``L_rev``, and
``L_control`` separate cleanly on agarose:

* Homozygous WT:  control + WT band
* Heterozygote:   control + WT band + Mut band (3 bands)
* Homozygous Mut: control + Mut band

Unlike generic ARMS tools, this designer evaluates mismatch-adjusted duplex Tm
on both inner primers, checks all 6 pairwise primer dimers in the tube, avoids
repeat-masked sequence and polymorphic strain SNPs, and screens against an
ohnolog avoid-panel.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from ..config import DesignParams
from ..design.candidate import (
    Primer,
    TemplateContext,
    enumerate_candidates,
    evaluate_primer,
)
from ..design.regions import Interval, IntervalSet
from ..errors import DesignError
from ..sequence import SeqRecord, revcomp
from ..specificity.paralog import ParalogPanel, assess_primer
from ..specificity.scan import predict_amplicons
from ..thermo.backend import get_backend
from ..thermo.nn import imperfect_duplex_tm
from ..thermo.structure import hetero_dimer, three_prime_dimer_score

# Ye et al. (2001) destabilisation table for deliberate mismatch at pos -2/-3.
# Given the template base at pos -2/-3 (in primer 5'->3' sense), choose a
# strong (purine-purine / pyrimidine-pyrimidine) or medium mismatch base.
_STRONG_MISMATCH: dict[str, tuple[str, ...]] = {
    "A": ("G", "C"),  # G-T wobble avoided; A-A / G-G strong destabilisation
    "G": ("A", "T"),
    "C": ("T", "A"),
    "T": ("C", "G"),
}
_WEAK_MISMATCH: dict[str, tuple[str, ...]] = {
    "A": ("C", "T"),
    "G": ("T", "C"),
    "C": ("A", "G"),
    "T": ("G", "A"),
}


def _allele_mismatch_is_strong(ref_base: str, alt_base: str) -> bool:
    """True if the natural 3'-terminal allele mismatch is a strong G:A/C:T/etc. class."""
    pair = {ref_base.upper(), alt_base.upper()}
    # Purine-purine (A/G) or pyrimidine-pyrimidine (C/T) transitions give
    # weaker G:T / A:C mismatches on one strand; transversions are stronger.
    return pair not in ({"A", "G"}, {"C", "T"})


@dataclass(slots=True)
class ArmsInnerPrimer:
    """An allele-specific inner ARMS primer with deliberate 3'-proximal destabilisation."""

    seq: str
    template_seq: str
    start: int
    end: int
    orientation: str  # "F" or "R"
    allele_label: str  # "reference" or "variant"
    allele_base: str
    mismatch_offset_from_3p: int  # 1 => -2 from 3' end, 2 => -3 from 3' end
    tm: float
    gc: float
    hairpin_dg: float
    self_dimer_dg: float
    paralog_sites: int = 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "seq": self.seq,
            "template_seq": self.template_seq,
            "orientation": self.orientation,
            "position_1based": f"{self.start + 1}-{self.end}",
            "length": len(self.seq),
            "allele": self.allele_label,
            "allele_base": self.allele_base,
            "destabilising_offset_from_3p": self.mismatch_offset_from_3p + 1,
            "tm": round(self.tm, 2),
            "gc_percent": round(self.gc, 1),
            "hairpin_dg": round(self.hairpin_dg, 2),
            "self_dimer_dg": round(self.self_dimer_dg, 2),
            "paralog_sites": self.paralog_sites,
        }


@dataclass(slots=True)
class ArmsAssay:
    """A complete single-tube 4-primer Tetra-Primer ARMS-PCR assay."""

    name: str
    outer_forward: Primer
    outer_reverse: Primer
    inner_forward: ArmsInnerPrimer
    inner_reverse: ArmsInnerPrimer
    control_size: int
    reference_size: int
    variant_size: int
    worst_dimer_dg: float
    worst_3p_score: float
    tm_spread: float
    penalty: float
    specific: bool = True
    notes: list[str] = field(default_factory=list)

    @property
    def wt_bands(self) -> list[int]:
        return sorted([self.control_size, self.reference_size], reverse=True)

    @property
    def het_bands(self) -> list[int]:
        return sorted([self.control_size, self.reference_size, self.variant_size], reverse=True)

    @property
    def mut_bands(self) -> list[int]:
        return sorted([self.control_size, self.variant_size], reverse=True)

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "control_size": self.control_size,
            "reference_size": self.reference_size,
            "variant_size": self.variant_size,
            "wt_bands": self.wt_bands,
            "het_bands": self.het_bands,
            "mut_bands": self.mut_bands,
            "worst_dimer_dg": round(self.worst_dimer_dg, 2),
            "worst_3p_score": round(self.worst_3p_score, 1),
            "tm_spread": round(self.tm_spread, 2),
            "penalty": round(self.penalty, 3),
            "specific": self.specific,
            "notes": list(self.notes),
            "outer_forward": self.outer_forward.to_dict(),
            "outer_reverse": self.outer_reverse.to_dict(),
            "inner_forward": self.inner_forward.to_dict(),
            "inner_reverse": self.inner_reverse.to_dict(),
        }


def _build_inner_candidates(
    seq: str,
    variant_pos: int,
    allele_base: str,
    allele_label: str,
    orientation: str,
    ctx: TemplateContext,
    *,
    strong_allele_mm: bool,
    panel: ParalogPanel | None = None,
) -> list[ArmsInnerPrimer]:
    """Generate and filter allele-specific inner ARMS primers ending at *variant_pos*."""
    p = ctx.params
    n = len(seq)
    min_len = max(p.min_length, 20)
    max_len = min(max(p.max_length, 28), 32)
    table = _WEAK_MISMATCH if strong_allele_mm else _STRONG_MISMATCH

    out: list[ArmsInnerPrimer] = []
    for length in range(min_len, max_len + 1):
        if orientation == "F":
            end = variant_pos + 1
            start = end - length
            if start < 0:
                continue
            tpl_sense = seq[start:end]
            target_tpl = tpl_sense[:-1] + allele_base
        else:
            start = variant_pos
            end = start + length
            if end > n:
                continue
            tpl_sense = revcomp(seq[start:end])
            target_tpl = tpl_sense[:-1] + revcomp(allele_base)

        if any(b not in "ACGT" for b in target_tpl):
            continue

        # Try deliberate destabilising mismatch at -2 (idx = -2) and -3 (idx = -3).
        for offset_from_3p in (1, 2):
            pos_in_primer = length - 1 - offset_from_3p
            orig_base = target_tpl[pos_in_primer]
            for mut_base in table[orig_base]:
                engineered = (
                    target_tpl[:pos_in_primer] + mut_base + target_tpl[pos_in_primer + 1 :]
                )
                probe = Primer(seq=engineered, start=start, end=end, orientation=orientation)  # type: ignore[arg-type]
                evaluate_primer(probe, ctx)
                if probe.variants_three_prime:
                    continue
                if p.reject_variant_overlap and probe.variants_overlapping:
                    continue
                if probe.softmask_fraction > p.max_softmask_fraction:
                    continue
                if probe.hairpin_dg < p.max_hairpin_dg - 3.0:
                    continue
                if probe.self_dimer_dg < p.max_self_dimer_dg - 3.0:
                    continue
                try:
                    mm_tm = imperfect_duplex_tm(engineered, target_tpl, p.conditions)
                except Exception:  # noqa: BLE001
                    continue
                if mm_tm != mm_tm:
                    continue
                if not (p.min_tm - 3.0 <= mm_tm <= p.max_tm + 4.0):
                    continue
                out.append(
                    ArmsInnerPrimer(
                        seq=engineered,
                        template_seq=target_tpl,
                        start=start,
                        end=end,
                        orientation=orientation,
                        allele_label=allele_label,
                        allele_base=allele_base,
                        mismatch_offset_from_3p=offset_from_3p,
                        tm=mm_tm,
                        gc=probe.gc,
                        hairpin_dg=probe.hairpin_dg,
                        self_dimer_dg=probe.self_dimer_dg,
                        paralog_sites=0,
                    )
                )
    out.sort(
        key=lambda c: (
            abs(c.tm - p.opt_tm),
            0 if c.mismatch_offset_from_3p == 1 else 1,
            abs(c.gc - p.opt_gc),
        )
    )
    top = out[:12]
    if panel:
        screened: list[ArmsInnerPrimer] = []
        for cand in top:
            rep = assess_primer(
                cand.seq, panel, primer_name=f"ARMS_{orientation}", conditions=p.conditions
            )
            cand.paralog_sites = len(rep.priming_sites)
            if p.reject_paralog_priming and cand.paralog_sites:
                continue
            screened.append(cand)
        top = screened
        top.sort(
            key=lambda c: (
                c.paralog_sites,
                abs(c.tm - p.opt_tm),
                0 if c.mismatch_offset_from_3p == 1 else 1,
            )
        )
    return top


def design_arms(
    template: SeqRecord,
    variant_position: int,
    variant_base: str,
    params: DesignParams,
    *,
    panel: ParalogPanel | None = None,
    variants: IntervalSet | None = None,
    softmask: IntervalSet | None = None,
    min_band_difference: int = 50,
    min_allele_product: int = 100,
    max_assays: int = 5,
    name: str | None = None,
) -> list[ArmsAssay]:
    """Design single-tube Tetra-Primer ARMS-PCR assays for a point mutation.

    Parameters
    ----------
    variant_position:
        Zero-based position of the point mutation in *template*.
    variant_base:
        Alternate base (A/C/G/T).
    min_band_difference:
        Minimum bp separation between WT-specific, Mut-specific, and control
        bands so all three resolve cleanly on a 2% agarose gel.
    """
    seq = template.seq
    n = len(seq)
    if not 0 <= variant_position < n:
        raise DesignError(f"variant position {variant_position + 1} outside template (1-{n})")
    variant_base = variant_base.upper()
    if variant_base not in "ACGT":
        raise DesignError(f"variant base must be A/C/G/T, got {variant_base!r}")
    ref_base = seq[variant_position]
    if variant_base == ref_base:
        raise DesignError(
            f"variant base {variant_base} equals the template base at "
            f"{variant_position + 1}; nothing to discriminate"
        )

    if softmask is None and template.softmask:
        softmask = IntervalSet(Interval(a, b) for a, b in template.softmask)
    variants = variants or IntervalSet()
    softmask = softmask or IntervalSet()
    # Exclude the target variant itself from the variant mask when scoring inner primers.
    clean_variants = IntervalSet(
        iv for iv in variants if not (iv.start <= variant_position < iv.end)
    )

    backend = get_backend(params.thermo_backend, params.conditions, params.anneal_temp_c)
    ctx = TemplateContext(
        seq=seq,
        params=params,
        backend=backend,
        name=template.name,
        variants=clean_variants,
        softmask=softmask,
    )

    max_ctrl = max(params.max_product_size, 550)
    min_ctrl = max(params.min_product_size, 2 * min_allele_product + min_band_difference)
    if min_ctrl > max_ctrl:
        max_ctrl = min_ctrl + 250

    of_lo = max(0, variant_position - max_ctrl + min_allele_product)
    of_hi = max(0, variant_position - min_allele_product + params.max_length)
    or_lo = min(n, variant_position + min_allele_product - params.max_length)
    or_hi = min(n, variant_position + max_ctrl - min_allele_product)
    if of_hi - of_lo < params.min_length or or_hi - or_lo < params.min_length:
        raise DesignError(
            f"need at least {min_allele_product} bp of sequence on both sides of position "
            f"{variant_position + 1} to place outer ARMS primers"
        )

    outer_f_pool = enumerate_candidates(ctx, "F", IntervalSet([Interval(of_lo, of_hi)])).primers[:20]
    outer_r_pool = enumerate_candidates(ctx, "R", IntervalSet([Interval(or_lo, or_hi)])).primers[:20]
    if not outer_f_pool or not outer_r_pool:
        raise DesignError(
            "could not place outer ARMS flanking primers; widen --min-tm/--max-tm or --max-product-size"
        )

    outer_f_panel_sites: dict[str, list[Any]] = {}
    outer_r_panel_sites: dict[str, list[Any]] = {}
    outer_pair_panel_cache: dict[tuple[str, str], tuple[str, ...]] = {}
    if panel:
        for p in outer_f_pool:
            if p.seq not in outer_f_panel_sites:
                outer_f_panel_sites[p.seq] = assess_primer(
                    p.seq, panel, primer_name="OF", conditions=params.conditions
                ).priming_sites
        for p in outer_r_pool:
            if p.seq not in outer_r_panel_sites:
                outer_r_panel_sites[p.seq] = assess_primer(
                    p.seq, panel, primer_name="OR", conditions=params.conditions
                ).priming_sites

    def _outer_panel_subjects(of_seq: str, or_seq: str) -> tuple[str, ...]:
        key = (of_seq, or_seq)
        hit = outer_pair_panel_cache.get(key)
        if hit is not None:
            return hit
        fs = outer_f_panel_sites.get(of_seq, [])
        rs = outer_r_panel_sites.get(or_seq, [])
        if not fs and not rs:
            outer_pair_panel_cache[key] = ()
            return ()
        amps = predict_amplicons(
            {"OF": fs, "OR": rs},
            min_size=min_allele_product,
            max_size=max(max_ctrl, 3000),
            require_priming=True,
        )
        subjs = tuple(sorted({a.subject for a in amps}))
        outer_pair_panel_cache[key] = subjs
        return subjs

    strong_mm = _allele_mismatch_is_strong(ref_base, variant_base)
    # Try both strand assignments: (IF=variant, IR=reference) and (IF=reference, IR=variant).
    assignments = [
        ("variant", variant_base, "reference", ref_base),
        ("reference", ref_base, "variant", variant_base),
    ]

    dimer_cache: dict[tuple[str, str], tuple[float, float]] = {}

    def _pair_dimer(sa: str, sb: str) -> tuple[float, float]:
        key = (sa, sb) if sa <= sb else (sb, sa)
        hit = dimer_cache.get(key)
        if hit is not None:
            return hit
        dg = hetero_dimer(
            sa, sb, temp_c=params.anneal_temp_c, conditions=params.conditions
        ).dg
        tp = three_prime_dimer_score(sa, sb)
        dimer_cache[key] = (dg, tp)
        return dg, tp

    dimer_floor = params.max_hetero_dimer_dg - 4.0
    max_spread = max(4.5, params.max_pair_tm_difference + 2.5)
    candidates: list[ArmsAssay] = []
    for if_label, if_base, ir_label, ir_base in assignments:
        if_pool = _build_inner_candidates(
            seq, variant_position, if_base, if_label, "F", ctx, strong_allele_mm=strong_mm, panel=panel
        )
        ir_pool = _build_inner_candidates(
            seq, variant_position, ir_base, ir_label, "R", ctx, strong_allele_mm=strong_mm, panel=panel
        )
        if not if_pool or not ir_pool:
            continue

        # Limit combinations cleanly to stay sub-second in Pyodide.
        for inner_f in if_pool[:6]:
            for inner_r in ir_pool[:6]:
                if abs(inner_f.tm - inner_r.tm) > params.max_pair_tm_difference + 2.5:
                    continue
                hd_ii, tp_ii = _pair_dimer(inner_f.seq, inner_r.seq)
                if hd_ii < params.max_hetero_dimer_dg - 3.0:
                    continue

                # Pre-filter outer primers compatible with this inner pair.
                compat_of = []
                for of in outer_f_pool:
                    if of.end >= inner_f.start:
                        continue
                    l_ir = inner_r.end - of.start
                    if l_ir < min_allele_product:
                        continue
                    if max(of.tm, inner_f.tm, inner_r.tm) - min(of.tm, inner_f.tm, inner_r.tm) > max_spread:
                        continue
                    dg_f1, tp_f1 = _pair_dimer(of.seq, inner_f.seq)
                    if dg_f1 < dimer_floor:
                        continue
                    dg_f2, tp_f2 = _pair_dimer(of.seq, inner_r.seq)
                    if dg_f2 < dimer_floor:
                        continue
                    compat_of.append((of, l_ir, min(hd_ii, dg_f1, dg_f2), max(tp_ii, tp_f1, tp_f2)))

                if not compat_of:
                    continue

                compat_or = []
                for or_ in outer_r_pool:
                    if or_.start <= inner_r.end:
                        continue
                    l_if = or_.end - inner_f.start
                    if l_if < min_allele_product:
                        continue
                    if max(or_.tm, inner_f.tm, inner_r.tm) - min(or_.tm, inner_f.tm, inner_r.tm) > max_spread:
                        continue
                    dg_r1, tp_r1 = _pair_dimer(or_.seq, inner_f.seq)
                    if dg_r1 < dimer_floor:
                        continue
                    dg_r2, tp_r2 = _pair_dimer(or_.seq, inner_r.seq)
                    if dg_r2 < dimer_floor:
                        continue
                    compat_or.append((or_, l_if, min(dg_r1, dg_r2), max(tp_r1, tp_r2)))

                if not compat_or:
                    continue

                for of, l_ir, dg_of, tp_of in compat_of:
                    for or_, l_if, dg_or, tp_or in compat_or:
                        l_ctrl = or_.end - of.start
                        if not (min_ctrl <= l_ctrl <= max_ctrl):
                            continue
                        if abs(l_if - l_ir) < min_band_difference:
                            continue
                        if l_ctrl - max(l_if, l_ir) < min_band_difference:
                            continue

                        tms = (of.tm, or_.tm, inner_f.tm, inner_r.tm)
                        tm_spread = max(tms) - min(tms)
                        if tm_spread > max_spread:
                            continue

                        dg_oo, tp_oo = _pair_dimer(of.seq, or_.seq)
                        if dg_oo < dimer_floor:
                            continue
                        worst_dg = min(dg_of, dg_or, dg_oo)
                        worst_tp = max(tp_of, tp_or, tp_oo)

                        specific = True
                        notes: list[str] = []
                        if panel:
                            coamp_subjs = _outer_panel_subjects(of.seq, or_.seq)
                            if coamp_subjs:
                                specific = False
                                if params.reject_paralog_amplicon:
                                    continue
                                notes.append(
                                    "outer pair predicted to co-amplify "
                                    + ", ".join(coamp_subjs)
                                )
                            else:
                                notes.append("outer pair specific against avoid-panel")

                        ref_size = l_if if if_label == "reference" else l_ir
                        var_size = l_if if if_label == "variant" else l_ir
                        notes.append(
                            f"single-tube 4-primer ARMS (no restriction enzyme): "
                            f"WT={sorted([l_ctrl, ref_size], reverse=True)} bp, "
                            f"Het={sorted([l_ctrl, ref_size, var_size], reverse=True)} bp, "
                            f"Mut={sorted([l_ctrl, var_size], reverse=True)} bp"
                        )
                        notes.append(
                            "recommended primer ratio: 10:1 inner:outer (e.g. 0.5 uM each inner, "
                            "0.05-0.1 uM each outer) to balance all three bands"
                        )
                        penalty = (
                            of.penalty
                            + or_.penalty
                            + 1.5 * tm_spread
                            + max(0.0, params.max_hetero_dimer_dg - worst_dg)
                            + 0.02 * abs(l_ctrl - min(max_ctrl, 420))
                            + (0.0 if specific else 40.0)
                        )
                        candidates.append(
                            ArmsAssay(
                                name="",
                                outer_forward=of,
                                outer_reverse=or_,
                                inner_forward=inner_f,
                                inner_reverse=inner_r,
                                control_size=l_ctrl,
                                reference_size=ref_size,
                                variant_size=var_size,
                                worst_dimer_dg=worst_dg,
                                worst_3p_score=worst_tp,
                                tm_spread=tm_spread,
                                penalty=penalty,
                                specific=specific,
                                notes=notes,
                            )
                        )

    if not candidates:
        raise DesignError(
            f"no Tetra-Primer ARMS-PCR assay satisfied the separation (>={min_band_difference} bp) "
            f"and Tm constraints at position {variant_position + 1}. Try lowering "
            f"--min-band-difference or widening --min-tm/--max-tm / --max-product-size."
        )

    candidates.sort(key=lambda a: a.penalty)
    # Diversify outer primer positions so reported assays are genuinely distinct.
    chosen: list[ArmsAssay] = []
    for cand in candidates:
        if any(
            abs(cand.outer_forward.start - k.outer_forward.start) < 10
            and abs(cand.outer_reverse.end - k.outer_reverse.end) < 10
            for k in chosen
        ):
            continue
        chosen.append(cand)
        if len(chosen) >= max_assays:
            break
    for i, assay in enumerate(chosen, 1):
        assay.name = f"{name or template.name}_arms{i}"
    return chosen


__all__ = ["ArmsAssay", "ArmsInnerPrimer", "design_arms"]
