"""Batch GRCz11 -> GRCz12tu / GRCz13ab primer migrator & auditor.

Zebrafish labs moving from GRCz11 (danRer11) to the telomere-to-telomere
``GRCz12tu`` and ``GRCz13ab`` assemblies often have dozens to hundreds of legacy
primer pairs in lab spreadsheets. Rather than redesigning everything blindly,
this module audits existing pairs directly against the new assembly sequence(s):

* Confirms whether both primers still prime under :class:`PrimingRules` (real
  3'-end extension physics, not naive substring search).
* Detects amplicon size shifts caused by newly resolved assembly gaps or
  structural differences between GRCz11 and GRCz12tu/GRCz13ab.
* Flags primers landing in RepeatMasker soft-masked sequence, strain variants,
  or TU-vs-AB divergences (``GRCz12tu`` vs ``GRCz13ab``).
* Screens against an avoid-panel (ohnologs) for cross-amplification.
* Optionally suggests a clean drop-in replacement pair for any failed assay.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from ..config import DesignParams
from ..design.pipeline import DesignRequest, run_design
from ..design.regions import Interval, IntervalSet
from ..errors import DanioPrimeError
from ..sequence import SeqRecord, normalise
from ..specificity.paralog import ParalogPanel, assess_pair
from ..specificity.scan import (
    BindingSite,
    PrimingRules,
    find_binding_sites,
    predict_amplicons,
)
from ..variants.dual_strain import proof_pair_against_strain


@dataclass(frozen=True, slots=True)
class LegacyPairInput:
    """One existing primer pair to audit against a target assembly/locus."""

    name: str
    forward: str
    reverse: str
    expected_size: int | None = None


@dataclass(slots=True)
class PrimerAuditRecord:
    """Audit outcome for a single primer pair."""

    name: str
    forward: str
    reverse: str
    status: str  # "PASS", "WARN", "FAIL"
    target_name: str
    product_size: int | None = None
    expected_size: int | None = None
    size_delta: int | None = None
    amplicon_1based: str = ""
    forward_site: BindingSite | None = None
    reverse_site: BindingSite | None = None
    forward_softmask_pct: float = 0.0
    reverse_softmask_pct: float = 0.0
    variant_hits: int = 0
    paralog_amplicons: int = 0
    secondary_strain: dict[str, Any] | None = None
    reasons: list[str] = field(default_factory=list)
    replacement: dict[str, Any] | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "forward": self.forward,
            "reverse": self.reverse,
            "status": self.status,
            "target": self.target_name,
            "product_size": self.product_size,
            "expected_size": self.expected_size,
            "size_delta": self.size_delta,
            "amplicon_1based": self.amplicon_1based,
            "forward_mismatches": self.forward_site.mismatches if self.forward_site else None,
            "reverse_mismatches": self.reverse_site.mismatches if self.reverse_site else None,
            "forward_can_prime": bool(self.forward_site and self.forward_site.can_prime),
            "reverse_can_prime": bool(self.reverse_site and self.reverse_site.can_prime),
            "forward_softmask_pct": round(self.forward_softmask_pct, 1),
            "reverse_softmask_pct": round(self.reverse_softmask_pct, 1),
            "variant_hits": self.variant_hits,
            "paralog_amplicons": self.paralog_amplicons,
            "secondary_strain": self.secondary_strain,
            "reasons": list(self.reasons),
            "replacement": self.replacement,
        }


def parse_primer_pairs_text(text: str) -> list[LegacyPairInput]:
    """Parse pasted primer pairs in TSV/CSV/whitespace format.

    Accepted line shapes (blank lines and ``#`` comments ignored; header lines
    containing ``forward``/``reverse`` are skipped automatically):

    * ``name  FORWARD_SEQ  REVERSE_SEQ``
    * ``name  FORWARD_SEQ  REVERSE_SEQ  expected_bp``
    * ``FORWARD_SEQ  REVERSE_SEQ`` (auto-named ``pair1``, ``pair2``, ...)
    * ``name=FORWARD_SEQ,REVERSE_SEQ``
    """
    raw = (text or "").strip()
    if not raw:
        raise DanioPrimeError("paste at least one primer pair (name  forward  reverse)")
    pairs: list[LegacyPairInput] = []
    for lineno, line in enumerate(raw.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if "=" in s and "\t" not in s:
            name_part, _, rest = s.partition("=")
            pieces = [p.strip() for p in rest.replace(",", " ").split() if p.strip()]
            if len(pieces) < 2:
                raise DanioPrimeError(
                    f"line {lineno}: expected name=FORWARD,REVERSE, got {s!r}"
                )
            exp = int(pieces[2]) if len(pieces) >= 3 and pieces[2].isdigit() else None
            pairs.append(
                LegacyPairInput(
                    name=name_part.strip() or f"pair{len(pairs) + 1}",
                    forward=normalise(pieces[0]),
                    reverse=normalise(pieces[1]),
                    expected_size=exp,
                )
            )
            continue

        parts = [p.strip() for p in (s.split("\t") if "\t" in s else s.replace(",", " ").split()) if p.strip()]
        low = [p.lower() for p in parts]
        if any(h in low for h in ("forward", "forward_seq", "fwd", "primer_f")):
            continue
        if len(parts) == 2:
            pairs.append(
                LegacyPairInput(
                    name=f"pair{len(pairs) + 1}",
                    forward=normalise(parts[0]),
                    reverse=normalise(parts[1]),
                )
            )
        elif len(parts) >= 3:
            exp = None
            if len(parts) >= 4:
                cleaned = parts[3].lower().removesuffix("bp").strip()
                if cleaned.isdigit():
                    exp = int(cleaned)
            pairs.append(
                LegacyPairInput(
                    name=parts[0],
                    forward=normalise(parts[1]),
                    reverse=normalise(parts[2]),
                    expected_size=exp,
                )
            )
        else:
            raise DanioPrimeError(
                f"line {lineno}: expected 'name forward reverse [expected_size]', got {s!r}"
            )
    if not pairs:
        raise DanioPrimeError("no primer pairs found in input")
    return pairs


def audit_primer_pairs(
    pairs: Sequence[LegacyPairInput],
    target: SeqRecord,
    params: DesignParams | None = None,
    *,
    secondary_strain: SeqRecord | None = None,
    old_template: SeqRecord | None = None,
    panel: ParalogPanel | None = None,
    variants: IntervalSet | None = None,
    softmask: IntervalSet | None = None,
    max_product_size: int = 5000,
    redesign_failed: bool = False,
) -> list[PrimerAuditRecord]:
    """Audit existing primer pairs against a target (e.g. GRCz12tu) locus."""
    params = params or DesignParams()
    rules = PrimingRules(
        clean_three_prime=min(3, params.priming_three_prime_window),
        three_prime_window=params.priming_three_prime_window,
        max_mismatches=params.priming_max_mismatches,
    )
    if softmask is None and target.softmask:
        softmask = IntervalSet(Interval(a, b) for a, b in target.softmask)
    softmask = softmask or IntervalSet()
    variants = variants or IntervalSet()

    records: list[PrimerAuditRecord] = []
    for item in pairs:
        expected = item.expected_size
        if expected is None and old_template is not None:
            old_f = find_binding_sites(
                item.forward, old_template, rules=rules, conditions=params.conditions, primer_name="F"
            )
            old_r = find_binding_sites(
                item.reverse, old_template, rules=rules, conditions=params.conditions, primer_name="R"
            )
            old_amps = predict_amplicons(
                {"F": old_f, "R": old_r}, min_size=30, max_size=max_product_size, require_priming=True
            )
            old_fr = [a for a in old_amps if a.forward_primer == "F" and a.reverse_primer == "R"]
            if old_fr:
                expected = old_fr[0].size

        f_sites = find_binding_sites(
            item.forward, target, rules=rules, conditions=params.conditions, primer_name="F"
        )
        r_sites = find_binding_sites(
            item.reverse, target, rules=rules, conditions=params.conditions, primer_name="R"
        )
        f_best = f_sites[0] if f_sites else None
        r_best = r_sites[0] if r_sites else None

        amps = predict_amplicons(
            {"F": f_sites, "R": r_sites},
            min_size=30,
            max_size=max_product_size,
            require_priming=True,
        )
        fr_amps = [a for a in amps if a.forward_primer == "F" and a.reverse_primer == "R"]
        best_amp = fr_amps[0] if fr_amps else (amps[0] if amps else None)

        reasons: list[str] = []
        severity = 0  # 0=PASS, 1=WARN, 2=FAIL

        if best_amp is None:
            severity = 2
            if f_best is None:
                reasons.append(f"forward primer has no binding site on {target.name}")
            elif not f_best.can_prime:
                reasons.append(f"forward primer cannot extend ({f_best.note})")
            if r_best is None:
                reasons.append(f"reverse primer has no binding site on {target.name}")
            elif not r_best.can_prime:
                reasons.append(f"reverse primer cannot extend ({r_best.note})")
            if f_best and f_best.can_prime and r_best and r_best.can_prime:
                reasons.append(
                    f"both primers bind {target.name} but do not form a {30}-{max_product_size} bp product "
                    "(check orientation or locus span)"
                )
        else:
            f_used = best_amp.forward_site
            r_used = best_amp.reverse_site
            f_best, r_best = f_used, r_used
            if best_amp.is_same_primer:
                severity = 2
                reasons.append("only a self-pair product (same oligo at both ends) is predicted")
            if f_used.mismatches > 0:
                severity = max(severity, 1)
                reasons.append(f"forward primer has {f_used.mismatches} mismatch(es) on {target.name}")
            if r_used.mismatches > 0:
                severity = max(severity, 1)
                reasons.append(f"reverse primer has {r_used.mismatches} mismatch(es) on {target.name}")
            if len(fr_amps) > 1:
                severity = max(severity, 1)
                reasons.append(f"predicts {len(fr_amps)} amplicons on {target.name} (multi-copy site)")

        f_sm = r_sm = 0.0
        var_hits = 0
        if f_best is not None:
            fp = Interval(f_best.start, f_best.end)
            if softmask:
                f_sm = 100.0 * softmask.overlap_length(fp) / max(1, len(fp))
                if f_sm > 50.0:
                    severity = max(severity, 1)
                    reasons.append(f"forward primer is {f_sm:.0f}% repeat-masked")
            if variants:
                hits = variants.positions_in(fp)
                var_hits += len(hits)
                if hits:
                    tp = Interval(f_best.end - 5, f_best.end) if f_best.strand == "+" else Interval(f_best.start, f_best.start + 5)
                    if any(h in tp for h in hits):
                        severity = 2
                        reasons.append("forward primer overlaps a strain variant in its 3' 5-nt window")
                    else:
                        severity = max(severity, 1)
                        reasons.append(f"forward primer overlaps {len(hits)} internal strain variant(s)")
        if r_best is not None:
            rp = Interval(r_best.start, r_best.end)
            if softmask:
                r_sm = 100.0 * softmask.overlap_length(rp) / max(1, len(rp))
                if r_sm > 50.0:
                    severity = max(severity, 1)
                    reasons.append(f"reverse primer is {r_sm:.0f}% repeat-masked")
            if variants:
                hits = variants.positions_in(rp)
                var_hits += len(hits)
                if hits:
                    tp = Interval(r_best.end - 5, r_best.end) if r_best.strand == "+" else Interval(r_best.start, r_best.start + 5)
                    if any(h in tp for h in hits):
                        severity = 2
                        reasons.append("reverse primer overlaps a strain variant in its 3' 5-nt window")
                    else:
                        severity = max(severity, 1)
                        reasons.append(f"reverse primer overlaps {len(hits)} internal strain variant(s)")

        prod_size = best_amp.size if best_amp else None
        size_delta = (prod_size - expected) if (prod_size is not None and expected is not None) else None
        if size_delta is not None and size_delta != 0:
            severity = max(severity, 1)
            reasons.append(f"amplicon size shifted by {size_delta:+d} bp ({expected} -> {prod_size} bp)")

        paralog_n = 0
        if panel:
            p_amps, _ = assess_pair(
                item.forward,
                item.reverse,
                panel,
                min_size=30,
                max_size=max_product_size,
                rules=rules,
                conditions=params.conditions,
            )
            paralog_n = len(p_amps)
            if paralog_n:
                severity = 2
                subs = sorted({a.subject for a in p_amps})
                reasons.append(f"co-amplifies avoid-panel: {', '.join(subs)}")

        sec_info = None
        if secondary_strain is not None and prod_size is not None:
            sec_info = proof_pair_against_strain(
                item.forward,
                item.reverse,
                secondary_strain,
                expected_size=prod_size,
                rules=rules,
                conditions=params.conditions,
            )
            if sec_info["status"] == "FAIL":
                severity = 2
                reasons.append(f"fails on {secondary_strain.name}: {sec_info['verdict']}")
            elif sec_info["status"] in {"MISMATCH", "SIZE_SHIFT"}:
                severity = max(severity, 1)
                reasons.append(f"{secondary_strain.name}: {sec_info['verdict']}")

        status = ("PASS", "WARN", "FAIL")[severity]
        if not reasons:
            reasons.append(f"clean exact match on {target.name}")

        replacement = None
        if redesign_failed and status == "FAIL" and len(target.seq) >= params.min_product_size:
            redesign = run_design(
                DesignRequest(
                    template=target,
                    params=params.replace(max_pairs=1),
                    panel=panel,
                    variants=variants,
                    softmask=softmask,
                    name=f"{item.name}_v2",
                    context={"assay": "migration-redesign"},
                )
            )
            if redesign.best:
                p = redesign.best
                replacement = {
                    "name": p.name,
                    "forward": p.forward.seq,
                    "reverse": p.reverse.seq,
                    "product_size": p.product_size,
                    "forward_tm": round(p.forward.tm, 1),
                    "reverse_tm": round(p.reverse.tm, 1),
                    "amplicon_1based": p.amplicon_interval.as_one_based(),
                }

        records.append(
            PrimerAuditRecord(
                name=item.name,
                forward=item.forward,
                reverse=item.reverse,
                status=status,
                target_name=target.name,
                product_size=prod_size,
                expected_size=expected,
                size_delta=size_delta,
                amplicon_1based=(
                    f"{best_amp.forward_site.start + 1}-{best_amp.reverse_site.end}"
                    if best_amp
                    else ""
                ),
                forward_site=f_best,
                reverse_site=r_best,
                forward_softmask_pct=f_sm,
                reverse_softmask_pct=r_sm,
                variant_hits=var_hits,
                paralog_amplicons=paralog_n,
                secondary_strain=sec_info,
                reasons=reasons,
                replacement=replacement,
            )
        )
    return records


__all__ = [
    "LegacyPairInput",
    "PrimerAuditRecord",
    "audit_primer_pairs",
    "parse_primer_pairs_text",
]
