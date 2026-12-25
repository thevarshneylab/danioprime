"""Size-staggered Multiplex Fluorescent PCR / CRISPR-STAT designer.

Zebrafish crispant screens routinely inject 2-6 gRNAs (or multiple paralogous
loci) simultaneously and read out editing efficiency in a single capillary
electrophoresis run (CRISPR-STAT, Carrington et al. 2015; Varshney et al. 2015).

Doing that by hand is tedious and error-prone:

1. Every locus needs a **non-overlapping amplicon size window** with enough
   breathing room (typically >=40 bp) that +/-15 bp NHEJ indels from locus A
   never overlap wild-type or mutant peaks from locus B — accounting for the
   **+25 bp shift** added by the M13F (18 nt) + pig-tail (7 nt) tails.
2. All ``2N`` primers sit in the **same PCR tube**, so every cross-locus primer
   pair (not just intra-locus F x R) must avoid strong 3' hetero-dimers and
   share a tight annealing Tm window.
3. Only **one** shared 6-FAM-M13F companion oligo is needed for the entire
   multiplex pool.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from ..config import DesignParams, get_preset
from ..design.pairing import PrimerPair
from ..design.pipeline import DesignRequest, run_design
from ..design.regions import Interval, IntervalSet
from ..errors import DesignError
from ..sequence import SeqRecord
from ..specificity.paralog import ParalogPanel
from ..thermo.structure import hetero_dimer, three_prime_dimer_score
from .tails import TAIL_SCHEMES, TAILS, ReactionPlan, reaction_plan


@dataclass(slots=True)
class MultiplexLocus:
    """One target locus to include in a multiplex fluorescent PCR tube."""

    name: str
    template: SeqRecord
    targets: IntervalSet = field(default_factory=IntervalSet)
    panel: ParalogPanel | None = None
    variants: IntervalSet = field(default_factory=IntervalSet)
    softmask: IntervalSet | None = None


@dataclass(slots=True)
class MultiplexDesign:
    """Complete single-tube multiplex fluorescent PCR design."""

    pairs: list[PrimerPair]
    scheme: str
    tail_shift: int
    size_windows: dict[str, tuple[int, int]]
    interaction_matrix: list[dict[str, Any]]
    worst_cross_dimer_dg: float
    worst_cross_3p_score: float
    tm_spread: float
    plan: ReactionPlan | None = None
    warnings: list[str] = field(default_factory=list)

    def peak_sizes(self) -> list[dict[str, Any]]:
        rows: list[dict[str, Any]] = []
        for pair in self.pairs:
            rows.append(
                {
                    "locus": pair.name,
                    "amplicon_bp": pair.product_size,
                    "peak_bp": pair.product_size + self.tail_shift,
                    "indel_window_bp": f"{pair.product_size + self.tail_shift - 15}-{pair.product_size + self.tail_shift + 15}",
                    "forward_tm": round(pair.forward.tm, 1),
                    "reverse_tm": round(pair.reverse.tm, 1),
                    "specific": pair.is_specific,
                }
            )
        rows.sort(key=lambda r: r["peak_bp"])
        return rows

    def to_dict(self) -> dict[str, Any]:
        return {
            "assay": "multiplex-fluorescent",
            "scheme": self.scheme,
            "tail_shift_bp": self.tail_shift,
            "worst_cross_dimer_dg": round(self.worst_cross_dimer_dg, 2),
            "worst_cross_3p_score": round(self.worst_cross_3p_score, 1),
            "tm_spread": round(self.tm_spread, 2),
            "peaks": self.peak_sizes(),
            "size_windows": {k: list(v) for k, v in self.size_windows.items()},
            "pairs": [p.to_dict() for p in self.pairs],
            "interactions": self.interaction_matrix,
            "reaction_plan": self.plan.to_dict() if self.plan else None,
            "warnings": list(self.warnings),
        }


def _tail_shift(scheme: str) -> int:
    mapping = TAIL_SCHEMES.get(scheme) or {}
    return sum(len(TAILS[t].seq) for t in mapping.values() if t in TAILS)


def design_multiplex(
    loci: Sequence[MultiplexLocus],
    params: DesignParams | None = None,
    *,
    scheme: str = "fluorescent",
    min_size: int = 90,
    max_size: int = 440,
    min_peak_gap: int = 40,
    candidates_per_locus: int = 8,
) -> MultiplexDesign:
    """Design a size-staggered, dimer-minimised multiplex PCR panel for 2-6 loci."""
    if len(loci) < 2:
        raise DesignError("multiplex design requires at least 2 loci (supply multiple FASTA records)")
    if len(loci) > 8:
        raise DesignError(
            f"received {len(loci)} loci; single-tube fluorescent multiplexes should keep to "
            "2-6 loci (max 8) to avoid peak crowding and primer-dimer load"
        )
    if scheme not in TAIL_SCHEMES:
        raise DesignError(f"unknown tail scheme {scheme!r}; available: {sorted(TAIL_SCHEMES)}")

    base_params = params or get_preset("genotyping-fluorescent")
    n = len(loci)

    def _min_needed(loc: MultiplexLocus) -> int:
        if not loc.targets:
            return base_params.min_length * 2 + 20
        starts = [iv.start for iv in loc.targets]
        ends = [iv.end for iv in loc.targets]
        return (max(ends) - min(starts)) + 2 * base_params.min_length + 10

    # Place loci with smaller minimum target spans into the shorter bins, and
    # loci with wider target exons into the larger bins so they never collide.
    ordered_loci = sorted(loci, key=lambda loc: (_min_needed(loc), len(loc.template.seq)))

    span_available = max_size - min_size
    min_window_width = 30
    total_gap = min_peak_gap * (n - 1)
    if span_available < n * min_window_width + total_gap:
        # Auto-expand max_size smoothly if user gave 5-6 loci with tight default max_size.
        max_size = min_size + n * 45 + total_gap
        span_available = max_size - min_size

    bin_width = max(min_window_width, (span_available - total_gap) // n)
    pools: list[list[PrimerPair]] = []
    windows: dict[str, tuple[int, int]] = {}
    warnings: list[str] = []

    cursor = min_size
    for idx, locus in enumerate(ordered_loci):
        needed = _min_needed(locus)
        lo = max(cursor, needed)
        hi = max(lo + bin_width, min(max_size, lo + bin_width))
        if idx == n - 1:
            hi = max(hi, max_size)
        if lo > cursor:
            warnings.append(
                f"shifted multiplex bin for {locus.name} up to {lo}-{hi} bp to span its target"
            )
        cursor = hi + min_peak_gap
        opt = (lo + hi) // 2
        windows[locus.name] = (lo, hi)

        # Ensure the locus isn't shorter than the assigned bin minimum.
        if len(locus.template.seq) < lo:
            raise DesignError(
                f"locus {locus.name!r} is only {len(locus.template.seq)} nt, shorter than "
                f"its staggered multiplex size window ({lo}-{hi} bp)"
            )

        sm = locus.softmask
        if sm is None and locus.template.softmask:
            sm = IntervalSet(Interval(a, b) for a, b in locus.template.softmask)

        loc_params = base_params.replace(
            min_product_size=lo,
            opt_product_size=opt,
            max_product_size=hi,
            max_pairs=candidates_per_locus,
        )
        req = DesignRequest(
            template=locus.template,
            params=loc_params,
            targets=locus.targets,
            excluded=locus.targets,
            variants=locus.variants,
            softmask=sm or IntervalSet(),
            panel=locus.panel,
            name=locus.name,
            context={"assay": "multiplex-fluorescent", "size_bin": [lo, hi]},
        )
        res = run_design(req)
        if not res.pairs:
            # Retry once with a slightly wider bin (+/-15 bp) before failing.
            lo2 = max(base_params.min_length * 2 + 10, lo - 15)
            hi2 = min(len(locus.template.seq), hi + 15)
            res = run_design(
                DesignRequest(
                    template=locus.template,
                    params=base_params.replace(
                        min_product_size=lo2,
                        opt_product_size=(lo2 + hi2) // 2,
                        max_product_size=hi2,
                        max_pairs=candidates_per_locus,
                    ),
                    targets=locus.targets,
                    excluded=locus.targets,
                    variants=locus.variants,
                    softmask=sm or IntervalSet(),
                    panel=locus.panel,
                    name=locus.name,
                    context={"assay": "multiplex-fluorescent", "size_bin": [lo2, hi2]},
                )
            )
            windows[locus.name] = (lo2, hi2)
            if res.pairs:
                warnings.append(
                    f"widened size window for {locus.name} to {lo2}-{hi2} bp to find clean primers"
                )
        if not res.pairs:
            raise DesignError(
                f"no usable primer pair found for multiplex locus {locus.name!r} in "
                f"{lo}-{hi} bp ({res.diagnosis()})"
            )
        pools.append(res.pairs[:candidates_per_locus])

    # Precompute cross-pair dimer cache between individual oligo sequences.
    dimer_cache: dict[tuple[str, str], tuple[float, float]] = {}

    def pair_cross(seq_a: str, seq_b: str) -> tuple[float, float]:
        key = (seq_a, seq_b) if seq_a <= seq_b else (seq_b, seq_a)
        hit = dimer_cache.get(key)
        if hit is not None:
            return hit
        dg = hetero_dimer(
            seq_a, seq_b, temp_c=base_params.anneal_temp_c, conditions=base_params.conditions
        ).dg
        tp = three_prime_dimer_score(seq_a, seq_b)
        dimer_cache[key] = (dg, tp)
        return dg, tp

    def cross_penalty(pair_a: PrimerPair, pair_b: PrimerPair) -> tuple[float, float, float]:
        worst_dg = 0.0
        worst_tp = 0.0
        cost = 0.0
        for sa in (pair_a.forward.seq, pair_a.reverse.seq):
            for sb in (pair_b.forward.seq, pair_b.reverse.seq):
                dg, tp = pair_cross(sa, sb)
                if dg < worst_dg:
                    worst_dg = dg
                if tp > worst_tp:
                    worst_tp = tp
                if dg < base_params.max_hetero_dimer_dg:
                    cost += 2.0 * (base_params.max_hetero_dimer_dg - dg)
                if tp > base_params.max_three_prime_dimer_score:
                    cost += 1.5 * (tp - base_params.max_three_prime_dimer_score)
        # Also penalise peak collision if widened bins came too close.
        gap = abs(pair_a.product_size - pair_b.product_size)
        if gap < min_peak_gap:
            cost += 5.0 * (min_peak_gap - gap)
        return cost, worst_dg, worst_tp

    # Beam search across loci (beam width 16) to jointly optimise cross-dimers,
    # Tm uniformity, and individual pair quality in fast polynomial time.
    beam: list[tuple[float, list[PrimerPair]]] = [
        (p.penalty, [p]) for p in pools[0]
    ]
    beam.sort(key=lambda x: x[0])
    beam = beam[:16]

    for pool in pools[1:]:
        next_beam: list[tuple[float, list[PrimerPair]]] = []
        for score_so_far, chosen_so_far in beam:
            for cand in pool:
                add_cost = cand.penalty
                for prev in chosen_so_far:
                    c_pen, _, _ = cross_penalty(prev, cand)
                    add_cost += c_pen
                # Keep annealing Tm tight across the whole tube.
                tms = [
                    pr.tm
                    for pair in (*chosen_so_far, cand)
                    for pr in (pair.forward, pair.reverse)
                ]
                tm_pen = max(0.0, (max(tms) - min(tms)) - 2.0) * 3.0
                next_beam.append((score_so_far + add_cost + tm_pen, [*chosen_so_far, cand]))
        next_beam.sort(key=lambda x: x[0])
        beam = next_beam[:16]

    selected = beam[0][1]
    # Rename pairs cleanly to locus names.
    for locus, pair in zip(loci, selected, strict=True):
        pair.name = locus.name

    # Build full 2N x 2N pairwise interaction table.
    oligos: list[tuple[str, str]] = []
    for pair in selected:
        oligos.append((f"{pair.name}_F", pair.forward.seq))
        oligos.append((f"{pair.name}_R", pair.reverse.seq))

    interactions: list[dict[str, Any]] = []
    worst_dg = 0.0
    worst_tp = 0.0
    for i in range(len(oligos)):
        for j in range(i + 1, len(oligos)):
            na, sa = oligos[i]
            nb, sb = oligos[j]
            dg, tp = pair_cross(sa, sb)
            if dg < worst_dg:
                worst_dg = dg
            if tp > worst_tp:
                worst_tp = tp
            same_locus = na.rsplit("_", 1)[0] == nb.rsplit("_", 1)[0]
            if not same_locus or dg < base_params.max_hetero_dimer_dg:
                interactions.append(
                    {
                        "pair": f"{na} x {nb}",
                        "same_locus": same_locus,
                        "dimer_dg": round(dg, 2),
                        "three_prime_score": round(tp, 1),
                        "verdict": "watch" if dg < base_params.max_hetero_dimer_dg else "ok",
                    }
                )
    interactions.sort(key=lambda r: (r["dimer_dg"], -r["three_prime_score"]))

    all_tms = [pr.tm for pair in selected for pr in (pair.forward, pair.reverse)]
    tm_spread = max(all_tms) - min(all_tms)
    if worst_dg < base_params.max_hetero_dimer_dg:
        warnings.append(
            f"strongest cross-locus hetero-dimer is {worst_dg:.1f} kcal/mol "
            f"(limit {base_params.max_hetero_dimer_dg:.1f}); inspect the interaction matrix before pooling"
        )
    if tm_spread > 3.0:
        warnings.append(
            f"primer Tm spread across the multiplex tube is {tm_spread:.1f}C; "
            "use the lower end of the range or touchdown PCR"
        )

    plan = reaction_plan(selected, scheme=scheme) if scheme and scheme != "none" else None
    return MultiplexDesign(
        pairs=selected,
        scheme=scheme,
        tail_shift=_tail_shift(scheme),
        size_windows=windows,
        interaction_matrix=interactions,
        worst_cross_dimer_dg=worst_dg,
        worst_cross_3p_score=worst_tp,
        tm_spread=tm_spread,
        plan=plan,
        warnings=warnings,
    )


__all__ = ["MultiplexDesign", "MultiplexLocus", "design_multiplex"]
