"""Dual-strain TU x AB proofing (GRCz12tu vs GRCz13ab, or any two haplotypes).

Zebrafish labs routinely cross or maintain alleles across Tübingen (TU) and AB
backgrounds. Now that both telomere-to-telomere references exist — ``GRCz12tu``
(Tübingen, GCF_049306965.2) and ``GRCz13ab`` (Mishima-AB, GCF_052040795.2) —
primers can be proofed directly against both strain genomes without needing a
pre-computed VCF lift-over.

This module implements a pure-Python anchored-banded sequence comparator that:

1. Finds unique k-mer anchors between two homologous loci and chains them via
   longest increasing subsequence (handles kilobase-scale sequences with indels
   in milliseconds, even inside WebAssembly / Pyodide).
2. Runs banded Needleman-Wunsch alignment across each inter-anchor gap to call
   every single-base substitution (SNV) and insertion/deletion (indel) in
   primary-template coordinates.
3. Emits a ready-to-use :class:`~danioprime.design.regions.IntervalSet` variant
   mask so that primers designed on ``GRCz12tu`` are automatically **TU+AB
   invariant**, or conversely flags sites that discriminate the two strains.
"""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass, field
from typing import Any

from ..design.regions import Interval, IntervalSet
from ..errors import SequenceError
from ..sequence import SeqRecord, revcomp
from ..specificity.scan import DEFAULT_RULES, PrimingRules, find_binding_sites, predict_amplicons
from ..thermo.nn import DEFAULT_CONDITIONS, SaltConditions


@dataclass(frozen=True, slots=True)
class StrainDiff:
    """One sequence difference between the primary (e.g. TU) and secondary (e.g. AB) locus."""

    start: int  # 0-based start on primary
    end: int  # 0-based half-open end on primary
    kind: str  # "snv", "del", "ins", "mnv"
    primary_allele: str
    secondary_allele: str
    secondary_pos: int

    @property
    def interval(self) -> Interval:
        if self.end > self.start:
            return Interval(self.start, self.end)
        # Insertion between bases: mask the immediately flanking primary base(s).
        return Interval(max(0, self.start - 1), self.start + 1)

    def to_dict(self) -> dict[str, Any]:
        return {
            "position_1based": self.start + 1,
            "end_1based": max(self.start + 1, self.end),
            "kind": self.kind,
            "primary_allele": self.primary_allele,
            "secondary_allele": self.secondary_allele,
            "secondary_position_1based": self.secondary_pos + 1,
        }


@dataclass(slots=True)
class DualStrainComparison:
    """Alignment summary and divergence mask between two strain sequences."""

    primary_name: str
    secondary_name: str
    primary_length: int
    secondary_length: int
    strand: str = "+"
    aligned_bases: int = 0
    matching_bases: int = 0
    differences: list[StrainDiff] = field(default_factory=list)
    mask: IntervalSet = field(default_factory=IntervalSet)
    notes: list[str] = field(default_factory=list)

    @property
    def identity(self) -> float:
        return self.matching_bases / self.aligned_bases if self.aligned_bases else 0.0

    @property
    def snv_count(self) -> int:
        return sum(1 for d in self.differences if d.kind == "snv")

    @property
    def indel_count(self) -> int:
        return sum(1 for d in self.differences if d.kind in {"ins", "del"})

    def summary(self) -> str:
        return (
            f"Dual-strain comparison ({self.primary_name} vs {self.secondary_name}, "
            f"strand {self.strand}): {100.0 * self.identity:.2f}% identity over "
            f"{self.aligned_bases:,} aligned bp; {self.snv_count} SNV(s), "
            f"{self.indel_count} indel(s), {self.mask.total_length} masked position(s)"
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "primary_name": self.primary_name,
            "secondary_name": self.secondary_name,
            "primary_length": self.primary_length,
            "secondary_length": self.secondary_length,
            "strand": self.strand,
            "aligned_bases": self.aligned_bases,
            "matching_bases": self.matching_bases,
            "identity_percent": round(100.0 * self.identity, 2),
            "snv_count": self.snv_count,
            "indel_count": self.indel_count,
            "masked_bases": self.mask.total_length,
            "differences": [d.to_dict() for d in self.differences[:200]],
            "notes": list(self.notes),
        }


def _find_unique_anchors(a: str, b: str, k: int) -> list[tuple[int, int]]:
    """Unique k-mer matches between *a* and *b*, chained into a colinear LIS."""
    if len(a) < k or len(b) < k:
        return []
    pos_a: dict[str, int] = {}
    dup_a: set[str] = set()
    for i in range(len(a) - k + 1):
        km = a[i : i + k]
        if "N" in km:
            continue
        if km in pos_a:
            dup_a.add(km)
        else:
            pos_a[km] = i

    pos_b: dict[str, int] = {}
    dup_b: set[str] = set()
    for j in range(len(b) - k + 1):
        km = b[j : j + k]
        if km not in pos_a or km in dup_a:
            continue
        if km in pos_b:
            dup_b.add(km)
        else:
            pos_b[km] = j

    pairs = sorted((pos_a[km], j) for km, j in pos_b.items() if km not in dup_b)
    if not pairs:
        return []

    # Longest increasing subsequence on j (with strictly increasing i, j).
    tails: list[int] = []
    tail_idx: list[int] = []
    prev = [-1] * len(pairs)
    for idx, (_i, j) in enumerate(pairs):
        pos = bisect_left(tails, j)
        if pos == len(tails):
            tails.append(j)
            tail_idx.append(idx)
        else:
            tails[pos] = j
            tail_idx[pos] = idx
        if pos > 0:
            prev[idx] = tail_idx[pos - 1]

    chain: list[tuple[int, int]] = []
    cur = tail_idx[-1]
    while cur != -1:
        chain.append(pairs[cur])
        cur = prev[cur]
    chain.reverse()

    # Merge overlapping/adjacent anchors into maximal exact match blocks (i, j, length).
    non_overlap: list[tuple[int, int]] = []
    last_i = last_j = -k
    for i, j in chain:
        if i >= last_i + k and j >= last_j + k:
            non_overlap.append((i, j))
            last_i, last_j = i, j
    return non_overlap


def _banded_nw(
    a: str,
    b: str,
    *,
    match: int = 2,
    mismatch: int = -3,
    gap: int = -4,
    max_band: int = 80,
) -> tuple[str, str]:
    """Banded Needleman-Wunsch alignment for short/medium inter-anchor segments."""
    n, m = len(a), len(b)
    if n == 0:
        return "-" * m, b
    if m == 0:
        return a, "-" * n
    if a == b:
        return a, b

    diff = abs(n - m)
    band = min(max(diff + 16, 24), max_band)
    if diff > band or (n * (2 * band + 1) > 450_000):
        # Fallback for very large unanchored structural insertions/deletions:
        # treat as a single indel block rather than timing out in pure Python.
        return a + "-" * m, "-" * n + b

    neg_inf = -(10**9)
    # dp[i][j] stored only for j in [lo, hi] around the diagonal.
    dp: list[dict[int, int]] = [{} for _ in range(n + 1)]
    bt: list[dict[int, int]] = [{} for _ in range(n + 1)]  # 0=diag, 1=up(del), 2=left(ins)

    dp[0][0] = 0
    for j in range(1, min(m, band) + 1):
        dp[0][j] = j * gap
        bt[0][j] = 2

    shift = m - n
    for i in range(1, n + 1):
        center = i + (shift * i) // max(1, n)
        j_lo = max(0, center - band)
        j_hi = min(m, center + band)
        row = dp[i]
        brow = bt[i]
        prev_row = dp[i - 1]
        ai = a[i - 1]
        for j in range(j_lo, j_hi + 1):
            best = neg_inf
            move = 0
            if j > 0 and (j - 1) in prev_row:
                sc = prev_row[j - 1] + (match if ai == b[j - 1] else mismatch)
                if sc > best:
                    best = sc
                    move = 0
            if j in prev_row:
                sc = prev_row[j] + gap
                if sc > best:
                    best = sc
                    move = 1
            if (j - 1) in row:
                sc = row[j - 1] + gap
                if sc > best:
                    best = sc
                    move = 2
            row[j] = best
            brow[j] = move

    if m not in dp[n]:
        return a + "-" * m, "-" * n + b

    al_a: list[str] = []
    al_b: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        move = bt[i].get(j, 1 if i > 0 else 2)
        if move == 0 and i > 0 and j > 0:
            al_a.append(a[i - 1])
            al_b.append(b[j - 1])
            i -= 1
            j -= 1
        elif move == 1 and i > 0:
            al_a.append(a[i - 1])
            al_b.append("-")
            i -= 1
        else:
            al_a.append("-")
            al_b.append(b[j - 1])
            j -= 1
    al_a.reverse()
    al_b.reverse()
    return "".join(al_a), "".join(al_b)


def _extract_diffs(
    al_a: str, al_b: str, a_offset: int, b_offset: int
) -> tuple[list[StrainDiff], int, int]:
    """Turn a pair of aligned strings into StrainDiff records and match counts."""
    diffs: list[StrainDiff] = []
    aligned = 0
    matched = 0
    ia = a_offset
    ib = b_offset
    idx = 0
    length = len(al_a)

    while idx < length:
        ca, cb = al_a[idx], al_b[idx]
        if ca == cb and ca != "-":
            aligned += 1
            matched += 1
            ia += 1
            ib += 1
            idx += 1
            continue
        if ca != "-" and cb != "-":
            aligned += 1
            diffs.append(
                StrainDiff(
                    start=ia,
                    end=ia + 1,
                    kind="snv",
                    primary_allele=ca,
                    secondary_allele=cb,
                    secondary_pos=ib,
                )
            )
            ia += 1
            ib += 1
            idx += 1
            continue
        if cb == "-":
            # Deletion in secondary relative to primary
            start_a, start_b = ia, ib
            buf: list[str] = []
            while idx < length and al_b[idx] == "-":
                buf.append(al_a[idx])
                ia += 1
                idx += 1
                aligned += 1
            diffs.append(
                StrainDiff(
                    start=start_a,
                    end=ia,
                    kind="del",
                    primary_allele="".join(buf),
                    secondary_allele="-",
                    secondary_pos=start_b,
                )
            )
            continue
        # Insertion in secondary relative to primary (ca == "-")
        start_a, start_b = ia, ib
        buf = []
        while idx < length and al_a[idx] == "-":
            buf.append(al_b[idx])
            ib += 1
            idx += 1
            aligned += 1
        diffs.append(
            StrainDiff(
                start=start_a,
                end=start_a,
                kind="ins",
                primary_allele="-",
                secondary_allele="".join(buf),
                secondary_pos=start_b,
            )
        )
    return diffs, aligned, matched


def compare_strain_loci(
    primary: SeqRecord,
    secondary: SeqRecord,
    *,
    pad_indels: int = 2,
    auto_orient: bool = True,
) -> DualStrainComparison:
    """Compare two homologous zebrafish strain loci (e.g. GRCz12tu vs GRCz13ab).

    Returns a :class:`DualStrainComparison` containing every SNV/indel and a
    masking :class:`IntervalSet` in *primary*'s 0-based coordinates.
    """
    a = primary.seq.upper()
    b_fwd = secondary.seq.upper()
    if not a or not b_fwd:
        raise SequenceError("both primary and secondary strain sequences must be non-empty")

    # Choose best k and orientation via anchor count.
    best_k = 15
    strand = "+"
    b = b_fwd
    anchors_fwd = _find_unique_anchors(a, b_fwd, 15)
    if len(anchors_fwd) < 3:
        anchors_fwd = _find_unique_anchors(a, b_fwd, 11)
        best_k = 11

    if auto_orient:
        b_rc = revcomp(b_fwd)
        anchors_rc = _find_unique_anchors(a, b_rc, best_k)
        if len(anchors_rc) > len(anchors_fwd):
            anchors = anchors_rc
            b = b_rc
            strand = "-"
        else:
            anchors = anchors_fwd
    else:
        anchors = anchors_fwd

    # Build segments between anchors: (a_start, a_end, b_start, b_end, is_exact)
    segments: list[tuple[int, int, int, int, bool]] = []
    cur_a = 0
    cur_b = 0
    for ai, bi in anchors:
        if ai > cur_a or bi > cur_b:
            segments.append((cur_a, ai, cur_b, bi, False))
        # Extend exact match rightwards past k.
        ext = best_k
        while (
            ai + ext < len(a)
            and bi + ext < len(b)
            and a[ai + ext] == b[bi + ext]
        ):
            ext += 1
        segments.append((ai, ai + ext, bi, bi + ext, True))
        cur_a = ai + ext
        cur_b = bi + ext
    if cur_a < len(a) or cur_b < len(b):
        segments.append((cur_a, len(a), cur_b, len(b), False))

    diffs: list[StrainDiff] = []
    total_aligned = 0
    total_matched = 0
    notes: list[str] = []

    if not anchors and max(len(a), len(b)) > 2000:
        notes.append(
            "no shared 11-mer anchors found between the two loci; check that both "
            "sequences represent the same homologous region"
        )

    for seg_idx, (sa, ea, sb, eb, is_exact) in enumerate(segments):
        if is_exact:
            span = ea - sa
            total_aligned += span
            total_matched += span
            continue
        # For unaligned leading/trailing overhangs (when one locus has longer flank),
        # only align the overlapping portion near the first/last anchor.
        if seg_idx == 0 and anchors:
            trim = min(ea - sa, eb - sb)
            if trim == 0:
                continue
            sa = ea - trim
            sb = eb - trim
        elif seg_idx == len(segments) - 1 and anchors:
            trim = min(ea - sa, eb - sb)
            if trim == 0:
                continue
            ea = sa + trim
            eb = sb + trim
        al_a, al_b = _banded_nw(a[sa:ea], b[sb:eb])
        seg_diffs, seg_al, seg_m = _extract_diffs(al_a, al_b, sa, sb)
        diffs.extend(seg_diffs)
        total_aligned += seg_al
        total_matched += seg_m

    mask_intervals: list[Interval] = []
    n = len(a)
    for d in diffs:
        iv = d.interval
        if d.kind in {"ins", "del"} and pad_indels > 0:
            iv = Interval(max(0, iv.start - pad_indels), min(n, iv.end + pad_indels))
        if len(iv) > 0:
            mask_intervals.append(iv)
    mask = IntervalSet(mask_intervals)

    return DualStrainComparison(
        primary_name=primary.name,
        secondary_name=secondary.name,
        primary_length=len(a),
        secondary_length=len(b),
        strand=strand,
        aligned_bases=total_aligned,
        matching_bases=total_matched,
        differences=diffs,
        mask=mask,
        notes=notes,
    )


def proof_pair_against_strain(
    fwd_seq: str,
    rev_seq: str,
    secondary: SeqRecord,
    *,
    expected_size: int,
    rules: PrimingRules = DEFAULT_RULES,
    conditions: SaltConditions = DEFAULT_CONDITIONS,
) -> dict[str, Any]:
    """Verify whether a primer pair designed on strain A amplifies strain B cleanly."""
    f_sites = find_binding_sites(
        fwd_seq, secondary, rules=rules, conditions=conditions, primer_name="F", priming_only=False
    )
    r_sites = find_binding_sites(
        rev_seq, secondary, rules=rules, conditions=conditions, primer_name="R", priming_only=False
    )
    f_best = f_sites[0] if f_sites else None
    r_best = r_sites[0] if r_sites else None
    amps = predict_amplicons(
        {"F": f_sites, "R": r_sites},
        min_size=max(30, expected_size - 500),
        max_size=expected_size + 500,
        require_priming=True,
    )
    best_amp = next(
        (a for a in amps if a.forward_primer == "F" and a.reverse_primer == "R"),
        amps[0] if amps else None,
    )
    if best_amp is None:
        status = "FAIL"
        verdict = f"no priming amplicon on {secondary.name}"
    elif best_amp.forward_site.mismatches == 0 and best_amp.reverse_site.mismatches == 0:
        delta = best_amp.size - expected_size
        status = "INVARIANT" if delta == 0 else "SIZE_SHIFT"
        verdict = (
            f"exact TU+AB match ({best_amp.size} bp)"
            if delta == 0
            else f"exact primer match, amplicon shifts by {delta:+d} bp ({best_amp.size} bp)"
        )
    else:
        status = "MISMATCH"
        verdict = (
            f"amplifies {secondary.name} ({best_amp.size} bp) with "
            f"F:{best_amp.forward_site.mismatches}mm / R:{best_amp.reverse_site.mismatches}mm"
        )
    return {
        "strain": secondary.name,
        "status": status,
        "verdict": verdict,
        "product_size": best_amp.size if best_amp else None,
        "size_delta": (best_amp.size - expected_size) if best_amp else None,
        "forward_mismatches": f_best.mismatches if f_best else None,
        "reverse_mismatches": r_best.mismatches if r_best else None,
        "forward_can_prime": bool(f_best and f_best.can_prime),
        "reverse_can_prime": bool(r_best and r_best.can_prime),
    }


__all__ = [
    "DualStrainComparison",
    "StrainDiff",
    "compare_strain_loci",
    "proof_pair_against_strain",
]
