"""Ohnolog-proof HCR v3.0 split-initiator in situ probe designer.

Third-generation in situ Hybridization Chain Reaction (HCR v3.0; Choi et al.
2018, *Development* 145:dev165753) uses cooperative **split-initiator probe
pairs**: two short 25-nt antisense DNA oligos hybridise to adjacent target
sites separated by a 2-nt gap on the sense mRNA, colocalising the two halves of
an HCR initiator (B1-B5) to trigger fluorescent hairpin polymerisation with
automatic background suppression.

Antiparallel geometry (verified against Choi et al. 2018, Fig. 1 & Table S1)::

    sense mRNA (5' -> 3'):
      5' --- [ upstream 25 nt: m[i:i+25] ] [gap: 2 nt] [ downstream 25 nt: m[i+27:i+52] ] --- 3'
             |||||||||||||||||||||||||||||             |||||||||||||||||||||||||||||||
      3' --- [   revcomp(m[i:i+25])      ]-5'       3'-[   revcomp(m[i+27:i+52])     ] --- 5'
                                          \\         /
                        5'-init_odd-sp_odd-^         ^-sp_even-init_even-3'

* **Odd probe (P1, 45 nt):** ``5' - initiator_odd (18 nt) + spacer_odd (2 nt) + revcomp(m[i:i+25]) - 3'``
* **Even probe (P2, 45 nt):** ``5' - revcomp(m[i+27:i+52]) + spacer_even (2 nt) + initiator_even (18 nt) - 3'``

Because both overhangs emerge from the central 2-nt gap, the two half-initiators
colocalise directly on target binding.

Zebrafish-specific advantages
-----------------------------
* **Ohnolog cross-hybridisation filter:** screens both 25-nt probe halves
  against the avoid-panel (e.g. ``myo7ab`` when probing ``myo7aa``), discarding
  any tile where a half shares excessive identity with a paralog — preventing
  silent dual-gene staining in zebrafish whole-mount embryos.
* **Strain-variant and repeat masking:** skips polymorphic SNPs (VCF/BED or
  TU vs AB divergences) and soft-masked repeats.
* **IDT oPool export:** outputs ready-to-order ``Pool name / Sequence`` TSV
  (default up to 20 or 33 pairs for IDT's lowest-cost oPool tier).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from ..design.regions import Interval, IntervalSet
from ..errors import DesignError
from ..sequence import SeqRecord, gc_percent, max_homopolymer, revcomp
from ..specificity.index import KmerIndex
from ..specificity.paralog import ParalogPanel
from ..thermo.nn import SaltConditions, tm
from ..thermo.structure import hairpin


@dataclass(frozen=True, slots=True)
class HcrAmplifier:
    """Published HCR v3.0 split-initiator overhang halves and 2-nt spacers (Choi et al. 2018)."""

    name: str
    odd_initiator: str
    odd_spacer: str
    even_spacer: str
    even_initiator: str
    source: str = "Choi et al. (2018) Development 145:dev165753, Table S1"

    def build_odd(self, upstream_25nt_sense: str) -> tuple[str, str]:
        """Return ``(ordered_uppercase, annotated_lowercase_tail)`` for odd probe P1."""
        hyb = revcomp(upstream_25nt_sense.upper())
        tail = self.odd_initiator + self.odd_spacer
        return tail + hyb, tail.lower() + hyb

    def build_even(self, downstream_25nt_sense: str) -> tuple[str, str]:
        """Return ``(ordered_uppercase, annotated_lowercase_tail)`` for even probe P2."""
        hyb = revcomp(downstream_25nt_sense.upper())
        tail = self.even_spacer + self.even_initiator
        return hyb + tail, hyb + tail.lower()


#: Verified Choi et al. (2018) HCR v3.0 split-initiator sequences (B1-B5).
HCR_AMPLIFIERS: dict[str, HcrAmplifier] = {
    "B1": HcrAmplifier(
        name="B1",
        odd_initiator="GAGGAGGGCAGCAAACGG",
        odd_spacer="AA",
        even_spacer="TA",
        even_initiator="GAAGAGTCTTCCTTTACG",
    ),
    "B2": HcrAmplifier(
        name="B2",
        odd_initiator="CCTCGTAAATCCTCATCA",
        odd_spacer="AA",
        even_spacer="AA",
        even_initiator="ATCATCCAGTAAACCGCC",
    ),
    "B3": HcrAmplifier(
        name="B3",
        odd_initiator="GTCCCTGCCTCTATATCT",
        odd_spacer="TT",
        even_spacer="TT",
        even_initiator="CCACTCAACTTTAACCCG",
    ),
    "B4": HcrAmplifier(
        name="B4",
        odd_initiator="CCTCAACCTACCTCCAAC",
        odd_spacer="AA",
        even_spacer="AT",
        even_initiator="TCTCACCATATTCGCTTC",
    ),
    "B5": HcrAmplifier(
        name="B5",
        odd_initiator="CTCACTCCCAATCTCTAT",
        odd_spacer="AA",
        even_spacer="AA",
        even_initiator="CTACCCTACAAATCCAAT",
    ),
}


@dataclass(slots=True)
class HcrProbePair:
    """One 52-nt HCR v3.0 split-initiator probe pair."""

    index: int
    name: str
    amplifier: str
    start: int  # 0-based start on sense transcript
    end: int  # 0-based half-open end (start + 52)
    odd_seq: str  # 5'->3' uppercase ready to order
    even_seq: str  # 5'->3' uppercase ready to order
    odd_annotated: str
    even_annotated: str
    odd_tm: float
    even_tm: float
    gc_percent: float
    worst_hairpin_dg: float
    paralog_max_identity: float = 0.0
    paralog_subject: str = ""
    score: float = 0.0

    @property
    def tm_diff(self) -> float:
        return abs(self.odd_tm - self.even_tm)

    def to_dict(self) -> dict[str, Any]:
        return {
            "index": self.index,
            "name": self.name,
            "amplifier": self.amplifier,
            "position_1based": f"{self.start + 1}-{self.end}",
            "start": self.start,
            "end": self.end,
            "odd_seq": self.odd_seq,
            "even_seq": self.even_seq,
            "odd_annotated": self.odd_annotated,
            "even_annotated": self.even_annotated,
            "odd_tm": round(self.odd_tm, 1),
            "even_tm": round(self.even_tm, 1),
            "tm_diff": round(self.tm_diff, 1),
            "gc_percent": round(self.gc_percent, 1),
            "worst_hairpin_dg": round(self.worst_hairpin_dg, 1),
            "paralog_max_identity_pct": round(100.0 * self.paralog_max_identity, 1),
            "paralog_subject": self.paralog_subject,
        }


@dataclass(slots=True)
class HcrDesign:
    """Complete HCR v3.0 split-initiator probe set."""

    transcript_name: str
    transcript_length: int
    amplifier: str
    pool_name: str
    probes: list[HcrProbePair] = field(default_factory=list)
    stats: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    def idt_opool_tsv(self) -> str:
        """IDT oPool bulk-order TSV (Pool name, Sequence)."""
        lines = ["Pool name\tSequence"]
        for p in self.probes:
            lines.append(f"{self.pool_name}\t{p.odd_seq}")
            lines.append(f"{self.pool_name}\t{p.even_seq}")
        return "\n".join(lines) + "\n"

    def probe_tsv(self) -> str:
        """Detailed probe pair table as TSV."""
        header = (
            "pair\tamplifier\tposition\todd_oligo_5to3\teven_oligo_5to3\t"
            "odd_tm\teven_tm\tgc_pct\thairpin_dg\tparalog_max_id_pct"
        )
        lines = [header]
        for p in self.probes:
            lines.append(
                "\t".join(
                    [
                        p.name,
                        p.amplifier,
                        f"{p.start + 1}-{p.end}",
                        p.odd_seq,
                        p.even_seq,
                        f"{p.odd_tm:.1f}",
                        f"{p.even_tm:.1f}",
                        f"{p.gc_percent:.1f}",
                        f"{p.worst_hairpin_dg:.1f}",
                        f"{100.0 * p.paralog_max_identity:.0f}",
                    ]
                )
            )
        return "\n".join(lines) + "\n"

    def to_dict(self) -> dict[str, Any]:
        return {
            "assay": "hcr-v3",
            "transcript": self.transcript_name,
            "transcript_length": self.transcript_length,
            "amplifier": self.amplifier,
            "pool_name": self.pool_name,
            "probe_pair_count": len(self.probes),
            "oligo_count": 2 * len(self.probes),
            "probes": [p.to_dict() for p in self.probes],
            "stats": dict(self.stats),
            "warnings": list(self.warnings),
        }


def _max_half_identity(half_sense: str, index: KmerIndex) -> tuple[float, str]:
    """Highest ungapped identity of a 25-nt sense half-site against the panel (both strands)."""
    k = index.k
    lp = len(half_sense)
    best_id = 0.0
    best_subj = ""
    for strand_seq in (half_sense, revcomp(half_sense)):
        checked: set[tuple[int, int]] = set()
        for off in range(0, lp - k + 1, 3):
            for sid, pos in index.lookup(strand_seq[off : off + k]):
                start = pos - off
                key = (sid, start)
                if key in checked:
                    continue
                checked.add(key)
                subj = index.subject(sid)
                if start < 0 or start + lp > len(subj.seq):
                    continue
                window = subj.seq[start : start + lp]
                matches = sum(1 for a, b in zip(strand_seq, window, strict=True) if a == b)
                ident = matches / lp
                if ident > best_id:
                    best_id = ident
                    best_subj = subj.name
                    if best_id >= 0.99:
                        return best_id, best_subj
    return best_id, best_subj


def _has_excessive_homopolymer(seq: str, max_gc_run: int = 4, max_at_run: int = 5) -> bool:
    for base in "GC":
        if base * (max_gc_run + 1) in seq:
            return True
    for base in "AT":
        if base * (max_at_run + 1) in seq:
            return True
    return False


def design_hcr_probes(
    transcript: SeqRecord,
    *,
    amplifier: str = "B1",
    max_pairs: int = 20,
    min_gc: float = 37.0,
    max_gc: float = 63.0,
    max_half_tm_diff: float = 6.0,
    max_hairpin_dg: float = -6.0,
    min_spacing: int = 2,
    skip_5p: int = 0,
    targets: IntervalSet | None = None,
    panel: ParalogPanel | None = None,
    max_paralog_identity: float = 0.76,
    variants: IntervalSet | None = None,
    softmask: IntervalSet | None = None,
    conditions: SaltConditions | None = None,
    pool_name: str | None = None,
) -> HcrDesign:
    """Design ohnolog-proof HCR v3.0 split-initiator probe pairs along a sense transcript.

    Parameters
    ----------
    transcript:
        Sense-strand mRNA / cDNA sequence (DNA alphabet, T not U).
    amplifier:
        HCR v3.0 amplifier channel: ``B1``, ``B2``, ``B3``, ``B4``, or ``B5``.
    max_pairs:
        Target number of non-overlapping 52-nt probe pairs (20 is standard for
        whole-mount zebrafish embryos; 33 fills IDT's lowest-cost oPool tier).
    max_paralog_identity:
        Reject any probe pair whose 25-nt halves share >= this fraction of
        identity (default 0.76 = 19/25 nt) with a sequence in *panel*.
    """
    amp_key = amplifier.strip().upper()
    if amp_key not in HCR_AMPLIFIERS:
        raise DesignError(
            f"unknown HCR v3.0 amplifier {amplifier!r}; choose from {', '.join(sorted(HCR_AMPLIFIERS))}"
        )
    amp = HCR_AMPLIFIERS[amp_key]

    seq = transcript.seq.upper()
    n = len(seq)
    if n < 52:
        raise DesignError(f"transcript {transcript.name} is {n} nt; HCR v3.0 needs at least 52 nt")

    # Hybridisation buffer (5x SSC ~ 750 mM Na+ equivalent, 30% formamide at 37C).
    # Standard monovalent 330 mM approximation is used for relative half-probe Tm uniformity.
    cond = conditions or SaltConditions(
        monovalent_mM=330.0, divalent_mM=0.0, dntp_mM=0.0, primer_nM=50.0
    )
    if softmask is None and transcript.softmask:
        softmask = IntervalSet(Interval(a, b) for a, b in transcript.softmask)
    variants = variants or IntervalSet()
    softmask = softmask or IntervalSet()
    targets = targets or IntervalSet()

    panel_index = KmerIndex.build(panel.records, k=8) if panel else None
    rejections: dict[str, int] = {}
    candidates: list[HcrProbePair] = []

    lo_start = max(0, skip_5p)
    step = 1 if n <= 4000 else 2
    for i in range(lo_start, n - 52 + 1, step):
        iv = Interval(i, i + 52)
        if targets and not any(t.contains_interval(iv) for t in targets):
            continue
        tile = seq[i : i + 52]
        if any(b not in "ACGT" for b in tile):
            rejections["ambiguous"] = rejections.get("ambiguous", 0) + 1
            continue
        if variants and variants.overlaps(iv):
            rejections["variant"] = rejections.get("variant", 0) + 1
            continue
        if softmask and softmask.overlap_length(iv) > 10:
            rejections["repeat-masked"] = rejections.get("repeat-masked", 0) + 1
            continue

        u_sense = tile[0:25]
        d_sense = tile[27:52]
        gc_u = gc_percent(u_sense)
        gc_d = gc_percent(d_sense)
        gc_all = 0.5 * (gc_u + gc_d)
        if not (min_gc <= gc_u <= max_gc and min_gc <= gc_d <= max_gc):
            rejections["gc"] = rejections.get("gc", 0) + 1
            continue
        if _has_excessive_homopolymer(u_sense) or _has_excessive_homopolymer(d_sense):
            rejections["homopolymer"] = rejections.get("homopolymer", 0) + 1
            continue

        tm_u = tm(u_sense, cond)
        tm_d = tm(d_sense, cond)
        if abs(tm_u - tm_d) > max_half_tm_diff:
            rejections["tm-imbalance"] = rejections.get("tm-imbalance", 0) + 1
            continue

        odd_seq, odd_ann = amp.build_odd(u_sense)
        even_seq, even_ann = amp.build_even(d_sense)
        hp_odd = hairpin(odd_seq, temp_c=37.0, conditions=cond).dg
        hp_even = hairpin(even_seq, temp_c=37.0, conditions=cond).dg
        worst_hp = min(hp_odd, hp_even)
        if worst_hp < max_hairpin_dg:
            rejections["hairpin"] = rejections.get("hairpin", 0) + 1
            continue

        paralog_id = 0.0
        paralog_subj = ""
        if panel_index is not None:
            id_u, subj_u = _max_half_identity(u_sense, panel_index)
            id_d, subj_d = _max_half_identity(d_sense, panel_index)
            if id_u >= id_d:
                paralog_id, paralog_subj = id_u, subj_u
            else:
                paralog_id, paralog_subj = id_d, subj_d
            if paralog_id >= max_paralog_identity:
                rejections["paralog-cross-hyb"] = rejections.get("paralog-cross-hyb", 0) + 1
                continue

        # Lower score = better probe pair (balanced GC near 50%, tight half Tm, low hairpin, low paralog id).
        score = (
            abs(gc_all - 50.0) * 0.25
            + abs(tm_u - tm_d) * 0.6
            + abs(worst_hp) * 0.4
            + paralog_id * 20.0
            + max(max_homopolymer(u_sense), max_homopolymer(d_sense)) * 0.3
        )
        candidates.append(
            HcrProbePair(
                index=0,
                name="",
                amplifier=amp_key,
                start=i,
                end=i + 52,
                odd_seq=odd_seq,
                even_seq=even_seq,
                odd_annotated=odd_ann,
                even_annotated=even_ann,
                odd_tm=tm_u,
                even_tm=tm_d,
                gc_percent=gc_all,
                worst_hairpin_dg=worst_hp,
                paralog_max_identity=paralog_id,
                paralog_subject=paralog_subj,
                score=score,
            )
        )

    # Select non-overlapping probes with weighted interval scheduling / greedy
    # quality-first placement, then distribute evenly across the transcript if
    # more non-overlapping pairs exist than max_pairs.
    candidates.sort(key=lambda c: c.score)
    non_overlapping: list[HcrProbePair] = []
    for cand in candidates:
        if any(
            not (cand.end + min_spacing <= kept.start or kept.end + min_spacing <= cand.start)
            for kept in non_overlapping
        ):
            continue
        non_overlapping.append(cand)
    non_overlapping.sort(key=lambda c: c.start)

    if len(non_overlapping) > max_pairs:
        # Evenly subsample across the transcript while preferring lower-score pairs
        # inside each spatial bin so coverage spans the full mRNA.
        chosen: list[HcrProbePair] = []
        bins = max_pairs
        for b in range(bins):
            lo_idx = (b * len(non_overlapping)) // bins
            hi_idx = ((b + 1) * len(non_overlapping)) // bins
            chunk = non_overlapping[lo_idx:hi_idx]
            if chunk:
                chosen.append(min(chunk, key=lambda c: c.score))
        chosen.sort(key=lambda c: c.start)
    else:
        chosen = non_overlapping

    clean_name = pool_name or f"{amp_key}_{transcript.name}_PP{len(chosen)}"
    for idx, probe in enumerate(chosen, 1):
        probe.index = idx
        probe.name = f"{transcript.name}_{amp_key}_P{idx}"

    warnings: list[str] = []
    if not chosen:
        top_reason = max(rejections, key=rejections.get) if rejections else "transcript length"
        warnings.append(
            f"no HCR v3.0 probe pairs passed filters (main filter: {top_reason}). "
            "Try widening GC% range or relaxing paralog identity threshold."
        )
    elif len(chosen) < 10:
        warnings.append(
            f"only {len(chosen)} non-overlapping probe pair(s) found; standard whole-mount "
            "zebrafish HCR v3.0 typically uses 15-20+ probe pairs for robust signal"
        )

    return HcrDesign(
        transcript_name=transcript.name,
        transcript_length=n,
        amplifier=amp_key,
        pool_name=clean_name,
        probes=chosen,
        stats={
            "tiles_passed": len(candidates),
            "non_overlapping_available": len(non_overlapping),
            "selected_pairs": len(chosen),
            "rejections": rejections,
        },
        warnings=warnings,
    )


__all__ = [
    "HCR_AMPLIFIERS",
    "HcrAmplifier",
    "HcrDesign",
    "HcrProbePair",
    "design_hcr_probes",
]
