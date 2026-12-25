"""dCAPS: turning a point difference into a length difference.

A 1-2 bp indel or a single substitution cannot be called on a gel from product
size. dCAPS (Neff et al. 1998, *Plant J.* 14:387) solves this by introducing
deliberate mismatches into one primer so that, together with the variant base
supplied by the template, a restriction site exists in one allele and not the
other. The digest then gives two bands for one allele and one for the other --
a robust, equipment-free readout.

Geometry
--------
For a forward dCAPS primer the recognition site must straddle the primer's 3'
end::

      primer (we control these bases)      template (fixed, allele-specific)
    5'-...............................|...................................-3'
                        [ recognition site spans the boundary ]
                                         ^ variant position

Two constraints follow, and both are easy to get wrong by hand:

* the variant must lie **downstream** of the primer's 3' end. If the primer
  covers the variant, the primer's own sequence overwrites it and both alleles
  give an identical product.
* every site position downstream of the primer, other than the variant itself,
  must already match the template. Those bases cannot be changed.

The mismatches needed are then just the site positions inside the primer that
differ from the template. Fewer is better: one introduced mismatch usually
amplifies indistinguishably from a perfect primer, two is often acceptable,
three rarely works.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any, Literal

from ..config import DesignParams
from ..design.candidate import (
    Primer,
    TemplateContext,
    enumerate_candidates,
    evaluate_primer,
)
from ..design.pairing import PrimerPair, score_pair
from ..design.pipeline import DesignRequest, run_design
from ..design.regions import Interval, IntervalSet
from ..design.scoring import score_primer
from ..errors import DesignError
from ..sequence import SeqRecord, revcomp
from ..specificity.paralog import (
    ParalogPanel,
    assess_pair,
    assess_primer,
    summarise_panel_amplicons,
)
from ..thermo.backend import get_backend
from ..thermo.nn import imperfect_duplex_tm
from ..thermo.structure import hetero_dimer, three_prime_dimer_score
from .enzymes import DEFAULT_ENZYMES, Enzyme, digest_fragments, site_matches

CutAllele = Literal["variant", "reference"]


@dataclass(slots=True)
class DcapsPrimer:
    """A mismatch-carrying (or 0-mismatch CAPS) primer that creates an allele-specific site."""

    seq: str
    start: int
    end: int
    orientation: Literal["F", "R"]
    enzyme: Enzyme
    site_start: int
    mismatch_offsets_from_3p: tuple[int, ...]
    cut_allele: CutAllele
    variant_position: int
    template_seq: str = ""
    mismatch_tm: float = 0.0

    @property
    def mismatches(self) -> int:
        return len(self.mismatch_offsets_from_3p)

    @property
    def nearest_mismatch_to_3p(self) -> int | None:
        return min(self.mismatch_offsets_from_3p) + 1 if self.mismatch_offsets_from_3p else None

    def to_dict(self) -> dict[str, Any]:
        return {
            "seq": self.seq,
            "template_seq": self.template_seq,
            "orientation": self.orientation,
            "position_1based": f"{self.start + 1}-{self.end}",
            "enzyme": self.enzyme.name,
            "enzyme_site": self.enzyme.display,
            "site_start_1based": self.site_start + 1,
            "introduced_mismatches": self.mismatches,
            "mismatch_offsets_from_3p": list(self.mismatch_offsets_from_3p),
            "nearest_mismatch_nt_from_3p": self.nearest_mismatch_to_3p,
            "mismatch_tm": round(self.mismatch_tm, 2) if self.mismatch_tm else None,
            "cut_allele": self.cut_allele,
            "variant_position_1based": self.variant_position + 1,
        }


@dataclass(slots=True)
class CapsAssay:
    """A natural 0-mismatch RFLP / CAPS assay where standard flanking primers bracket a
    naturally allele-specific restriction site."""

    enzyme: Enzyme
    cut_allele: CutAllele
    site_start: int
    variant_position: int
    pair: PrimerPair
    reference_fragments: list[int] = field(default_factory=list)
    variant_fragments: list[int] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    name: str = ""

    @property
    def product_size(self) -> int:
        return self.pair.product_size

    @property
    def discriminating(self) -> bool:
        return sorted(self.reference_fragments) != sorted(self.variant_fragments)

    @property
    def diagnostic_bands(self) -> tuple[list[int], list[int]]:
        ref = sorted(self.reference_fragments)
        var = sorted(self.variant_fragments)
        shared = []
        pool = list(var)
        for band in ref:
            if band in pool:
                pool.remove(band)
                shared.append(band)
        ref_only = list(ref)
        for band in shared:
            ref_only.remove(band)
        return ref_only, pool

    @property
    def smallest_diagnostic_band(self) -> int:
        ref_only, var_only = self.diagnostic_bands
        bands = ref_only + var_only
        return min(bands) if bands else 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "assay_kind": "CAPS",
            "enzyme": self.enzyme.name,
            "enzyme_site": self.enzyme.display,
            "site_start_1based": self.site_start + 1,
            "cut_allele": self.cut_allele,
            "introduced_mismatches": 0,
            "product_size": self.product_size,
            "reference_fragments": sorted(self.reference_fragments, reverse=True),
            "variant_fragments": sorted(self.variant_fragments, reverse=True),
            "diagnostic_bands_reference_only": sorted(self.diagnostic_bands[0], reverse=True),
            "diagnostic_bands_variant_only": sorted(self.diagnostic_bands[1], reverse=True),
            "discriminating": self.discriminating,
            "smallest_diagnostic_band": self.smallest_diagnostic_band,
            "notes": list(self.notes),
            "pair": self.pair.to_dict(),
        }


@dataclass(slots=True)
class DcapsAssay:
    """A complete dCAPS assay: the two primers and the predicted digest."""

    dcaps_primer: DcapsPrimer
    partner: Primer
    product_size: int
    reference_fragments: list[int] = field(default_factory=list)
    variant_fragments: list[int] = field(default_factory=list)
    pair: PrimerPair | None = None
    penalty: float = 0.0
    notes: list[str] = field(default_factory=list)
    name: str = ""

    @property
    def discriminating(self) -> bool:
        """True if the two allele digests give distinguishable band patterns."""
        return sorted(self.reference_fragments) != sorted(self.variant_fragments)

    @property
    def diagnostic_bands(self) -> tuple[list[int], list[int]]:
        """Bands present in one allele's digest but not the other's.

        These are what the call is actually made on. Pre-existing sites
        elsewhere in the amplicon produce bands common to both alleles, which
        are reassuring as a digest control but carry no genotype information.
        """
        ref = sorted(self.reference_fragments)
        var = sorted(self.variant_fragments)
        shared = []
        pool = list(var)
        for band in ref:
            if band in pool:
                pool.remove(band)
                shared.append(band)
        ref_only = list(ref)
        for band in shared:
            ref_only.remove(band)
        return ref_only, pool

    @property
    def smallest_diagnostic_band(self) -> int:
        """Smallest band that carries genotype information."""
        ref_only, var_only = self.diagnostic_bands
        bands = ref_only + var_only
        return min(bands) if bands else 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "assay_kind": "CAPS" if self.dcaps_primer.mismatches == 0 else "dCAPS",
            "product_size": self.product_size,
            "enzyme": self.dcaps_primer.enzyme.name,
            "cut_allele": self.dcaps_primer.cut_allele,
            "introduced_mismatches": self.dcaps_primer.mismatches,
            "reference_fragments": sorted(self.reference_fragments, reverse=True),
            "variant_fragments": sorted(self.variant_fragments, reverse=True),
            "diagnostic_bands_reference_only": sorted(self.diagnostic_bands[0], reverse=True),
            "diagnostic_bands_variant_only": sorted(self.diagnostic_bands[1], reverse=True),
            "discriminating": self.discriminating,
            "smallest_diagnostic_band": self.smallest_diagnostic_band,
            "penalty": round(self.penalty, 3),
            "notes": list(self.notes),
            "dcaps_primer": self.dcaps_primer.to_dict(),
            "partner_primer": self.partner.to_dict(),
        }


def find_natural_caps_enzymes(
    template: str,
    variant_position: int,
    variant_base: str,
    *,
    enzymes: dict[str, Enzyme] | None = None,
    cut_allele: CutAllele | Literal["either"] = "either",
) -> list[tuple[Enzyme, int, CutAllele]]:
    """Find restriction enzymes that naturally discriminate the variant with 0 mismatches.

    Returns ``(enzyme, site_start_0based, which_allele_cuts)`` tuples.
    """
    enzymes = enzymes or DEFAULT_ENZYMES
    seq = template.upper()
    n = len(seq)
    alt_base = variant_base.upper()
    hits: list[tuple[Enzyme, int, CutAllele]] = []
    seen: set[tuple[str, int, str]] = set()

    for enzyme in enzymes.values():
        k = enzyme.length
        site = enzyme.site
        for w in range(max(0, variant_position - k + 1), variant_position + 1):
            if w + k > n:
                continue
            ref_win = seq[w : w + k]
            vi = variant_position - w
            var_win = ref_win[:vi] + alt_base + ref_win[vi + 1 :]
            ref_cuts = site_matches(site, ref_win)
            var_cuts = site_matches(site, var_win)
            if ref_cuts == var_cuts:
                continue
            allele: CutAllele = "variant" if var_cuts else "reference"
            if cut_allele != "either" and allele != cut_allele:
                continue
            key = (enzyme.name, w, allele)
            if key not in seen:
                seen.add(key)
                hits.append((enzyme, w, allele))
    hits.sort(key=lambda h: (0 if h[2] == "variant" else 1, -h[0].length, h[0].name))
    return hits


def design_caps(
    template: SeqRecord,
    variant_position: int,
    variant_base: str,
    params: DesignParams,
    *,
    enzymes: dict[str, Enzyme] | None = None,
    cut_allele: CutAllele | Literal["either"] = "either",
    panel: ParalogPanel | None = None,
    variants: IntervalSet | None = None,
    softmask: IntervalSet | None = None,
    bystander_positions: Iterable[int] = (),
    max_assays: int = 5,
    min_band_separation: int = 40,
    name: str | None = None,
) -> list[CapsAssay]:
    """Design natural 0-mismatch CAPS (RFLP) assays when a restriction site already exists.

    Because neither primer has to sit adjacent to the variant, CAPS amplicons can
    place the restriction cut near the middle of the product, producing two large
    gel-friendly bands without introducing any primer mismatches.
    """
    seq = template.seq
    n = len(seq)
    if not 0 <= variant_position < n:
        raise DesignError(f"variant position {variant_position + 1} outside template (1-{n})")
    variant_base = variant_base.upper()
    if variant_base not in "ACGT":
        raise DesignError(f"variant base must be A/C/G/T, got {variant_base!r}")
    if variant_base == seq[variant_position]:
        raise DesignError(
            f"variant base {variant_base} equals the template base at "
            f"{variant_position + 1}; nothing to discriminate"
        )

    hits = find_natural_caps_enzymes(
        seq, variant_position, variant_base, enzymes=enzymes, cut_allele=cut_allele
    )
    if not hits:
        return []

    if softmask is None and template.softmask:
        softmask = IntervalSet(Interval(a, b) for a, b in template.softmask)

    # Keep primers at least 40 nt away from the variant when possible so the cut
    # lands well inside the amplicon and produces two large agarose bands.
    margin = min(50, max(20, params.min_product_size // 4))
    excl_lo = max(0, variant_position - margin)
    excl_hi = min(n, variant_position + margin + 1)
    result = run_design(
        DesignRequest(
            template=template,
            params=params.replace(max_pairs=max(params.max_pairs, 10)),
            targets=IntervalSet([Interval(variant_position, variant_position + 1)]),
            excluded=IntervalSet([Interval(excl_lo, excl_hi)]),
            variants=variants or IntervalSet(),
            softmask=softmask or IntervalSet(),
            panel=panel,
            name=name or f"{template.name}_caps",
            context={"assay": "caps"},
        )
    )
    if not result.pairs:
        return []

    bystanders = set(bystander_positions)
    assays: list[CapsAssay] = []
    used_enzymes: set[str] = set()
    for enzyme, site_start, allele in hits:
        if enzyme.name in used_enzymes:
            continue
        best_choice: tuple[tuple[int, int, float], CapsAssay] | None = None
        for pair in result.pairs:
            p_start, p_end = pair.forward.start, pair.reverse.end
            amp_ref = seq[p_start:p_end]
            vi = variant_position - p_start
            amp_var = amp_ref[:vi] + variant_base + amp_ref[vi + 1 :]
            ref_frags = digest_fragments(enzyme, amp_ref)
            var_frags = digest_fragments(enzyme, amp_var)
            assay = CapsAssay(
                enzyme=enzyme,
                cut_allele=allele,
                site_start=site_start,
                variant_position=variant_position,
                pair=pair,
                reference_fragments=ref_frags,
                variant_fragments=var_frags,
            )
            if not assay.discriminating:
                continue
            cut_frags = var_frags if allele == "variant" else ref_frags
            if len(cut_frags) < 2:
                continue
            site_bystanders = [
                bp for bp in bystanders if site_start <= bp < site_start + enzyme.length and bp != variant_position
            ]
            if site_bystanders:
                assay.notes.append(
                    "bystander edit risk: position(s) "
                    + ", ".join(str(p + 1) for p in sorted(site_bystanders))
                    + f" fall inside the {enzyme.name} recognition site"
                )
            if assay.smallest_diagnostic_band < min_band_separation:
                assay.notes.append(
                    f"smallest diagnostic band is {assay.smallest_diagnostic_band} bp; "
                    "use a 2.5% agarose gel"
                )
            shared_sites = len(ref_frags) - 1 if allele == "variant" else len(var_frags) - 1
            if shared_sites > 0:
                assay.notes.append(
                    f"{enzyme.name} also cuts {shared_sites} constant site(s) as an internal digest control"
                )
            assay.notes.append("natural RFLP / CAPS site (0 primer mismatches needed)")
            key = (
                1 if site_bystanders else 0,
                -min(assay.smallest_diagnostic_band, 120),
                pair.penalty,
            )
            if best_choice is None or key < best_choice[0]:
                best_choice = (key, assay)
        if best_choice is not None:
            used_enzymes.add(enzyme.name)
            assays.append(best_choice[1])
            if len(assays) >= max_assays:
                break

    assays.sort(
        key=lambda a: (
            0 if a.cut_allele == "variant" else 1,
            -min(a.smallest_diagnostic_band, 120),
            a.pair.penalty,
        )
    )
    for i, assay in enumerate(assays, 1):
        assay.name = f"{name or template.name}_caps{i}"
    return assays


def _candidate_dcaps_primers(
    template: str,
    variant_pos: int,
    variant_base: str,
    enzymes: dict[str, Enzyme],
    *,
    orientation: Literal["F", "R"],
    min_length: int,
    max_length: int,
    max_mismatches: int,
    min_mismatch_offset: int,
    cut_allele: CutAllele,
    allow_zero_mismatch: bool = False,
) -> list[DcapsPrimer]:
    """Enumerate dCAPS primers for one orientation.

    Reverse-orientation design is handled by reverse-complementing the template
    and recursing, so the geometry only has to be written once.
    """
    if orientation == "R":
        n = len(template)
        flipped = revcomp(template)
        flipped_pos = n - 1 - variant_pos
        flipped_base = revcomp(variant_base)
        out: list[DcapsPrimer] = []
        for cand in _candidate_dcaps_primers(
            flipped,
            flipped_pos,
            flipped_base,
            enzymes,
            orientation="F",
            min_length=min_length,
            max_length=max_length,
            max_mismatches=max_mismatches,
            min_mismatch_offset=min_mismatch_offset,
            cut_allele=cut_allele,
            allow_zero_mismatch=allow_zero_mismatch,
        ):
            out.append(
                DcapsPrimer(
                    seq=cand.seq,
                    start=n - cand.end,
                    end=n - cand.start,
                    orientation="R",
                    enzyme=cand.enzyme,
                    site_start=n - (cand.site_start + cand.enzyme.length),
                    mismatch_offsets_from_3p=cand.mismatch_offsets_from_3p,
                    cut_allele=cand.cut_allele,
                    variant_position=variant_pos,
                    template_seq=cand.template_seq,
                )
            )
        return out

    results: list[DcapsPrimer] = []
    ref_base = template[variant_pos]
    target_base = variant_base if cut_allele == "variant" else ref_base

    for enzyme in enzymes.values():
        k = enzyme.length
        site = enzyme.site
        # The site must cover the variant and straddle the primer's 3' end.
        for w in range(max(0, variant_pos - k + 1), variant_pos + 1):
            if w + k > len(template):
                continue
            v_in_site = variant_pos - w
            # The variant base must be the one the site demands for the cut
            # allele, and must differ for the other allele.
            allowed = site_matches(site[v_in_site], target_base)
            other_base = ref_base if cut_allele == "variant" else variant_base
            if not allowed or site_matches(site[v_in_site], other_base):
                continue
            # Primer 3' end must fall strictly inside the site and strictly
            # before the variant, so the variant comes from the template.
            for e in range(w + 1, variant_pos + 1):
                # Positions [e, w+k) are template-derived: they must already
                # match the site, except at the variant itself.
                ok = True
                for i in range(e, w + k):
                    if i == variant_pos:
                        continue
                    if not site_matches(site[i - w], template[i]):
                        ok = False
                        break
                if not ok:
                    continue
                # Positions [w, e) come from the primer; write the site there.
                offsets: list[int] = []
                for i in range(w, e):
                    want = site[i - w]
                    if not site_matches(want, template[i]):
                        offsets.append(e - 1 - i)
                if len(offsets) > max_mismatches:
                    continue
                if not offsets and not allow_zero_mismatch:
                    continue
                if offsets and min(offsets) < min_mismatch_offset:
                    continue
                for length in range(min_length, max_length + 1):
                    s = e - length
                    if s < 0:
                        continue
                    bases = list(template[s:e])
                    for i in range(w, e):
                        want = site[i - w]
                        bases[i - s] = want if want in "ACGT" else template[i]
                    # Re-check: a degenerate site position we could not write
                    # must still match.
                    built = "".join(bases)
                    window = built[w - s : e - s] + template[e : w + k]
                    if cut_allele == "variant":
                        window = window[:v_in_site] + variant_base + window[v_in_site + 1 :]
                    if not site_matches(site, window):
                        continue
                    results.append(
                        DcapsPrimer(
                            seq=built,
                            start=s,
                            end=e,
                            orientation="F",
                            enzyme=enzyme,
                            site_start=w,
                            mismatch_offsets_from_3p=tuple(sorted(offsets)),
                            cut_allele=cut_allele,
                            variant_position=variant_pos,
                            template_seq=template[s:e],
                        )
                    )
    return results


def design_dcaps(
    template: SeqRecord,
    variant_position: int,
    variant_base: str,
    params: DesignParams,
    *,
    enzymes: dict[str, Enzyme] | None = None,
    cut_allele: CutAllele = "variant",
    max_introduced_mismatches: int = 2,
    min_mismatch_offset: int = 1,
    max_assays: int = 10,
    min_band_separation: int = 25,
    panel: ParalogPanel | None = None,
    variants: IntervalSet | None = None,
    softmask: IntervalSet | None = None,
    bystander_positions: Iterable[int] = (),
    allow_zero_mismatch: bool = False,
    name: str | None = None,
) -> list[DcapsAssay]:
    """Design dCAPS assays for a single-base difference.

    Parameters
    ----------
    variant_position:
        Zero-based position of the variant in *template*.
    variant_base:
        The alternate base. The reference base is read from the template.
    cut_allele:
        Whether the restriction site should be created in the ``variant`` or
        the ``reference`` allele. Cutting the variant is usually preferable:
        a mutant-specific band is easier to read than a mutant-specific
        *absence* of one, which is indistinguishable from a failed digest.
    min_mismatch_offset:
        Minimum distance from the primer's 3' end at which an introduced
        mismatch may sit. The default of 1 keeps the 3'-terminal base matched,
        since a terminal mismatch cripples extension.
    min_band_separation:
        Reject assays whose digest products differ by less than this, as they
        will not be callable on a gel.
    panel:
        Optional avoid-panel (e.g. ohnolog) to screen both the engineered dCAPS
        primer and its partner against.
    variants:
        Optional strain-variant mask applied to both the dCAPS primer and its
        partner (a polymorphic SNP under a primer causes allelic dropout).
    softmask:
        Optional repeat soft-mask intervals (defaults to ``template.softmask``).
    bystander_positions:
        Zero-based positions of potential base-editor bystander edits to flag
        when they fall inside the enzyme recognition site.
    """
    enzymes = enzymes or DEFAULT_ENZYMES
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
    bystanders = set(bystander_positions)

    candidates: list[DcapsPrimer] = []
    for orientation in ("F", "R"):
        candidates += _candidate_dcaps_primers(
            seq,
            variant_position,
            variant_base,
            enzymes,
            orientation=orientation,  # type: ignore[arg-type]
            min_length=params.min_length,
            max_length=params.max_length,
            max_mismatches=max_introduced_mismatches,
            min_mismatch_offset=min_mismatch_offset,
            cut_allele=cut_allele,
            allow_zero_mismatch=allow_zero_mismatch,
        )
    if not candidates:
        raise DesignError(
            f"no enzyme in the table can be made allele-specific at position "
            f"{variant_position + 1} ({ref_base}>{variant_base}) with up to "
            f"{max_introduced_mismatches} introduced mismatches. Try "
            f"--max-introduced-mismatches 3, --cut-allele reference, or a larger "
            f"enzyme table via --enzymes."
        )

    backend = get_backend(params.thermo_backend, params.conditions, params.anneal_temp_c)
    ctx = TemplateContext(
        seq=seq,
        params=params,
        backend=backend,
        name=template.name,
        variants=variants,
        softmask=softmask,
    )

    # Rank dCAPS primers using mismatch-adjusted duplex Tm, structure, variant,
    # and repeat-mask checks on the engineered primer itself.
    scored: list[tuple[float, DcapsPrimer, Primer]] = []
    for cand in candidates:
        probe = Primer(
            seq=cand.seq, start=cand.start, end=cand.end, orientation=cand.orientation
        )
        evaluate_primer(probe, ctx)
        if probe.ambiguous and not params.allow_ambiguous:
            continue
        if probe.variants_three_prime:
            continue
        if params.reject_variant_overlap and probe.variants_overlapping:
            continue
        if probe.softmask_fraction > params.max_softmask_fraction:
            continue
        if probe.hairpin_dg < params.max_hairpin_dg - 3.0:
            continue
        if probe.self_dimer_dg < params.max_self_dimer_dg - 3.0:
            continue

        # Compute actual primer-template Tm accounting for the engineered mismatch(es).
        if cand.mismatches > 0 and cand.template_seq:
            try:
                mm_tm = imperfect_duplex_tm(cand.seq, cand.template_seq, params.conditions)
            except Exception:  # noqa: BLE001
                mm_tm = probe.tm
        else:
            mm_tm = probe.tm
        if mm_tm != mm_tm:
            continue
        cand.mismatch_tm = mm_tm
        probe.tm = mm_tm
        if not (params.min_tm - 4.0 <= mm_tm <= params.max_tm + 4.0):
            continue
        score_primer(probe, ctx)

        site_bystanders = [
            bp
            for bp in bystanders
            if cand.site_start <= bp < cand.site_start + cand.enzyme.length and bp != variant_position
        ]
        rank = (
            10.0 * cand.mismatches
            - 0.5 * (cand.nearest_mismatch_to_3p or 0)
            + abs(mm_tm - params.opt_tm)
            + 2.0 * probe.variants_overlapping
            + 2.0 * probe.softmask_fraction
            + (8.0 if site_bystanders else 0.0)
        )
        scored.append((rank, cand, probe))
    if not scored:
        raise DesignError(
            "dCAPS primers exist but none passed Tm, structure, repeat, or variant filters; "
            "widen --min-tm/--max-tm or allow longer primers with --max-length"
        )
    scored.sort(key=lambda row: row[0])

    # Pre-enumerate partner candidates once per orientation across the full
    # reachable flanking window rather than re-running the pipeline for each
    # dCAPS candidate against the unmodified template.
    partner_cache: dict[str, list[Primer]] = {}
    for orient, lo, hi in (
        ("R", variant_position + 1, min(n, variant_position + params.max_product_size)),
        ("F", max(0, variant_position - params.max_product_size), variant_position),
    ):
        if hi - lo >= params.min_length:
            cset = enumerate_candidates(ctx, orient, IntervalSet([Interval(lo, hi)]))  # type: ignore[arg-type]
            pool = list(cset.primers)
            if panel and pool:
                for p in pool[:80]:
                    rep = assess_primer(
                        p.seq, panel, primer_name=f"{orient}@{p.start + 1}", conditions=params.conditions
                    )
                    p.paralog_sites = len(rep.priming_sites)
                    score_primer(p, ctx)
                if params.reject_paralog_priming:
                    pool = [p for p in pool[:80] if not p.paralog_sites]
                pool.sort(key=lambda pr: pr.penalty)
            partner_cache[orient] = pool
        else:
            partner_cache[orient] = []

    assays: list[DcapsAssay] = []
    per_enzyme: dict[str, int] = {}
    max_per_enzyme = 2
    for rank, cand, probe in scored:
        if len(assays) >= max_assays:
            break
        if per_enzyme.get(cand.enzyme.name, 0) >= max_per_enzyme:
            continue

        if panel:
            d_rep = assess_primer(
                cand.seq, panel, primer_name=f"dCAPS_{cand.orientation}", conditions=params.conditions
            )
            probe.paralog_sites = len(d_rep.priming_sites)
            if params.reject_paralog_priming and probe.paralog_sites:
                continue

        partner_orientation = "R" if cand.orientation == "F" else "F"
        pool = partner_cache.get(partner_orientation) or []
        if not pool:
            continue

        best_pair: PrimerPair | None = None
        best_partner: Primer | None = None
        tm_limit = params.max_pair_tm_difference + 2.0
        for partner in pool[:80]:
            if cand.orientation == "F":
                if partner.start < cand.end:
                    continue
                product_start, product_end = cand.start, partner.end
                fwd, rev = probe, partner
            else:
                if cand.start < partner.end:
                    continue
                product_start, product_end = partner.start, cand.end
                fwd, rev = partner, probe
            product_size = product_end - product_start
            if not (params.min_product_size <= product_size <= params.max_product_size):
                continue
            tm_diff = abs(fwd.tm - rev.tm)
            if tm_diff > tm_limit:
                continue
            hd = hetero_dimer(
                fwd.seq, rev.seq, temp_c=params.anneal_temp_c, conditions=params.conditions
            )
            if hd.dg < params.max_hetero_dimer_dg - 4.0:
                continue
            tp = three_prime_dimer_score(fwd.seq, rev.seq)
            pair = PrimerPair(
                forward=fwd,
                reverse=rev,
                product_size=product_size,
                tm_difference=tm_diff,
                hetero_dimer_dg=hd.dg,
                three_prime_dimer_score=tp,
            )
            if panel:
                amps, _ = assess_pair(
                    fwd.seq,
                    rev.seq,
                    panel,
                    min_size=params.min_product_size,
                    max_size=max(params.max_product_size, 3000),
                    conditions=params.conditions,
                )
                pair.paralog_amplicons = summarise_panel_amplicons(amps)
                if pair.paralog_amplicons and params.reject_paralog_amplicon:
                    continue
            score_pair(pair, ctx)
            if best_pair is None or pair.penalty < best_pair.penalty:
                best_pair = pair
                best_partner = partner

        if best_pair is None or best_partner is None:
            continue

        partner = best_partner
        product_start = best_pair.forward.start
        product_end = best_pair.reverse.end
        product_size = best_pair.product_size

        # Build the two allele amplicons as they will actually exist, with the
        # primer's engineered bases in place of the template's.
        amplicon_ref = list(seq[product_start:product_end])
        offset = cand.start - product_start
        engineered = cand.seq if cand.orientation == "F" else revcomp(cand.seq)
        amplicon_ref[offset : offset + len(engineered)] = list(engineered)
        amplicon_ref_s = "".join(amplicon_ref)
        v_idx = variant_position - product_start
        amplicon_var_s = (
            amplicon_ref_s[:v_idx] + variant_base + amplicon_ref_s[v_idx + 1 :]
        )

        ref_frags = digest_fragments(cand.enzyme, amplicon_ref_s)
        var_frags = digest_fragments(cand.enzyme, amplicon_var_s)

        assay = DcapsAssay(
            dcaps_primer=cand,
            partner=partner,
            product_size=product_size,
            reference_fragments=ref_frags,
            variant_fragments=var_frags,
            pair=best_pair,
            penalty=rank + 0.25 * best_pair.penalty,
        )
        if not assay.discriminating:
            continue
        cut_frags = var_frags if cand.cut_allele == "variant" else ref_frags
        if len(cut_frags) < 2:
            continue
        if assay.smallest_diagnostic_band < min_band_separation:
            assay.notes.append(
                f"the smallest genotype-informative band is "
                f"{assay.smallest_diagnostic_band} bp, which may run off a standard "
                "agarose gel; use a 2.5-3% gel or PAGE"
            )
        shared_sites = len(ref_frags) - 1 if cand.cut_allele == "variant" else len(var_frags) - 1
        if shared_sites > 0:
            assay.notes.append(
                f"{cand.enzyme.name} also cuts the amplicon {shared_sites} time(s) "
                "independently of the genotype; those bands appear in both alleles and "
                "serve as a digest control"
            )
        if cand.mismatches == 0:
            assay.notes.append("natural CAPS site (0 introduced mismatches)")
        else:
            assay.notes.append(
                f"{cand.mismatches} mismatch(es) introduced, nearest "
                f"{cand.nearest_mismatch_to_3p} nt from the 3' end "
                f"(mismatch-adjusted duplex Tm {cand.mismatch_tm:.1f}C)"
            )
        site_bystanders = [
            bp
            for bp in bystanders
            if cand.site_start <= bp < cand.site_start + cand.enzyme.length and bp != variant_position
        ]
        if site_bystanders:
            assay.notes.append(
                "bystander edit risk: position(s) "
                + ", ".join(str(p + 1) for p in sorted(site_bystanders))
                + f" fall inside the {cand.enzyme.name} recognition site"
            )
        if panel:
            if best_pair.paralog_amplicons:
                names = sorted({a["subject"] for a in best_pair.paralog_amplicons})
                assay.notes.append("predicted to co-amplify " + ", ".join(names))
            else:
                assay.notes.append("no product predicted on the avoid-panel")

        assay.name = f"{name or template.name}_dcaps{len(assays) + 1}"
        per_enzyme[cand.enzyme.name] = per_enzyme.get(cand.enzyme.name, 0) + 1
        assays.append(assay)

    if not assays:
        raise DesignError(
            "dCAPS primers were found but none yielded a discriminating digest within "
            "the product-size window. Widen --min-product-size/--max-product-size."
        )

    assays.sort(
        key=lambda a: (
            a.dcaps_primer.mismatches,
            -min(a.smallest_diagnostic_band, 60),
            a.penalty,
        )
    )
    for i, assay in enumerate(assays, 1):
        assay.name = f"{name or template.name}_dcaps{i}"
    return assays
