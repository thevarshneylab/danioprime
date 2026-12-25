"""GeneWeld (pGTag MMEJ) and ssODN HDR donor & homology-arm designer.

Implements the verified Wierson et al. (2020, *eLife* 9:e53968) / GTagHD
``pGTag`` BfuAI / BspQI homology-arm oligo duplex specification:

* **5' Homology Arm (BfuAI cloning site):**
  ``5'-gcgg + nh_spacer(3 nt) + 5'_HA(24/48 bp) + frame_padding(0-2 nt)``
  and bottom strand ``5'-atcc + revcomp(nh_spacer + 5'_HA + frame_padding)``
* **3' Homology Arm (BspQI cloning site, GTagHD July 2021 orientation fix):**
  ``5'-aag + 3'_HA(24/48 bp) + nh_spacer(3 nt)``
  and bottom strand ``5'-cgg + revcomp(3'_HA + nh_spacer)``

Also supports:
* Reading-frame preservation (0, 1, or 2 downstream padding bases) with
  junction translation preview across ``Endogenous Exon -> [pad] -> GSG-P2A``
  and premature stop-codon detection.
* Internal ``BfuAI`` (``ACCTGC``) / ``BspQI`` (``GCTCTTC``) restriction-site
  screening on both homology-arm duplexes.
* Linear dsDNA PCR-tagging homology-arm primer tails (no vector overhangs) and
  ssODN HDR Ultramer design with automatic SpCas9 PAM-blocking checks.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from ..errors import DesignError
from ..sequence import SeqRecord, gc_percent, revcomp

#: Standard genetic code for reading-frame & premature stop-codon checks.
_CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

#: Standard pGTag 5' cassette junction prefix (BamHI GS + G + P2A start).
#: In pGTag vectors (Addgene #117813), BfuAI 5' HA cloning joins directly to
#: ``GGATCC`` (BamHI, encoding Gly-Ser) followed by ``GGA`` (Gly) + P2A.
PGTAG_JUNCTION_PREFIX = "GGATCCGGAGCCACGAACTTCTCTCTGTTAAAGCAAGCAGGAGACGTGGAAGAAAACCCCGGTCCT"

#: Universal gRNA (UgRNA) sequence embedded in pGTag vectors (Wierson et al. 2020).
PGTAG_UGRNA = "GGGAGGCGTTCGGGCCACAGCGG"

_BFUAI_SITES = ("ACCTGC", "GCAGGT")
_BSPQI_SITES = ("GCTCTTC", "GAAGAGC")


def _translate(dna: str) -> str:
    seq = dna.upper()
    out: list[str] = []
    for i in range(0, len(seq) - 2, 3):
        out.append(_CODON_TABLE.get(seq[i : i + 3], "X"))
    return "".join(out)


def _non_homologous_spacer(flank_3bp: str) -> str:
    """Choose a 3-bp non-homologous trinucleotide avoiding bases in ``flank_3bp``.

    Follows the GeneWeld / GTagHD ``addNonHBP`` rule: select a nucleotide absent
    from the 3 genomic bases immediately outside the homology arm and repeat it
    3 times so MMEJ resection cannot extend unintended homology.
    """
    present = set(flank_3bp.upper())
    # Deterministic priority preferring balanced C/G/A/T avoiding homopolymers when possible
    for base in ("C", "G", "A", "T"):
        if base not in present:
            return base * 3
    # Every base present (impossible for a 3-mer, but safe fallback): pick base != flank_3bp[0]
    first = flank_3bp[0].upper() if flank_3bp else "A"
    alt = "C" if first != "C" else "G"
    return alt * 3


def _scan_cloning_sites(seq: str) -> list[str]:
    """Flag internal BfuAI or BspQI recognition sites inside an oligo duplex."""
    upper = seq.upper()
    hits: list[str] = []
    if any(site in upper for site in _BFUAI_SITES):
        hits.append("BfuAI (ACCTGC)")
    if any(site in upper for site in _BSPQI_SITES):
        hits.append("BspQI (GCTCTTC)")
    return hits


@dataclass(frozen=True)
class HomologyOligo:
    """One ready-to-order homology-arm oligonucleotide."""

    name: str
    role: str
    overhang: str
    spacer: str
    arm: str
    padding: str
    sequence: str
    gc_pct: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "role": self.role,
            "overhang": self.overhang,
            "spacer": self.spacer,
            "arm": self.arm,
            "padding": self.padding,
            "sequence": self.sequence,
            "length": len(self.sequence),
            "gc_pct": round(self.gc_pct, 1),
        }


@dataclass(frozen=True)
class GeneWeldDonorDesign:
    """Complete GeneWeld pGTag or ssODN HDR donor specification."""

    vector_series: str
    gene_strand: str
    cut_pos_1based: int
    arm_length: int
    frame_padding: int
    five_prime_arm: str
    three_prime_arm: str
    padding_bases: str
    nh_spacer_5p: str
    nh_spacer_3p: str
    oligos: tuple[HomologyOligo, ...]
    junction_dna: str
    junction_protein: str
    has_premature_stop: bool
    site_conflicts_5p: tuple[str, ...] = ()
    site_conflicts_3p: tuple[str, ...] = ()
    ssodn_sequence: str = ""
    ssodn_pam_status: str = ""
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "vector_series": self.vector_series,
            "gene_strand": self.gene_strand,
            "cut_pos_1based": self.cut_pos_1based,
            "arm_length": self.arm_length,
            "frame_padding": self.frame_padding,
            "five_prime_arm": self.five_prime_arm,
            "three_prime_arm": self.three_prime_arm,
            "padding_bases": self.padding_bases,
            "nh_spacer_5p": self.nh_spacer_5p,
            "nh_spacer_3p": self.nh_spacer_3p,
            "oligos": [o.to_dict() for o in self.oligos],
            "junction_dna": self.junction_dna,
            "junction_protein": self.junction_protein,
            "has_premature_stop": self.has_premature_stop,
            "site_conflicts_5p": list(self.site_conflicts_5p),
            "site_conflicts_3p": list(self.site_conflicts_3p),
            "ssodn_sequence": self.ssodn_sequence,
            "ssodn_pam_status": self.ssodn_pam_status,
            "warnings": list(self.warnings),
        }


def _build_ssodn_with_pam_check(
    five_arm: str,
    three_arm: str,
    insert_seq: str,
    sgrna: str | None,
    *,
    block_pam: bool = True,
) -> tuple[str, str]:
    """Assemble an ssODN HDR template and optionally mutate an intact SpCas9 PAM."""
    raw = five_arm + insert_seq + three_arm
    if not sgrna or len(sgrna.strip()) < 15:
        status = (
            f"Assembled {len(raw)} nt ssODN ({len(five_arm)} bp 5' HA + "
            f"{len(insert_seq)} bp insert + {len(three_arm)} bp 3' HA)."
        )
        return raw, status

    guide = sgrna.strip().upper().replace("U", "T")
    rc_guide = revcomp(guide)
    status = "Guide site disrupted by insertion (no intact SpCas9 PAM+protospacer on donor)."

    # Check if full guide + NGG PAM remains intact on either strand of the donor
    for strand, motif in (("+", guide), ("-", rc_guide)):
        idx = raw.find(motif)
        if idx < 0:
            continue
        if strand == "+":
            pam_start = idx + len(motif)
            pam = raw[pam_start : pam_start + 3]
            if len(pam) == 3 and pam[1:] == "GG":
                if block_pam:
                    # Disrupt the distal G -> A (or C) to prevent Cas9 re-cleavage
                    mut_pam = pam[:2] + "A"
                    mutated = raw[:pam_start] + mut_pam + raw[pam_start + 3 :]
                    status = (
                        f"Intact (+) SpCas9 PAM {pam} at ssODN nt {pam_start + 1} "
                        f"mutated to {mut_pam} to block Cas9 re-cutting (verify synonymy if exonic)."
                    )
                    return mutated, status
                status = (
                    f"Warning: intact (+) SpCas9 PAM {pam} at ssODN nt {pam_start + 1} "
                    f"may allow Cas9 re-cutting after HDR."
                )
        else:
            pam_start = idx - 3
            if pam_start >= 0:
                pam = raw[pam_start : pam_start + 3]
                if len(pam) == 3 and pam[:2] == "CC":
                    if block_pam:
                        mut_pam = "T" + pam[1:]
                        mutated = raw[:pam_start] + mut_pam + raw[pam_start + 3 :]
                        status = (
                            f"Intact (-) SpCas9 PAM {revcomp(pam)} at ssODN nt {pam_start + 1} "
                            f"mutated to {revcomp(mut_pam)} to block Cas9 re-cutting (verify synonymy if exonic)."
                        )
                        return mutated, status
                    status = (
                        f"Warning: intact (-) SpCas9 PAM {revcomp(pam)} at ssODN nt {pam_start + 1} "
                        f"may allow Cas9 re-cutting after HDR."
                    )
    return raw, status


def design_geneweld_donor(
    genomic: SeqRecord,
    cut_pos_1based: int,
    *,
    arm_length: int = 48,
    frame_padding: int = 0,
    gene_strand: str = "+",
    vector_series: str = "pgtag",
    cassette: SeqRecord | None = None,
    sgrna: str | None = None,
    block_pam: bool = True,
    name: str | None = None,
) -> GeneWeldDonorDesign:
    """Design GeneWeld ``pGTag`` BfuAI/BspQI homology-arm oligos or an ssODN donor.

    Parameters
    ----------
    genomic:
        Genomic locus sequence around the CRISPR DSB.
    cut_pos_1based:
        1-based genomic coordinate of the last nucleotide upstream of the blunt
        Cas9 double-strand break (e.g., ``1100`` splits ``seq[:1100]`` and
        ``seq[1100:]``).
    arm_length:
        Length of each homology arm (typically ``24`` or ``48`` bp for GeneWeld
        MMEJ, or ``36``-``60`` bp for ssODN HDR).
    frame_padding:
        Number of downstream nucleotides (``0``, ``1``, or ``2``) appended to
        the 3' end of the 5' homology arm so the endogenous exon remains in
        reading frame with ``GSG-P2A`` (``GGATCC...``).
    gene_strand:
        Transcription strand of the target gene relative to the input genomic
        sequence: ``"+"`` (sense) or ``"-"`` (antisense; arms are oriented in
        gene transcription order).
    vector_series:
        ``"pgtag"`` (BfuAI ``gcgg``/``atcc`` + BspQI ``aag``/``cgg`` overhangs,
        Wierson et al. 2020), ``"pcr-dsdna"`` (cloning-free 5'-AmC6 PCR tagging
        primers with homology-arm tails), or ``"ssodn"`` (single-stranded HDR
        Ultramer).
    cassette:
        Optional donor cassette record (used for junction translation preview,
        PCR-tagging priming tails, or short ssODN inserts <= 120 bp).
    sgrna:
        Optional 20-nt sgRNA sequence (used to check & block intact SpCas9 PAM
        in ``ssodn`` mode).
    """
    seq_plus = genomic.seq.upper()
    n = len(seq_plus)
    if arm_length < 12 or arm_length > 120:
        raise DesignError("homology arm length for donor design must be between 12 and 120 bp")
    if frame_padding not in (0, 1, 2):
        raise DesignError("frame_padding must be 0, 1, or 2 nucleotides")
    strand = "-" if str(gene_strand).strip().startswith("-") else "+"
    series = (vector_series or "pgtag").strip().lower()
    if series not in {"pgtag", "pcr-dsdna", "ssodn"}:
        raise DesignError(f"unsupported donor vector_series {vector_series!r}")

    if strand == "+":
        work_seq = seq_plus
        cut = int(cut_pos_1based)
    else:
        work_seq = revcomp(seq_plus)
        cut = n - int(cut_pos_1based)

    if cut < arm_length + 3 or cut + arm_length + 3 > n:
        raise DesignError(
            f"cut site {cut_pos_1based} is too close to the sequence ends for "
            f"{arm_length} bp homology arms (need at least {arm_length + 3} bp flanking each side)"
        )

    five_arm = work_seq[cut - arm_length : cut]
    three_arm = work_seq[cut : cut + arm_length]
    flank_5p = work_seq[cut - arm_length - 3 : cut - arm_length]
    flank_3p = work_seq[cut + arm_length : cut + arm_length + 3]

    nh5 = _non_homologous_spacer(flank_5p)
    nh3 = _non_homologous_spacer(flank_3p)
    pad = work_seq[cut : cut + frame_padding] if frame_padding else ""

    locus_label = name or genomic.name or "locus"
    warnings: list[str] = []

    five_core = nh5 + five_arm + pad
    three_core = three_arm + nh3

    # Check BfuAI / BspQI conflicts on the duplex sequences
    conflicts_5p = tuple(_scan_cloning_sites(five_core))
    conflicts_3p = tuple(_scan_cloning_sites(three_core))
    if series == "pgtag":
        if conflicts_5p:
            warnings.append(
                f"5' homology arm contains internal {', '.join(conflicts_5p)} site(s) — "
                f"do not re-digest after annealing, or adjust arm length/cut site."
            )
        if conflicts_3p:
            warnings.append(
                f"3' homology arm contains internal {', '.join(conflicts_3p)} site(s) — "
                f"do not re-digest after annealing, or adjust arm length/cut site."
            )

    # Junction reading-frame & premature stop-codon preview:
    # Take the last complete triplets of (five_arm + pad) joined to cassette 5' (or pGTag GSG-P2A)
    upstream_frame_len = ((len(five_arm) + len(pad)) // 3) * 3
    upstream_in_frame = (five_arm + pad)[-upstream_frame_len:]
    cass_prefix = (
        cassette.seq.upper()[:36]
        if cassette is not None and len(cassette.seq) >= 18
        else PGTAG_JUNCTION_PREFIX[:36]
    )
    # Trim cass_prefix to multiple of 3 for clean translation
    cass_prefix = cass_prefix[: (len(cass_prefix) // 3) * 3]
    junction_dna = f"{upstream_in_frame[-18:]} | {cass_prefix[:24]}"
    up_aa = _translate(upstream_in_frame[-18:])
    cass_aa = _translate(cass_prefix[:24])
    junction_protein = f"{up_aa} | {cass_aa}"
    has_stop = "*" in up_aa or "*" in cass_aa
    if has_stop:
        warnings.append(
            f"Reading-frame preview ({junction_protein}) contains an in-frame stop codon (*) "
            f"— check gene strand ({strand}) and frame padding ({frame_padding} nt)."
        )

    oligos: list[HomologyOligo] = []
    ssodn_seq = ""
    ssodn_status = ""

    if series == "pgtag":
        # Verified Wierson et al. (2020) / GTagHD pGTag overhangs:
        # 5' HA (BfuAI): Top = gcgg + five_core, Bottom = atcc + revcomp(five_core)
        # 3' HA (BspQI): Top = aag + three_core, Bottom = cgg + revcomp(three_core)
        f5_seq = "gcgg" + five_core
        r5_seq = "atcc" + revcomp(five_core)
        f3_seq = "aag" + three_core
        r3_seq = "cgg" + revcomp(three_core)
        oligos = [
            HomologyOligo(
                name=f"{locus_label}_5pHA_Top_BfuAI",
                role="5' HA Top (BfuAI)",
                overhang="gcgg",
                spacer=nh5,
                arm=five_arm,
                padding=pad,
                sequence=f5_seq,
                gc_pct=gc_percent(f5_seq),
            ),
            HomologyOligo(
                name=f"{locus_label}_5pHA_Bot_BfuAI",
                role="5' HA Bottom (BfuAI)",
                overhang="atcc",
                spacer=revcomp(nh5),
                arm=revcomp(five_arm),
                padding=revcomp(pad),
                sequence=r5_seq,
                gc_pct=gc_percent(r5_seq),
            ),
            HomologyOligo(
                name=f"{locus_label}_3pHA_Top_BspQI",
                role="3' HA Top (BspQI)",
                overhang="aag",
                spacer=nh3,
                arm=three_arm,
                padding="",
                sequence=f3_seq,
                gc_pct=gc_percent(f3_seq),
            ),
            HomologyOligo(
                name=f"{locus_label}_3pHA_Bot_BspQI",
                role="3' HA Bottom (BspQI)",
                overhang="cgg",
                spacer=revcomp(nh3),
                arm=revcomp(three_arm),
                padding="",
                sequence=r3_seq,
                gc_pct=gc_percent(r3_seq),
            ),
        ]
    elif series == "pcr-dsdna":
        # Cloning-free PCR-tagging linear dsDNA donor (5'-AmC6 modified primers)
        cass_f_bind = (
            cassette.seq.upper()[:20]
            if cassette is not None and len(cassette.seq) >= 20
            else PGTAG_JUNCTION_PREFIX[:20]
        )
        cass_r_bind = (
            revcomp(cassette.seq.upper()[-20:])
            if cassette is not None and len(cassette.seq) >= 20
            else "CTTCCTTGCTAGACAACGCC"
        )
        pcr_f = five_arm + pad + cass_f_bind.lower()
        pcr_r = revcomp(three_arm) + cass_r_bind.lower()
        oligos = [
            HomologyOligo(
                name=f"{locus_label}_PCRtag_5pAmC6_F",
                role="5' AmC6 PCR-Tag Forward",
                overhang="/5AmMC6/",
                spacer="",
                arm=five_arm,
                padding=pad,
                sequence=pcr_f,
                gc_pct=gc_percent(pcr_f),
            ),
            HomologyOligo(
                name=f"{locus_label}_PCRtag_5pAmC6_R",
                role="5' AmC6 PCR-Tag Reverse",
                overhang="/5AmMC6/",
                spacer="",
                arm=revcomp(three_arm),
                padding="",
                sequence=pcr_r,
                gc_pct=gc_percent(pcr_r),
            ),
        ]
    else:
        # ssODN HDR Ultramer mode (for short epitope tags / loxP / point edits <= 120 bp)
        short_insert = ""
        if cassette is not None:
            if len(cassette.seq) <= 120:
                short_insert = cassette.seq.upper()
            else:
                warnings.append(
                    f"Donor cassette is {len(cassette.seq):,} bp (> 120 bp), which exceeds "
                    f"single-stranded Ultramer synthesis (~200 nt). Showing arm-only junction "
                    f"ssODN; use pGTag or PCR-dsDNA mode for full fluorescent/Gal4 cassettes."
                )
        ssodn_seq, ssodn_status = _build_ssodn_with_pam_check(
            five_arm, three_arm, short_insert, sgrna, block_pam=block_pam
        )
        if len(ssodn_seq) > 200:
            warnings.append(
                f"ssODN length ({len(ssodn_seq)} nt) exceeds standard 200 nt IDT Ultramer cap."
            )
        oligos = [
            HomologyOligo(
                name=f"{locus_label}_ssODN_HDR_{strand}",
                role=f"ssODN Ultramer ({strand} strand)",
                overhang="",
                spacer="",
                arm=five_arm + short_insert + three_arm,
                padding=pad,
                sequence=ssodn_seq,
                gc_pct=gc_percent(ssodn_seq),
            )
        ]

    return GeneWeldDonorDesign(
        vector_series=series,
        gene_strand=strand,
        cut_pos_1based=int(cut_pos_1based),
        arm_length=arm_length,
        frame_padding=frame_padding,
        five_prime_arm=five_arm,
        three_prime_arm=three_arm,
        padding_bases=pad,
        nh_spacer_5p=nh5,
        nh_spacer_3p=nh3,
        oligos=tuple(oligos),
        junction_dna=junction_dna,
        junction_protein=junction_protein,
        has_premature_stop=has_stop,
        site_conflicts_5p=conflicts_5p,
        site_conflicts_3p=conflicts_3p,
        ssodn_sequence=ssodn_seq,
        ssodn_pam_status=ssodn_status,
        warnings=tuple(warnings),
    )
