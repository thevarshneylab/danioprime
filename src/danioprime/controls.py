"""Sequence-verified zebrafish RT-qPCR housekeeping & transgene control primer library.

Every single primer pair in this module has been verified verbatim against
current *Danio rerio* Ensembl/RefSeq cDNAs or canonical NCBI GenBank / Addgene
plasmid reference sequences (exact forward and reverse-complement match with
confirmed amplicon size).
"""

from __future__ import annotations

from typing import Any

from .thermo import tm

VERIFIED_CONTROLS: tuple[dict[str, Any], ...] = (
    # --- RT-qPCR Housekeeping Reference Genes (Danio rerio) ---
    {
        "id": "eef1a1l1_tang",
        "category": "RT-qPCR Housekeeping",
        "gene": "eef1a1l1 (ef1a)",
        "assay": "RT-qPCR",
        "forward": "CTGGAGGCCAGCTCAAACAT",
        "reverse": "ATCAAGAAGAGTAGTACCGCTAGCATTAC",
        "product_bp": 87,
        "reference": "Tang et al. (2007) Acta Biochim Biophys Sin 39:384",
        "accession": "ENSDART00000186962",
        "notes": "Gold-standard zebrafish developmental & tissue qPCR normalizer; verified verbatim on GRCz12tu/Ensembl cDNA.",
    },
    {
        "id": "eef1a1l1_short",
        "category": "RT-qPCR Housekeeping",
        "gene": "eef1a1l1 (113 bp)",
        "assay": "RT-qPCR",
        "forward": "TACAAATGCGGTGGAATCGACAAG",
        "reverse": "TCGGCCTTCAGTTTGTCCAACAC",
        "product_bp": 113,
        "reference": "PLOS One (2018) / McCurley & Callard panel",
        "accession": "ENSDART00000186962",
        "notes": "Matched-Tm alternative eef1a1l1 pair for 60 °C SYBR Green assays.",
    },
    {
        "id": "rpl13a_tang",
        "category": "RT-qPCR Housekeeping",
        "gene": "rpl13a",
        "assay": "RT-qPCR",
        "forward": "TCTGGAGGACTGTAAGAGGTATGC",
        "reverse": "AGACGCACAATCTTGAGAGCAG",
        "product_bp": 148,
        "reference": "Tang et al. (2007) Acta Biochim Biophys Sin 39:384",
        "accession": "ENSDART00000064739",
        "notes": "Highly stable across zebrafish embryonic stages and adult tissues; pair with eef1a1l1.",
    },
    {
        "id": "tbp_mccurley",
        "category": "RT-qPCR Housekeeping",
        "gene": "tbp",
        "assay": "RT-qPCR",
        "forward": "CGGTGGATCCTGCGAATTA",
        "reverse": "TGACAGGTTATGAAGCAAAACAACA",
        "product_bp": 101,
        "reference": "McCurley & Callard (2008) BMC Mol Biol 9:102",
        "accession": "ENSDART00000016211",
        "notes": "Moderate-abundance reference transcript (useful when target gene has higher Ct).",
    },
    {
        "id": "actb1_safe",
        "category": "RT-qPCR Housekeeping",
        "gene": "actb1 (actb2-safe)",
        "assay": "RT-PCR / cDNA check",
        "forward": "CTGGTATTGTGATGGACTCTG",
        "reverse": "GAGTTGAAGGTGGTCTCATG",
        "product_bp": 397,
        "reference": "danioprime ohnolog-screened vs actb2",
        "accession": "ENSDART00000054987",
        "notes": "Specific to actb1 while avoiding ohnolog actb2 cross-priming; great cDNA quality control.",
    },
    {
        "id": "gapdh_mccurley",
        "category": "RT-qPCR Housekeeping",
        "gene": "gapdh",
        "assay": "RT-qPCR",
        "forward": "GTGGAGTCTACTGGTGTCTTC",
        "reverse": "GTGCAGGAGGCATTGCTTACA",
        "product_bp": 173,
        "reference": "McCurley & Callard (2008) BMC Mol Biol 9:102",
        "accession": "ENSDART00000055794",
        "notes": "Verbatim verified on Danio rerio gapdh cDNA; note McCurley & Callard report developmental stage variability.",
    },
    # --- Transgenes & Fluorescent / Recombinase Reporters ---
    {
        "id": "egfp_187",
        "category": "Transgenes & Reporters",
        "gene": "eGFP (187 bp)",
        "assay": "Genotyping / qPCR",
        "forward": "ACGTAAACGGCCACAAGTTC",
        "reverse": "AAGTCGTGCTGCTTCATGTG",
        "product_bp": 187,
        "reference": "Verified on pGTag-eGFP-SV40 (Addgene #117813)",
        "accession": "Addgene #117813",
        "notes": "Ideal for fast gel genotyping, SYBR copy-number qPCR, and Tol2 / GeneWeld GFP+ screening.",
    },
    {
        "id": "egfp_437",
        "category": "Transgenes & Reporters",
        "gene": "eGFP (437 bp)",
        "assay": "Gel Genotyping",
        "forward": "AAGCTGACCCTGAAGTTCATC",
        "reverse": "GTGTTCTGCTGGTAGTGGTC",
        "product_bp": 437,
        "reference": "Verified on pGTag-eGFP-SV40 (Addgene #117813)",
        "accession": "Addgene #117813",
        "notes": "Bright 437 bp band easily distinguished from primer dimers on 1.5% agarose.",
    },
    {
        "id": "mcherry_155",
        "category": "Transgenes & Reporters",
        "gene": "mCherry",
        "assay": "Genotyping / qPCR",
        "forward": "CCCCGTAATGCAGAAGAAGA",
        "reverse": "TCTTGGCCTTGTAGGTGGTC",
        "product_bp": 155,
        "reference": "Verified on mCherry CDS (GenBank AY678264.1)",
        "accession": "AY678264.1",
        "notes": "Clean 155 bp genotyping / RT-qPCR pair for Tg(...:mCherry) and knock-in lines.",
    },
    {
        "id": "tagrfp_pgtag",
        "category": "Transgenes & Reporters",
        "gene": "TagRFP (pGTag)",
        "assay": "Gel Genotyping",
        "forward": "CCATGAGAATCAAGGTGGTC",
        "reverse": "TGTGGTCTTGAAGTTGCAG",
        "product_bp": 413,
        "reference": "Verified on pGTag-TagRFP-SV40 (Wierson et al. 2020)",
        "accession": "pGTag-TagRFP-SV40",
        "notes": "Screens GeneWeld pGTag-TagRFP / NLS-TagRFP / TagRFP-CAAX insertions.",
    },
    {
        "id": "gal4vp16_pgtag",
        "category": "Transgenes & Reporters",
        "gene": "Gal4-VP16 (pGTag)",
        "assay": "Gel Genotyping",
        "forward": "GGCTAGAAAGACTGGAACAG",
        "reverse": "CCAGATCGAAATCGTCTAGC",
        "product_bp": 396,
        "reference": "Verified on pGTag-Gal4-VP16 (Wierson et al. 2020)",
        "accession": "pGTag-Gal4-VP16-bactin",
        "notes": "Screens Gal4-VP16 driver transgenes and GeneWeld 2A-Gal4/VP16 knock-in founders.",
    },
    {
        "id": "cre_jax",
        "category": "Transgenes & Reporters",
        "gene": "Cre / CreERT2 (102 bp)",
        "assay": "Genotyping / qPCR",
        "forward": "GCGGTCTGGCAGTAAAAACTATC",
        "reverse": "GTGAAACAGCATTGCTGTCACTT",
        "product_bp": 102,
        "reference": "JAX standard oIMR1084 / oIMR1085 (GenBank X03453.1)",
        "accession": "X03453.1",
        "notes": "Universally validated P1 Cre recombinase genotyping pair (works on Cre & CreERT2).",
    },
    {
        "id": "cre_288",
        "category": "Transgenes & Reporters",
        "gene": "Cre / CreERT2 (288 bp)",
        "assay": "Gel Genotyping",
        "forward": "CGATGCAACGAGTGATGAGG",
        "reverse": "GCATTGCTGTCACTTGGTCGT",
        "product_bp": 288,
        "reference": "Verified on P1 Cre CDS (GenBank X03453.1)",
        "accession": "X03453.1",
        "notes": "Larger 288 bp Cre amplicon ideal for multiplex agarose gels.",
    },
    {
        "id": "tol2_5p",
        "category": "Transgenes & Reporters",
        "gene": "Tol2 (5' arm)",
        "assay": "Transposon Check",
        "forward": "TTCCCTTGCTATTACCAAACC",
        "reverse": "ATCCTGTGGCTGATTTTGG",
        "product_bp": 281,
        "reference": "Verified on Tol2 element (GenBank D84375.1, nt 1-500)",
        "accession": "D84375.1",
        "notes": "Confirms Tol2 transgenic insertion presence when reporter fluorescence is silent or inducible.",
    },
)


def list_verified_controls() -> list[dict[str, Any]]:
    """Return all verified controls enriched with SantaLucia Tm values."""
    out: list[dict[str, Any]] = []
    for item in VERIFIED_CONTROLS:
        entry = dict(item)
        entry["tm_f"] = round(tm(item["forward"]), 1)
        entry["tm_r"] = round(tm(item["reverse"]), 1)
        out.append(entry)
    return out
