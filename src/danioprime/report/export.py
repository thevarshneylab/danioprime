"""GenBank (.gb / SnapGene) and CRISPResso2 batch exporters.

Zero-dependency formatters producing standards-compliant GenBank flatfiles
(compatible with SnapGene, Benchling, ApE, Geneious, and Biopython) and
official ``CRISPRessoBatch --batch_settings`` TSV sheets.
"""

from __future__ import annotations

import csv
import datetime as _dt
import io
import re
from typing import Any


def _clean_locus_name(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", (name or "danioprime_seq").strip())
    return cleaned[:16] or "danioprime_seq"


def _gb_date() -> str:
    return _dt.date.today().strftime("%d-%b-%Y").upper()


def _escape_qual(val: str) -> str:
    return str(val).replace('"', "'").replace("\n", " ").strip()


def _format_feature(
    key: str,
    location: str,
    qualifiers: list[tuple[str, str]],
) -> list[str]:
    lines = [f"     {key:<16}{location}"]
    for qk, qv in qualifiers:
        if qv == "":
            continue
        text = _escape_qual(qv)
        # Wrap long qualifier lines neatly at 79 chars (GenBank standard)
        prefix = f'                     /{qk}="'
        if len(prefix) + len(text) + 1 <= 79:
            lines.append(f'{prefix}{text}"')
        else:
            first_chunk = 79 - len(prefix)
            lines.append(f"{prefix}{text[:first_chunk]}")
            rem = text[first_chunk:]
            while len(rem) > 57:
                lines.append(f"                     {rem[:57]}")
                rem = rem[57:]
            lines.append(f'                     {rem}"')
    return lines


def format_genbank(
    name: str,
    sequence: str,
    *,
    definition: str = "",
    features: list[dict[str, Any]] | None = None,
    organism: str = "Danio rerio",
) -> str:
    """Format an annotated DNA sequence as a standards-compliant GenBank (.gb) file.

    Each entry in ``features`` accepts:
      * ``type`` (e.g. ``primer_bind``, ``misc_feature``, ``variation``, ``repeat_region``)
      * ``start`` (1-based inclusive)
      * ``end`` (1-based inclusive)
      * ``strand`` (``"+"`` or ``"-"``)
      * ``label`` (displayed in SnapGene / Benchling / ApE)
      * ``note`` (optional extra annotation)
      * ``color`` (optional hex color for SnapGene/ApE ``/ApEinfo_fwdcolor``)
    """
    seq = re.sub(r"[^A-Za-z]", "", sequence or "").lower()
    n = len(seq)
    locus = _clean_locus_name(name)
    defn = _escape_qual(definition or f"{locus} annotated by danioprime")

    lines = [
        f"LOCUS       {locus:<16} {n:>11} bp    DNA     linear   VRT {_gb_date()}",
        f"DEFINITION  {defn}.",
        f"ACCESSION   {locus}",
        f"VERSION     {locus}.1",
        "KEYWORDS    danioprime; Danio rerio; CRISPR; primer design.",
        f"SOURCE      {organism} (zebrafish)",
        f"  ORGANISM  {organism}",
        "            Eukaryota; Metazoa; Chordata; Craniata; Vertebrata; Euteleostomi;",
        "            Actinopterygii; Neopterygii; Teleostei; Ostariophysi;",
        "            Cypriniformes; Danionidae; Danio.",
        "FEATURES             Location/Qualifiers",
        *_format_feature(
            "source",
            f"1..{max(1, n)}",
            [("organism", organism), ("mol_type", "genomic DNA")],
        ),
    ]

    for feat in features or []:
        f_type = str(feat.get("type") or "misc_feature")[:15]
        s = max(1, min(n, int(feat.get("start") or 1)))
        e = max(s, min(n, int(feat.get("end") or s)))
        strand = str(feat.get("strand") or "+")
        loc = f"complement({s}..{e})" if strand == "-" else f"{s}..{e}"
        quals: list[tuple[str, str]] = []
        if feat.get("label"):
            quals.append(("label", str(feat["label"])))
        if feat.get("note"):
            quals.append(("note", str(feat["note"])))
        if feat.get("color"):
            quals.append(("ApEinfo_fwdcolor", str(feat["color"])))
            quals.append(("ApEinfo_revcolor", str(feat["color"])))
        lines.extend(_format_feature(f_type, loc, quals))

    lines.append("ORIGIN")
    for idx in range(0, n, 60):
        chunk = seq[idx : idx + 60]
        groups = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{idx + 1:>9} {groups}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def build_features_from_design(
    template_seq: str,
    *,
    pairs: list[dict[str, Any]] | None = None,
    top_n: int = 3,
    targets: list[tuple[int, int]] | None = None,
    sgrna_match: dict[str, Any] | None = None,
    donor: dict[str, Any] | None = None,
    snps: list[dict[str, Any]] | None = None,
    softmask: list[tuple[int, int]] | None = None,
) -> list[dict[str, Any]]:
    """Build GenBank feature annotations from danioprime design results."""
    n = len(template_seq)
    feats: list[dict[str, Any]] = []

    for i, (t0, t1) in enumerate(targets or [], start=1):
        feats.append({
            "type": "misc_feature",
            "start": t0 + 1,
            "end": t1,
            "strand": "+",
            "label": f"Target_{i}",
            "note": "Edited / interrogated target region",
            "color": "#DC2626",
        })

    if sgrna_match and sgrna_match.get("start") and sgrna_match.get("end"):
        feats.append({
            "type": "misc_binding",
            "start": int(sgrna_match["start"]),
            "end": int(sgrna_match["end"]),
            "strand": str(sgrna_match.get("strand") or "+"),
            "label": f"sgRNA ({sgrna_match.get('pam') or 'PAM'})",
            "note": f"Predicted cut @ {sgrna_match.get('cut', '')} bp",
            "color": "#F59E0B",
        })

    if donor and donor.get("cut_pos_1based") and donor.get("arm_length"):
        cut = int(donor["cut_pos_1based"])
        arm = int(donor["arm_length"])
        feats.append({
            "type": "misc_feature",
            "start": max(1, cut - arm + 1),
            "end": min(n, cut),
            "strand": "+",
            "label": f"5'_Homology_Arm ({arm} bp)",
            "note": f"GeneWeld 5' HA (pad={donor.get('padding_bases') or 'none'})",
            "color": "#2563EB",
        })
        feats.append({
            "type": "misc_feature",
            "start": max(1, cut + 1),
            "end": min(n, cut + arm),
            "strand": "+",
            "label": f"3'_Homology_Arm ({arm} bp)",
            "note": "GeneWeld 3' HA",
            "color": "#0EA5E9",
        })

    for idx, p in enumerate((pairs or [])[:top_n], start=1):
        pname = str(p.get("name") or f"pair_{idx}")
        raw_fs = p.get("forward_start")
        raw_fe = p.get("forward_end")
        raw_rs = p.get("reverse_start")
        raw_re = p.get("reverse_end")
        f_start = int(raw_fs) + 1 if raw_fs is not None else 0
        f_end = int(raw_fe) if raw_fe is not None else 0
        r_start = int(raw_rs) + 1 if raw_rs is not None else 0
        r_end = int(raw_re) if raw_re is not None else 0
        if 1 <= f_start <= f_end <= n:
            feats.append({
                "type": "primer_bind",
                "start": f_start,
                "end": f_end,
                "strand": "+",
                "label": f"{pname}_F",
                "note": f"5'->3': {p.get('forward', '')}; Tm={p.get('forward_tm', '')}C",
                "color": "#1D4ED8",
            })
        if 1 <= r_start <= r_end <= n:
            feats.append({
                "type": "primer_bind",
                "start": r_start,
                "end": r_end,
                "strand": "-",
                "label": f"{pname}_R",
                "note": f"5'->3': {p.get('reverse', '')}; Tm={p.get('reverse_tm', '')}C",
                "color": "#B91C1C",
            })
        if idx == 1 and 1 <= f_start < r_end <= n:
            feats.append({
                "type": "misc_feature",
                "start": f_start,
                "end": r_end,
                "strand": "+",
                "label": f"Amplicon_{pname} ({r_end - f_start + 1} bp)",
                "note": "Top-ranked PCR amplicon",
                "color": "#DBEAFE",
            })

    for snp in (snps or [])[:100]:
        pos1 = int(snp.get("pos") or snp.get("position") or 0)
        if 1 <= pos1 <= n:
            feats.append({
                "type": "variation",
                "start": pos1,
                "end": pos1,
                "strand": "+",
                "label": f"Strain_SNP_{pos1}",
                "note": f"{snp.get('ref', '')}>{snp.get('alt', '')}",
                "color": "#EF4444",
            })

    for j, (s0, s1) in enumerate((softmask or [])[:60], start=1):
        if 0 <= s0 < s1 <= n:
            feats.append({
                "type": "repeat_region",
                "start": s0 + 1,
                "end": s1,
                "strand": "+",
                "label": f"Repeat_{j}",
                "note": "UCSC GenArk soft-masked repeat",
                "color": "#CBD5E1",
            })

    return feats


def format_crispresso2_batch(rows: list[dict[str, Any]]) -> str:
    """Format official ``CRISPRessoBatch --batch_settings`` TSV rows.

    Columns strictly match CRISPResso2's documented batch settings schema:
    ``name``, ``fastq_r1``, ``fastq_r2``, ``amplicon_seq``, ``guide_seq``,
    ``expected_hdr_amplicon_seq``.
    """
    buf = io.StringIO()
    cols = [
        "name",
        "fastq_r1",
        "fastq_r2",
        "amplicon_seq",
        "guide_seq",
        "expected_hdr_amplicon_seq",
    ]
    writer = csv.DictWriter(buf, fieldnames=cols, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for r in rows:
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(r.get("name") or "sample"))
        writer.writerow({
            "name": name,
            "fastq_r1": str(r.get("fastq_r1") or f"{name}_R1.fastq.gz"),
            "fastq_r2": str(r.get("fastq_r2") or f"{name}_R2.fastq.gz"),
            "amplicon_seq": re.sub(r"[^ACGTacgt]", "", str(r.get("amplicon_seq") or "")).upper(),
            "guide_seq": re.sub(r"[^ACGTacgt]", "", str(r.get("guide_seq") or "")).upper(),
            "expected_hdr_amplicon_seq": re.sub(
                r"[^ACGTacgt]", "", str(r.get("expected_hdr_amplicon_seq") or "")
            ).upper(),
        })
    return buf.getvalue()
