"""End-to-end tests for the standalone GRCz12tu/GRCz13ab & next-gen zebrafish upgrades."""

from __future__ import annotations

import json
import threading
import urllib.error
import urllib.request
from pathlib import Path

import pytest

from danioprime.assays.arms import design_arms
from danioprime.assays.dcaps import design_caps, design_dcaps
from danioprime.assays.genotyping import design_genotyping
from danioprime.assays.hcr import HCR_AMPLIFIERS, design_hcr_probes
from danioprime.assays.migrate import audit_primer_pairs, parse_primer_pairs_text
from danioprime.assays.multiplex import MultiplexLocus, design_multiplex
from danioprime.assays.qpcr import design_qpcr
from danioprime.assays.tails import TAILS, pcr_setup_summary, reaction_plan
from danioprime.cli import main as cli_main
from danioprime.config import DesignParams, get_preset
from danioprime.design.candidate import TemplateContext, enumerate_candidates
from danioprime.design.pipeline import DesignRequest, run_design
from danioprime.design.regions import Interval, IntervalSet
from danioprime.genome.remote import (
    FetchPlan,
    UcscApi,
    fetch_locus,
    fetch_transcript,
    resolve_assembly,
)
from danioprime.report.writers import write_crispresso_sheet, write_idt_plate
from danioprime.sequence import (
    IndexedFasta,
    SeqRecord,
    load_sequence,
    read_single_fasta,
    revcomp,
    write_fasta,
)
from danioprime.server import create_server
from danioprime.specificity.paralog import ParalogPanel
from danioprime.specificity.scan import BindingSite
from danioprime.thermo.backend import get_backend
from danioprime.thermo.nn import tm as perfect_tm
from danioprime.variants.dual_strain import compare_strain_loci, proof_pair_against_strain
from danioprime.variants.sources import assembly_warning
from danioprime.variants.vcf import parse_mask_text
from danioprime.webapp import run as webapp_run

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
DOCS = ROOT / "docs"


class _FakeTransport:
    """Minimal Transport implementing .get(url, timeout=...) -> str."""

    def __init__(self, handler):
        self._handler = handler
        self.seen_urls: list[str] = []

    def get(self, url: str, *, timeout: float = 30.0) -> str:
        self.seen_urls.append(url)
        return self._handler(url, timeout)


# --------------------------------------------------------------------------
# 1. Soft-masking round-trip, BED/VCF text parsing, and default-ON behaviour
# --------------------------------------------------------------------------
class TestSoftmaskEndToEnd:
    def test_write_and_indexed_fasta_preserve_softmask(self, tmp_path):
        seq = "ACGTACGTACGTACGTacgtacgtacgtacgtTTGGCCAATTGGCCAA"
        rec = load_sequence(seq)
        assert list(rec.softmask) == [(16, 32)]

        fa = tmp_path / "masked.fa"
        write_fasta([rec], fa, preserve_softmask=True)
        raw = fa.read_text()
        assert "acgtacgtacgtacgt" in raw

        loaded = read_single_fasta(fa)
        assert list(loaded.softmask) == [(16, 32)]

        with IndexedFasta(fa) as idx:
            sub = idx.record(rec.name, 0, len(seq))
            assert sub.seq == seq.upper()
            assert list(sub.softmask) == [(16, 32)]

    def test_in_memory_bed_and_vcf_mask_parsing(self):
        bed = "chr18\t100\t120\tmasked_repeat\nchr18\t200\t205\tsnp\n"
        mask, vlist = parse_mask_text(bed)
        assert vlist == []
        assert mask.total_length == 25

        vcf_text = (EXAMPLES / "strain_variants.vcf").read_text()
        vmask, vlist2 = parse_mask_text(vcf_text, samples=["TU"])
        assert len(vlist2) >= 1
        assert vmask.total_length >= 1

    def test_webapp_softmasks_by_default_and_can_disable(self):
        fa = (EXAMPLES / "myo7aa_locus.fa").read_text()
        r_on = webapp_run({"mode": "design", "template": fa, "targets": "591-767"})
        assert r_on["ok"]
        assert r_on["stats"]["softmask_bases"] > 0

        r_off = webapp_run(
            {"mode": "design", "template": fa, "targets": "591-767", "ignore_softmask": True}
        )
        assert r_off["ok"]
        assert r_off["stats"]["softmask_bases"] == 0

    def test_cli_softmask_default_on_and_ignore_flag(self, tmp_path):
        out_on = tmp_path / "on.json"
        out_off = tmp_path / "off.json"
        rc1 = cli_main(
            [
                "design",
                "--template", str(EXAMPLES / "myo7aa_locus.fa"),
                "--target", "591-767",
                "--json-out", str(out_on),
                "--out", str(tmp_path / "on.txt"),
            ]
        )
        rc2 = cli_main(
            [
                "design",
                "--template", str(EXAMPLES / "myo7aa_locus.fa"),
                "--target", "591-767",
                "--ignore-softmask",
                "--json-out", str(out_off),
                "--out", str(tmp_path / "off.txt"),
            ]
        )
        assert rc1 == 0 and rc2 == 0
        assert json.loads(out_on.read_text())["pairs"]
        assert json.loads(out_off.read_text())["pairs"]


# --------------------------------------------------------------------------
# 2. Natural 0-mismatch CAPS + fixed dCAPS + bystander warnings
# --------------------------------------------------------------------------
class TestCapsAndDcapsFixes:
    def test_natural_caps_finds_zero_mismatch_ecori_site(self):
        locus = read_single_fasta(EXAMPLES / "demogenea_locus.fa")
        seq = list(locus.seq)
        seq[1750:1756] = list("CAATTC")
        s = "".join(seq)
        s = (
            s[:1200]
            + s[1200:1750].replace("GAATTC", "GAATCC")
            + "CAATTC"
            + s[1756:2300].replace("GAATTC", "GAATCC")
            + s[2300:]
        )
        rec = SeqRecord(name="caps_test", seq=s)
        params = get_preset("genotyping-gel").replace(min_product_size=180, max_product_size=450)
        caps = design_caps(rec, 1750, "G", params, cut_allele="either")
        assert caps, "expected a 0-mismatch natural CAPS assay for planted EcoRI site"
        ecori = [c for c in caps if c.enzyme.name == "EcoRI"]
        assert ecori, f"expected EcoRI among {[c.enzyme.name for c in caps]}"
        c = ecori[0]
        assert c.cut_allele == "variant"
        assert len(c.reference_fragments) == 1
        assert len(c.variant_fragments) == 2
        assert sum(c.variant_fragments) == c.product_size

    def test_dcaps_computes_mismatch_tm_and_flags_bystander(self):
        locus = read_single_fasta(EXAMPLES / "demogenea_locus.fa")
        params = get_preset("genotyping-gel").replace(min_product_size=150, max_product_size=450)
        assays = design_dcaps(
            locus,
            1767,
            "C",
            params,
            bystander_positions=(1766, 1768),
            max_assays=4,
        )
        assert assays
        for a in assays:
            ptm = perfect_tm(a.dcaps_primer.seq, params.conditions)
            assert a.dcaps_primer.mismatch_tm < ptm
            assert a.dcaps_primer.mismatches >= 1
            assert any("bystander" in n.lower() for n in a.notes)


# --------------------------------------------------------------------------
# 3. External aligner wiring (blastn / bowtie2) into run_design()
# --------------------------------------------------------------------------
class TestExternalAlignerWiring:
    def test_blastn_offtarget_amplicon_detected_and_self_hit_excluded(self, monkeypatch):
        from danioprime.design import pipeline as pl

        locus = read_single_fasta(EXAMPLES / "myo7aa_locus.fa")
        params = get_preset("genotyping-gel").replace(
            min_product_size=180, max_product_size=360, reject_paralog_amplicon=False
        )

        def fake_blastn(primers, db, **kwargs):
            out = {}
            for pname, pseq in primers.items():
                fwd_idx = locus.seq.find(pseq)
                is_fwd = fwd_idx >= 0
                local_start = fwd_idx if is_fwd else locus.seq.find(revcomp(pseq))
                out[pname] = [
                    # On-target self-hit on chr18:3405000..3406000 (MUST be ignored!)
                    BindingSite(
                        primer_name=pname,
                        subject="chr18",
                        start=3405000 + local_start,
                        end=3405000 + local_start + len(pseq),
                        strand="+" if is_fwd else "-",
                        mismatches=0,
                        mismatch_offsets_from_3p=(),
                        three_prime_mismatches=0,
                        tm_estimate=60.0,
                        can_prime=True,
                        note="on-target",
                    ),
                    # Real off-target hit on chr7 forming a ~250 bp off-target amplicon!
                    BindingSite(
                        primer_name=pname,
                        subject="chr7",
                        start=1000 if is_fwd else 1230,
                        end=(1000 if is_fwd else 1230) + len(pseq),
                        strand="+" if is_fwd else "-",
                        mismatches=0,
                        mismatch_offsets_from_3p=(),
                        three_prime_mismatches=0,
                        tm_estimate=60.0,
                        can_prime=True,
                        note="off-target",
                    ),
                ]
            return out

        monkeypatch.setattr(pl, "blastn_sites", fake_blastn)
        res = run_design(
            DesignRequest(
                template=locus,
                params=params,
                targets=IntervalSet([Interval(590, 767)]),
                blast_db="/fake/grcz12tu_db",
                target_locus=("chr18", 3405000, 3406000),
            )
        )
        assert res.pairs
        best = res.pairs[0]
        # On-target chr18 hit must be excluded, leaving exactly 1 off-target site (chr7).
        assert best.forward.offtarget_sites == 1
        assert best.reverse.offtarget_sites == 1
        assert len(best.offtarget_amplicons) >= 1
        assert any(a["subject"] == "chr7" for a in best.offtarget_amplicons)
        assert any("chr7" in n for n in best.notes)
        assert not best.is_specific


# --------------------------------------------------------------------------
# 4. Spatial chunking fixes 5'-biased candidate truncation
# --------------------------------------------------------------------------
class TestSpatialCandidateCoverage:
    def test_large_template_covers_3p_half(self):
        base = read_single_fasta(EXAMPLES / "demogenea_locus.fa").seq
        params = DesignParams().replace(max_candidates_per_side=64)
        ctx = TemplateContext(
            seq=base,
            params=params,
            backend=get_backend("builtin", params.conditions, params.anneal_temp_c),
            name="long_locus",
        )
        pool = enumerate_candidates(ctx, "F", IntervalSet([Interval(0, len(base))]))
        assert pool.primers
        starts = [p.start for p in pool.primers]
        assert min(starts) < 1000
        assert max(starts) > 3000, f"5'-biased truncation! max start was {max(starts)}"


# --------------------------------------------------------------------------
# 5. Native GRCz12tu / GRCz13ab + GRCz12ab swap warning + transcript junctions
# --------------------------------------------------------------------------
class TestNewAssembliesAndJunctions:
    def test_assembly_catalog_and_grcz12ab_swap_warning(self):
        tu = resolve_assembly("GRCz12tu")
        ab = resolve_assembly("GRCz13ab")
        assert tu is not None and tu.refseq == "GCF_049306965.2"
        assert ab is not None and ab.refseq == "GCF_052040795.2"
        assert "hub.txt" in tu.ucsc_hub and "hub.txt" in ab.ucsc_hub

        w = assembly_warning("GRCz12ab")
        assert w and "4" in w and "19" in w and "swapped" in w.lower() and "GRCz13ab" in w

        plan = FetchPlan()
        locus = fetch_locus(
            "chr4:1000-2000",
            source="ucsc",
            genome="GRCz12ab",
            chrom="chr4",
            start=1000,
            end=2000,
            plan=plan,
        )
        assert any("4" in msg and "19" in msg and "GRCz13ab" in msg for msg in locus.warnings)

    def test_ucsc_genark_urls_for_grcz12tu_and_grcz13ab(self):
        url_tu = UcscApi(genome="GRCz12tu").region_url("chr18", 3405001, 3406000)
        url_ab = UcscApi(genome="GRCz13ab").region_url("chr18", 3405001, 3406000)
        assert "hubUrl=" in url_tu and "GCF_049306965.2" in url_tu
        assert "hubUrl=" in url_ab and "GCF_052040795.2" in url_ab

    def test_ncbi_gene_fetch_routes_to_ucsc_genark(self):
        def _handler(url: str, timeout: float) -> str:
            if "api.ncbi.nlm.nih.gov" in url:
                return json.dumps(
                    {
                        "reports": [
                            {
                                "gene": {
                                    "gene_id": "558636",
                                    "symbol": "myo7aa",
                                    "description": "myosin VIIAa",
                                    "chromosomes": ["18"],
                                    "annotations": [
                                        {
                                            "assembly_accession": "GCF_049306965.2",
                                            "assembly_name": "GRCz12tu",
                                            "genomic_locations": [
                                                {
                                                    "genomic_accession_version": "NC_133193.1",
                                                    "genomic_range": {
                                                        "begin": "3405100",
                                                        "end": "3405900",
                                                        "orientation": "plus",
                                                    },
                                                }
                                            ],
                                        }
                                    ],
                                }
                            }
                        ]
                    }
                )
            # 3405100 - 100 = 3405000 .. 3405900 + 100 = 3406000 -> 1001 bp inclusive
            return json.dumps({"dna": ("ACGTacgt" * 126)[:1001]})

        tr = _FakeTransport(_handler)
        locus = fetch_locus(
            "myo7aa", source="ncbi", genome="GRCz12tu", flank=100, transport=tr
        )
        assert locus.assembly == "GRCz12tu"
        assert locus.gene == "myo7aa"
        assert len(locus.seq) == 1001
        assert locus.to_record().softmask, "expected lowercase repeats preserved"
        assert any("GCF_049306965.2" in u for u in tr.seen_urls)

    def test_fetch_transcript_preserves_junctions_for_qpcr_auto_load(self):
        tx_rec = read_single_fasta(EXAMPLES / "demogenea_transcript.fa")
        seq = tx_rec.seq

        def _handler(url: str, timeout: float) -> str:
            if "/lookup/symbol/" in url:
                return json.dumps(
                    {
                        "id": "ENSDARG0000001",
                        "display_name": "demogenea",
                        "assembly_name": "GRCz11",
                        "seq_region_name": "5",
                        "strand": 1,
                        "Transcript": [
                            {
                                "id": "ENSDART0000001",
                                "is_canonical": 1,
                                "strand": 1,
                                "Exon": [
                                    {"start": 1001, "end": 1210},  # 210 nt
                                    {"start": 3211, "end": 3540},  # 330 nt -> intron 2000 bp
                                    {"start": 6541, "end": 6540 + len(seq) - 540},  # intron 3000 bp
                                ],
                            }
                        ],
                    }
                )
            return f">ENSDART0000001\n{seq}\n"

        tr = _FakeTransport(_handler)
        locus = fetch_transcript("demogenea", transport=tr)
        assert locus.junction_offsets == (210, 540)
        assert dict(locus.intron_sizes) == {210: 2000, 540: 3000}

        rec = locus.to_record()
        assert "junctions=210,540" in rec.description
        design = design_qpcr(rec, get_preset("qpcr"), require_junction_spanning=True)
        assert design.pairs
        assert design.junctions == (210, 540)
        assert any(a["protection"] == "strong" for a in design.assessment)


# --------------------------------------------------------------------------
# 6. Dual-Strain TU x AB proofing
# --------------------------------------------------------------------------
class TestDualStrainComparison:
    def test_compare_and_proof_across_strains(self):
        tu = read_single_fasta(EXAMPLES / "myo7aa_locus.fa")
        seq_list = list(tu.seq)
        seq_list[150] = "A" if seq_list[150] != "A" else "G"
        seq_list[420] = "C" if seq_list[420] != "C" else "T"
        ab_seq = "".join(seq_list[:650]) + "".join(seq_list[653:])  # 3 bp deletion inside target
        ab = SeqRecord(name="GRCz13ab_myo7aa", seq=ab_seq)

        comp = compare_strain_loci(tu, ab)
        assert comp.snv_count >= 2
        assert comp.indel_count >= 1
        assert comp.mask.total_length >= 4
        assert comp.strand == "+"

        # Reverse-complemented secondary sequence auto-orients cleanly.
        ab_rc = SeqRecord(name="GRCz13ab_rc", seq=revcomp(ab_seq))
        comp_rc = compare_strain_loci(tu, ab_rc)
        assert comp_rc.strand == "-"
        assert comp_rc.snv_count >= 2

        res = webapp_run(
            {
                "mode": "genotype",
                "preset": "genotyping-gel",
                "template": f">{tu.name}\n{tu.seq}",
                "secondary_template": f">{ab.name}\n{ab.seq}",
                "targets": "591-767",
            }
        )
        assert res["ok"] and res["pairs"]
        assert "dual_strain" in res["pairs"][0]
        assert res["pairs"][0]["dual_strain"]["status"] == "SIZE_SHIFT"
        assert res["pairs"][0]["dual_strain"]["size_delta"] == -3

        proof_same = proof_pair_against_strain(
            res["pairs"][0]["forward_ordered"],
            res["pairs"][0]["reverse_ordered"],
            tu,
            expected_size=res["pairs"][0]["product_size"],
        )
        assert proof_same["status"] == "INVARIANT"


# --------------------------------------------------------------------------
# 7. Tetra-Primer ARMS-PCR
# --------------------------------------------------------------------------
class TestTetraPrimerArms:
    def test_arms_design_webapp_and_cli(self, tmp_path):
        locus = read_single_fasta(EXAMPLES / "demogenea_locus.fa")
        params = get_preset("genotyping-gel").replace(max_product_size=600)
        assays = design_arms(locus, 1767, "C", params, min_band_difference=50, max_assays=3)
        assert assays
        best = assays[0]
        assert len(best.wt_bands) == 2
        assert len(best.het_bands) == 3
        assert len(best.mut_bands) == 2
        assert abs(best.reference_size - best.variant_size) >= 50
        assert best.inner_forward.mismatch_offset_from_3p in (1, 2)
        assert best.inner_reverse.mismatch_offset_from_3p in (1, 2)

        r = webapp_run(
            {
                "mode": "arms",
                "preset": "genotyping-gel",
                "overrides": {"max_product_size": "600"},
                "template": (EXAMPLES / "demogenea_locus.fa").read_text(),
                "variant_position": 1768,
                "variant_base": "C",
            }
        )
        assert r["ok"] and r["tables"][0]["rows"]
        assert r["extra"]["digest_preview"]["kind"] == "ARMS-PCR"

        out_json = tmp_path / "arms.json"
        rc = cli_main(
            [
                "arms",
                "--template", str(EXAMPLES / "demogenea_locus.fa"),
                "--variant", "1768",
                "--variant-base", "C",
                "--max-product-size", "600",
                "--max-assays", "2",
                "--json-out", str(out_json),
                "--out", str(tmp_path / "arms.txt"),
            ]
        )
        assert rc == 0
        assert json.loads(out_json.read_text())["assays"]


# --------------------------------------------------------------------------
# 8. Size-Staggered Multiplex Fluorescent CRISPR-STAT
# --------------------------------------------------------------------------
class TestMultiplexCrisprStat:
    def test_multiplex_three_loci_staggered_peaks(self, tmp_path):
        m = read_single_fasta(EXAMPLES / "myo7aa_locus.fa")
        a = read_single_fasta(EXAMPLES / "demogenea_locus.fa")
        b = read_single_fasta(EXAMPLES / "demogeneb_locus.fa")
        # Deliberately put wide target first to verify smart target-aware bin ordering!
        loci = [
            MultiplexLocus(name=m.name, template=m, targets=IntervalSet([Interval(590, 767)])),
            MultiplexLocus(name=a.name, template=a, targets=IntervalSet([Interval(1699, 1800)])),
            MultiplexLocus(name=b.name, template=b),
        ]
        design = design_multiplex(loci, min_size=100, max_size=440, min_peak_gap=40)
        assert len(design.pairs) == 3
        assert design.tail_shift == 25  # M13F (18) + pig-tail (7)
        peaks = sorted(p["peak_bp"] for p in design.peak_sizes())
        for i in range(len(peaks) - 1):
            assert peaks[i + 1] - peaks[i] >= 35
        assert design.plan is not None
        companions = [o for o in design.plan.oligos if o.name == "M13F_universal"]
        assert len(companions) == 1

        multi_fa = tmp_path / "loci.fa"
        write_fasta([m, a], multi_fa)
        rc = cli_main(
            [
                "multiplex",
                "--template", str(multi_fa),
                "--idt-plate-out", str(tmp_path / "plate.tsv"),
                "--out", str(tmp_path / "mux.txt"),
            ]
        )
        assert rc == 0
        assert "Well Position" in (tmp_path / "plate.tsv").read_text()


# --------------------------------------------------------------------------
# 9. Ohnolog-proof HCR v3.0 split-initiator probe designer
# --------------------------------------------------------------------------
class TestHcrV3SplitInitiator:
    def test_antiparallel_probe_geometry_and_choi_sequences(self):
        for name in ("B1", "B2", "B3", "B4", "B5"):
            amp = HCR_AMPLIFIERS[name]
            assert len(amp.odd_initiator) == 18
            assert len(amp.even_initiator) == 18
            assert len(amp.odd_spacer) == 2
            assert len(amp.even_spacer) == 2

        tx = read_single_fasta(EXAMPLES / "demogenea_transcript.fa")
        design = design_hcr_probes(tx, amplifier="B1", max_pairs=10)
        assert design.probes
        amp = HCR_AMPLIFIERS["B1"]
        for p in design.probes:
            assert len(p.odd_seq) == 45
            assert len(p.even_seq) == 45
            tile = tx.seq[p.start : p.end]
            assert len(tile) == 52
            assert p.odd_seq == amp.odd_initiator + amp.odd_spacer + revcomp(tile[:25])
            assert p.even_seq == revcomp(tile[27:52]) + amp.even_spacer + amp.even_initiator

        opool = design.idt_opool_tsv()
        lines = opool.strip().splitlines()
        assert lines[0] == "Pool name\tSequence"
        assert len(lines) == 1 + 2 * len(design.probes)

    def test_hcr_rejects_conserved_ohnolog_tiles(self, tmp_path):
        tx = read_single_fasta(EXAMPLES / "demogenea_transcript.fa")
        self_panel = ParalogPanel(records=[tx])
        blocked = design_hcr_probes(tx, amplifier="B2", panel=self_panel, max_pairs=10)
        assert len(blocked.probes) == 0

        opool_path = tmp_path / "opool.tsv"
        rc = cli_main(
            [
                "hcr",
                "--template", str(EXAMPLES / "demogenea_transcript.fa"),
                "--avoid", str(EXAMPLES / "demogeneb_transcript.fa"),
                "--amplifier", "B3",
                "--max-probes", "12",
                "--opool-out", str(opool_path),
                "--out", str(tmp_path / "hcr.txt"),
            ]
        )
        assert rc == 0
        assert "Pool name\tSequence" in opool_path.read_text()


# --------------------------------------------------------------------------
# 10. Batch GRCz11 -> GRCz12tu primer migrator / auditor
# --------------------------------------------------------------------------
class TestBatchMigrationAuditor:
    def test_audit_pass_warn_fail_and_redesign(self, tmp_path):
        target = read_single_fasta(EXAMPLES / "demogenea_locus.fa")
        params = get_preset("genotyping-gel")
        good_pair = design_genotyping(
            target, params, targets=IntervalSet([Interval(1699, 1800)])
        ).pairs[0]

        mut_f = (
            good_pair.forward.seq[:5]
            + ("A" if good_pair.forward.seq[5] != "A" else "C")
            + good_pair.forward.seq[6:]
        )
        text = "\n".join(
            [
                f"clean_pair\t{good_pair.forward.seq}\t{good_pair.reverse.seq}\t{good_pair.product_size}",
                f"internal_mm\t{mut_f}\t{good_pair.reverse.seq}\t{good_pair.product_size}",
                "dead_pair\tACGTACGTACGTACGTACGT\tTGCATGCATGCATGCATGCA\t250",
            ]
        )
        parsed = parse_primer_pairs_text(text)
        audits = audit_primer_pairs(parsed, target, params, redesign_failed=True)
        by_name = {a.name: a for a in audits}
        assert by_name["clean_pair"].status == "PASS"
        assert by_name["internal_mm"].status == "WARN"
        assert by_name["dead_pair"].status == "FAIL"
        assert by_name["dead_pair"].replacement is not None

        pfile = tmp_path / "legacy.tsv"
        pfile.write_text(text + "\n")
        rc = cli_main(
            [
                "migrate",
                "--template", str(EXAMPLES / "demogenea_locus.fa"),
                "--primers", str(pfile),
                "--redesign-failed",
                "--out", str(tmp_path / "mig.txt"),
            ]
        )
        assert rc == 1
        assert "replacement for dead_pair" in (tmp_path / "mig.txt").read_text()


# --------------------------------------------------------------------------
# 11. NGS tails, new presets, IDT 96-well plate, CRISPResso2 & PCR setup
# --------------------------------------------------------------------------
class TestTailsExportsAndBatch:
    def test_ngs_tails_presets_and_exports(self):
        assert TAILS["Nextera_F"].seq == "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
        assert TAILS["Nextera_R"].seq == "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
        assert TAILS["ONT_F"].seq == "TTTCTGTTGGTGCTGATATTGC"
        assert TAILS["ONT_R"].seq == "ACTTGCCTGTCGCTCTATCTTC"
        assert get_preset("sanger-editr").min_product_size >= 450
        assert get_preset("long-range").max_product_size >= 3000

        locus = read_single_fasta(EXAMPLES / "myo7aa_locus.fa")
        design = design_genotyping(
            locus,
            get_preset("genotyping-fluorescent"),
            targets=IntervalSet([Interval(590, 767)]),
            tails="fluorescent",
            is_fluorescent=True,
        )
        assert design.pairs
        assert not any(
            "too small to separate reliably on agarose" in w for w in design.result.warnings
        )
        assert all(r["peak_size"] == r["size"] + 25 for r in design.allele_sizes)

        plan = reaction_plan(design.pairs[:2], scheme="illumina-nextera")
        plate = write_idt_plate(plan.oligos)
        plate_lines = plate.strip().splitlines()
        assert plate_lines[0].startswith("Well Position\tName\tSequence")
        assert plate_lines[1].startswith("A1\t")
        for row in plate_lines[1:]:
            seq = row.split("\t")[2]
            assert seq == seq.upper()

        cr = write_crispresso_sheet(design.pairs[:2], locus.seq)
        assert "amplicon_seq" in cr.splitlines()[0]

        setup = pcr_setup_summary(60.0, scheme="fluorescent", product_size=220)
        assert setup["ta_q5_c"] > setup["ta_taq_c"]
        assert "1:4:4" in setup["primer_mix"]


# --------------------------------------------------------------------------
# 12. Standalone Cloud Run HTTP server (`danioprime serve`)
# --------------------------------------------------------------------------
class TestStandaloneHttpServer:
    def test_http_endpoints_and_security(self):
        fake_tr = _FakeTransport(lambda url, timeout: json.dumps({"dna": "ACGTacgt" * 100}))
        srv = create_server(
            "127.0.0.1", 0, static_dir=DOCS, fetch_transport=fake_tr
        )
        port = srv.server_address[1]
        base = f"http://127.0.0.1:{port}"
        thread = threading.Thread(target=srv.serve_forever, daemon=True)
        thread.start()
        try:
            with urllib.request.urlopen(f"{base}/") as resp:
                assert resp.status == 200
                assert b"danioprime" in resp.read()
            with urllib.request.urlopen(f"{base}/worker.js") as resp:
                assert resp.status == 200
                assert b"loadPyodide" in resp.read()
            with urllib.request.urlopen(f"{base}/favicon.svg") as resp:
                assert resp.status == 200
                assert "image/svg+xml" in resp.headers.get("Content-Type", "")

            with urllib.request.urlopen(f"{base}/api/health") as resp:
                hd = json.loads(resp.read())
                assert hd["ok"] is True
                assert hd["engine"] == "native-python"
            with urllib.request.urlopen(f"{base}/api/metadata") as resp:
                md = json.loads(resp.read())
                assert "hcr" in md["modes"] and "arms" in md["modes"]

            req = urllib.request.Request(
                f"{base}/api/run",
                data=json.dumps(
                    {
                        "mode": "genotype",
                        "preset": "genotyping-gel",
                        "template": (EXAMPLES / "myo7aa_locus.fa").read_text(),
                        "targets": "591-767",
                    }
                ).encode(),
                headers={"Content-Type": "application/json"},
            )
            with urllib.request.urlopen(req) as resp:
                res = json.loads(resp.read())
                assert res["ok"] and res["pairs"]
                assert res["idt_plate"].startswith("Well Position\t")

            freq = urllib.request.Request(
                f"{base}/api/fetch",
                data=json.dumps(
                    {"target": "chr18:3405001-3405800", "assembly": "GRCz12tu"}
                ).encode(),
                headers={"Content-Type": "application/json"},
            )
            with urllib.request.urlopen(freq) as resp:
                fres = json.loads(resp.read())
                assert fres["ok"] and fres["fasta"].startswith(">")

            with pytest.raises(urllib.error.HTTPError) as excinfo:
                urllib.request.urlopen(f"{base}/../pyproject.toml")
            assert excinfo.value.code in (403, 404)
        finally:
            srv.shutdown()
            srv.server_close()
            thread.join(timeout=3)
