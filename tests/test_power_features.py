"""Tests for the five power-user zebrafish workbench features.

Covers:
1. GeneWeld pGTag / PCR-dsDNA / ssODN HDR donor & in-frame homology-arm designer
2. One-Click Zebrafish Ohnolog Auto-Finder (73 curated pairs + /api/ohnologs)
3. GenBank (.gb) / SnapGene & CRISPResso2 Batch exports
4. Verified Zebrafish Controls & Transgene Primer Library + verified real examples across tabs
5. Polymerase-Aware Tm/Ta & Interactive Fin-Clip Master Mix Calculator
"""

from __future__ import annotations

import json
import threading
import urllib.request
from pathlib import Path

from danioprime.assays.geneweld import design_geneweld_donor
from danioprime.controls import VERIFIED_CONTROLS, list_verified_controls
from danioprime.genome.ohnologs import (
    VERIFIED_ZEBRAFISH_OHNOLOG_PAIRS,
    discover_ohnologs,
    extract_symbol_from_fasta,
)
from danioprime.report.export import (
    build_features_from_design,
    format_crispresso2_batch,
    format_genbank,
)
from danioprime.sequence import SeqRecord, read_single_fasta, revcomp
from danioprime.server import create_server
from danioprime.thermo.polymerase import (
    list_polymerases,
    master_mix_recipe,
    pcr_cycling_profile,
    polymerase_ta,
    polymerase_tm,
)
from danioprime.webapp import run, ui_metadata

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


class TestGeneWeldDonorDesigner:
    def test_pgtag_bfuai_bspqi_overhangs_and_translation(self):
        tyr = read_single_fasta(EXAMPLES / "tyr_exon4_locus.fa")
        gal4 = read_single_fasta(EXAMPLES / "pgtag_gal4vp16_bactin.fa")
        donor = design_geneweld_donor(
            tyr, 1100, arm_length=24, frame_padding=0, vector_series="pgtag", cassette=gal4
        )
        assert len(donor.oligos) == 4
        assert [o.overhang for o in donor.oligos] == ["gcgg", "atcc", "aag", "cgg"]
        # Non-homologous 3-bp spacers must share zero bases with adjacent genomic flank
        flank5 = tyr.seq[1100 - 27 : 1100 - 24]
        flank3 = tyr.seq[1100 + 24 : 1100 + 27]
        assert not (set(donor.nh_spacer_5p) & set(flank5))
        assert not (set(donor.nh_spacer_3p) & set(flank3))
        # Junction protein reads cleanly into GSG-P2A (GSGATNFS) with no stop codon
        assert "GSGATNFS" in donor.junction_protein
        assert not donor.has_premature_stop

    def test_pcr_dsdna_and_ssodn_pam_blocking(self):
        aqp = read_single_fasta(EXAMPLES / "aqp1a1_exon1_locus.fa")
        egfp = read_single_fasta(EXAMPLES / "pgtag_egfp_sv40.fa")
        pcr_donor = design_geneweld_donor(
            aqp, 1100, arm_length=48, vector_series="pcr-dsdna", cassette=egfp
        )
        assert len(pcr_donor.oligos) == 2
        assert all(o.overhang == "/5AmMC6/" for o in pcr_donor.oligos)

        # ssODN without insert preserves intact + strand PAM -> auto-blocks distal G
        ss = design_geneweld_donor(
            aqp,
            1100,
            arm_length=48,
            vector_series="ssodn",
            cassette=None,
            sgrna="GGCTTTCTGGCGGGCCGTCC",
            block_pam=True,
        )
        assert len(ss.oligos) == 1
        assert "mutated to TGA" in ss.ssodn_pam_status
        assert "GGCTTTCTGGCGGGCCGTCCTGG" not in ss.ssodn_sequence

    def test_internal_bfuai_site_flagged(self):
        # Embed BfuAI recognition site ACCTGC inside 5' homology arm
        seq = "A" * 100 + "ACCTGCCCCCCCCCCCCCCC" + "G" * 100
        rec = SeqRecord(name="bfu_test", seq=seq)
        donor = design_geneweld_donor(rec, 120, arm_length=24, vector_series="pgtag")
        assert any("BfuAI" in s for s in donor.site_conflicts_5p)
        assert any("BfuAI" in w for w in donor.warnings)


class TestOhnologAutoFinder:
    def test_curated_pairs_and_fasta_extraction(self):
        assert len(VERIFIED_ZEBRAFISH_OHNOLOG_PAIRS) >= 70
        assert extract_symbol_from_fasta(">sox9a-201 ENSDART00000005676") == "sox9a"
        assert extract_symbol_from_fasta(">mitfa_w2_locus GRCz12tu") == "mitfa"
        assert extract_symbol_from_fasta(">aqp1a1_exon1_locus GRCz12tu") == "aqp1a.1"
        hits = discover_ohnologs("sox9a", allow_network=False)
        assert hits and hits[0]["symbol"] == "sox9b"
        mitf_hits = discover_ohnologs("mitfa", allow_network=False)
        assert mitf_hits and mitf_hits[0]["symbol"] == "mitfb"

    def test_server_ohnologs_endpoint(self):
        # Pass a dummy transport so fetch_transport is non-None (pure offline test, zero network)
        srv = create_server("127.0.0.1", 0, static_dir=ROOT / "docs", fetch_transport=object())
        port = srv.server_address[1]
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        try:
            with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/ohnologs?symbol=myo7aa", timeout=5) as r:
                d = json.loads(r.read().decode())
            assert d["ok"] and d["ohnologs"][0]["symbol"] == "myo7ab"

            req = urllib.request.Request(
                f"http://127.0.0.1:{port}/api/ohnologs",
                data=json.dumps({"fasta": ">sox9a-201 ENSDART00000005676\nACGT"}).encode(),
                headers={"Content-Type": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=5) as r:
                d2 = json.loads(r.read().decode())
            assert d2["ok"] and d2["symbol"] == "sox9a" and d2["ohnologs"][0]["symbol"] == "sox9b"
        finally:
            srv.shutdown()
            srv.server_close()


class TestGenBankAndCrispresso2Exports:
    def test_genotype_returns_valid_genbank_and_crispresso_batch(self):
        r = run(
            {
                "mode": "genotype",
                "template": (EXAMPLES / "kars1_locus.fa").read_text(),
                "targets": "550-715",
                "sgrna": "GGAACCTGTCATTGGAGTGA",
                "preset": "genotyping-gel",
            }
        )
        assert r["ok"]
        gb = r["genbank"]
        assert gb.startswith("LOCUS       kars1_locus")
        assert "FEATURES             Location/Qualifiers" in gb
        assert "primer_bind" in gb
        assert "ORIGIN" in gb and gb.rstrip().endswith("//")
        # Verify 1-based primer_bind coordinates match actual template slice
        p0 = r["pairs"][0]
        assert f"{p0['forward_start'] + 1}..{p0['forward_end']}" in gb
        assert f"complement({p0['reverse_start'] + 1}..{p0['reverse_end']})" in gb

        cb = r["crispresso_batch"]
        header = cb.splitlines()[0].split("\t")
        assert header == [
            "name",
            "fastq_r1",
            "fastq_r2",
            "amplicon_seq",
            "guide_seq",
            "expected_hdr_amplicon_seq",
        ]
        assert "GGAACCTGTCATTGGAGTGA" in cb

    def test_format_genbank_and_batch_helpers(self):
        feats = build_features_from_design(
            "ACGT" * 50,
            targets=[(50, 70)],
            snps=[{"pos": 60, "ref": "A", "alt": "G"}],
        )
        gb = format_genbank("test_locus", "ACGT" * 50, features=feats)
        assert "Strain_SNP_60" in gb and "Target_1" in gb
        tsv = format_crispresso2_batch([{"name": "s1", "amplicon_seq": "ACGTACGT", "guide_seq": "ACGT"}])
        assert "s1_R1.fastq.gz\ts1_R2.fastq.gz\tACGTACGT\tACGT" in tsv


class TestPolymeraseTmAndMasterMix:
    def test_polymerase_profiles_and_q5_runs_hotter_than_taq(self):
        polys = list_polymerases()
        assert {p["key"] for p in polys} == {"taq", "q5", "phusion", "onetaq", "kapa"}
        f = "CTGGAGGCCAGCTCAAACAT"
        r = "ATCAAGAAGAGTAGTACCGCTAGCATTAC"
        ta_taq = polymerase_ta(f, r, "taq")
        ta_q5 = polymerase_ta(f, r, "q5")
        ta_phu = polymerase_ta(f, r, "phusion")
        assert ta_q5["ta"] > ta_taq["ta"] + 5.0
        assert ta_phu["ta"] > ta_taq["ta"] + 4.0
        assert polymerase_tm(f, "q5") > polymerase_tm(f, "taq")

        cyc = pcr_cycling_profile(420, f, r, polymerase="q5")
        assert cyc["ta"] == ta_q5["ta"]
        assert cyc["steps"][0]["temp_c"] == 98

    def test_master_mix_recipe_standard_and_fluorescent(self):
        std = master_mix_recipe(n_reactions=24, reaction_ul=20.0, overage_pct=10.0, polymerase="q5")
        assert std["effective_reactions"] == 26.4
        assert any("Q5" in row["component"] for row in std["rows"])

        fl = master_mix_recipe(n_reactions=12, reaction_ul=20.0, fluorescent_m13=True)
        assert any("6-FAM M13" in row["component"] for row in fl["rows"])


class TestVerifiedControlsAndAllTabExamples:
    def test_controls_library_and_pgtag_verbatim_matches(self):
        controls = list_verified_controls()
        assert len(controls) == len(VERIFIED_CONTROLS) >= 14
        by_id = {c["id"]: c for c in controls}
        egfp = read_single_fasta(EXAMPLES / "pgtag_egfp_sv40.fa").seq.upper()
        gal4 = read_single_fasta(EXAMPLES / "pgtag_gal4vp16_bactin.fa").seq.upper()
        for cid, seq in (("egfp_187", egfp), ("egfp_437", egfp), ("gal4vp16_pgtag", gal4)):
            c = by_id[cid]
            fi = seq.find(c["forward"])
            ri = seq.find(revcomp(c["reverse"]))
            assert fi >= 0 and ri >= 0
            assert ri + len(c["reverse"]) - fi == c["product_bp"]

    def test_verified_examples_on_point_edit_probes_and_multiplex(self):
        # Point Edit: mitfa^w2 (dCAPS + ARMS) and slc24a5^b1 (dCAPS)
        for fn, mode in (
            ("mitfa_w2_locus.fa", "dcaps"),
            ("mitfa_w2_locus.fa", "arms"),
            ("slc24a5_b1_locus.fa", "dcaps"),
        ):
            res = run({"mode": mode, "template": (EXAMPLES / fn).read_text(), "variant_position": 800, "variant_base": "T"})
            assert res["ok"] and res["tables"][0]["rows"], f"{fn} {mode} failed"

        # In Situ & HCR v3.0: real sox9a vs sox9b ohnolog pair
        s9a = (EXAMPLES / "sox9a_transcript.fa").read_text()
        s9b = (EXAMPLES / "sox9b_transcript.fa").read_text()
        r_is = run({"mode": "insitu", "template": s9a, "avoid": s9b, "scheme": "riboprobe-dual-t7-sp6"})
        r_hc = run({"mode": "hcr", "template": s9a, "avoid": s9b, "amplifier": "B1", "max_probes": 15})
        assert r_is["ok"] and r_is["pairs"]
        assert r_hc["ok"] and r_hc["tables"][0]["rows"]

        # Multiplex CRISPR-STAT: verified 3-locus GRCz12tu panel
        panel_fa = "\n\n".join(
            (EXAMPLES / f).read_text().strip()
            for f in ("kars1_locus.fa", "tyr_exon4_locus.fa", "aqp1a1_exon1_locus.fa")
        )
        r_mx = run(
            {
                "mode": "multiplex",
                "template": panel_fa,
                "targets": "kars1_locus:550-715\ntyr_exon4_locus:1050-1150\naqp1a1_exon1_locus:1050-1150",
                "tails": "fluorescent",
                "preset": "genotyping-fluorescent",
            }
        )
        assert r_mx["ok"] and len(r_mx["pairs"]) == 3
        assert "amplicon_seq" in r_mx["crispresso_batch"]

    def test_ui_metadata_and_html_markers(self):
        meta = ui_metadata()
        assert len(meta["polymerases"]) == 5
        assert len(meta["controls"]) >= 14
        assert len(meta["curated_ohnologs"]) >= 70
        html = (ROOT / "web" / "index.html").read_text()
        for marker in (
            'id="controls-btn"',
            'id="controls-modal"',
            'id="j-donor-series"',
            'id="j-frame-pad"',
            'id="j-gene-strand"',
            'id="d-example-sel"',
            'id="a-example-sel"',
            'id="i-example-sel"',
            'id="h-example-sel"',
            'data-find-ohnolog="g"',
            'data-dl="genbank"',
            "renderPolymeraseBench",
            "renderDonorCard",
        ):
            assert marker in html, f"{marker} missing from web/index.html"
