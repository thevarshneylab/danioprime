# danioprime

[![CI](https://github.com/thevarshneylab/danioprime/actions/workflows/ci.yml/badge.svg)](https://github.com/thevarshneylab/danioprime/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org)
[![Licence](https://img.shields.io/badge/licence-MIT-green)](LICENSE)

Zebrafish-aware PCR primer design: **ohnolog discrimination**, **strain-variant masking**, and the **assay geometry** that is normally done by hand.

Primer3 solves the thermodynamics problem well, and `danioprime` does not try to replace it. What a generic designer cannot know is that the gene you are working on probably has a near-identical paralog, that your wild-type line is not isogenic, and that a genotyping amplicon has to span the lesion without touching it. Those are the three things this tool is for.

**[Use it in your browser →](https://thevarshneylab.github.io/danioprime/)** — no install, and nothing you paste is uploaded.

Or locally:

```bash
pip install danioprime
```

Pure Python, no required dependencies. Optional extras: `pip install "danioprime[primer3]"` to use libprimer3 for the thermodynamics instead of the built-in engine.

---

## Start with a real gene

`danioprime fetch` pulls the locus from Ensembl, so the first step is a gene name rather than hunting for a FASTA:

```bash
danioprime fetch myo7aa --flank 2000 --out myo7aa_locus.fa
danioprime fetch myo7aa --transcript --out myo7aa_cdna.fa
```

```
wrote myo7aa_locus.fa: myo7aa, <N> bp
  <assembly> <chr>:<start>-<end> | strand + | <N> bp | gene +/- 2,000 bp |
  ENSDARG00000099871 | myosin VIIAa | via Ensembl REST | retrieved 2026-11-12
```

(The assembly, contig and coordinates are whatever Ensembl serves for the release you fetch from, which is why they are not written out here.)

The header is the point. It records **the assembly the server reported** — never one assumed here — along with the coordinates, the source and the date, because a template whose assembly is unknown cannot be checked against a variant set, a GTF, or a primer you ordered six months ago. Pass it on and a variant set on another assembly is refused rather than misapplied:

```bash
danioprime genotype --template myo7aa_locus.fa --assembly GRCz11 \
    --target <the exon you edited> --preset genotyping-fluorescent \
    --tails fluorescent --variant-source nhgri1
```

`--dry-run` prints the URLs it would request and fetches nothing, which is the quickest way to find out what to allow through a restrictive proxy. `--source ucsc` fetches by coordinates from a named assembly instead, for when you need danRer11 specifically; `--base-url` points at a mirror or a local Ensembl REST install.

`examples/myo7aa.sh` runs the whole thing — locus, transcript, ohnolog panel, genotyping, in situ probe, qPCR — against the real gene. *myo7aa* is the **mariner** gene: zebrafish myosin VIIAa, orthologue of human *MYO7A*, where mutations cause Usher syndrome type 1B. Ernest et al. (2000) showed *mariner* mutants have defective sensory hair cells, making it the first fish model of human hereditary deafness. It is a reasonable example here because it has an ohnolog, it is large enough to be realistic, and the high-throughput CRISPR screen whose M13-tailed fluorescent-PCR genotyping this tool implements — Varshney et al. (2015), *Genome Res* 25:1030–42 — is among the publications ZFIN lists for it.

### One real locus, checked in

`examples/myo7aa_locus.fa` is **real zebrafish sequence**: 1,000 bp of chromosome 18 on danRer11, `chr18:3,405,001–3,406,000`, inside *myo7aa*. `examples/myo7aa.gtf` carries the real RefSeq exon that sits in it.

```bash
danioprime design --template examples/myo7aa_locus.fa --target 679 \
    --preset genotyping-gel --tails fluorescent
```

It is worth having checked in because it shows two things synthetic sequence cannot. It is 40% GC, because this genome is AT-rich — so the Tm window a human-tuned tool would give you is the wrong one. And **41% of it is repeat-masked**, in lower case, which is the single most common reason a zebrafish primer that looks perfect does not work.

The provenance is in the header, and the tests check the sequence *against the annotation* rather than against a stored copy of itself: *myo7aa* is on the minus strand, so each intron's canonical GT…AG reads as AC and CT on the plus strand, and those dinucleotides have to land exactly where the GTF says the boundaries are. Drop a base, shift the window, edit the coordinates, or paste in a synthetic sequence behind the same header, and that check fails.

It is a 1 kb window rather than the whole 96 kb gene, so it suits `design`, `genotype` and `dcaps` but has only one exon — not enough for a spliced transcript. For the full locus or the cDNA, `fetch` it.

> **Everything else in `examples/` is synthetic**, and named so that it cannot be mistaken for a real gene (`demogenea`, `demogeneb`). It exists so the tests and the browser demo run offline and deterministically, and it is built to contain the hard cases — a 94%-identical ohnolog, a conserved exon block, strain variants in an otherwise attractive primer site. Every one of those headers says SYNTHETIC, and a test asserts it.

---

## Why a zebrafish-specific tool

### 1. The teleost genome duplication

Zebrafish retain thousands of ohnolog pairs from the teleost-specific whole-genome duplication, conventionally named `geneA`/`geneB`. Coding-sequence identity between them is often high enough that a pair designed against one gene model amplifies both — and because the paralog is a real gene rather than a repeat, nothing in a standard workflow flags it.

`danioprime` asks the question directly:

```bash
danioprime genotype --template demogenea_locus.fa \
                    --target 1711-2040 \
                    --avoid demogeneb_locus.fa
```

```
  demogenea_locus_gt_p1  314 bp  penalty 1.93
    F  GTGGCTCATAACCTGTGATAG
       21 nt  Tm 59.9C  GC 48%  pos 1674-1694  hairpin -2.4
    R  GAGAGGCGATGGTGTATTATG
       21 nt  Tm 60.0C  GC 48%  pos 1967-1987  hairpin -0.7
       - discriminates demogeneb_locus by a mismatch 1 nt from the 3' end
    - no product predicted on the avoid-panel
```

Without `--avoid`, the same run picks a reverse primer at 1877-1895 — a **perfect** match to the ohnolog, because it sits in a conserved exon block. The tool rewards the trick experimentalists use by hand: putting the primer's 3'-terminal bases over a position where the two ohnologs differ, so discrimination comes from extension failure rather than from a Tm difference that a permissive annealing temperature washes out.

The `--avoid` panel is not ohnolog-specific. Any "must not amplify" sequence works: a family member, a pseudogene, a transgene backbone, the unedited allele.

### 2. Priming is not sequence identity

The question that matters is not *"does this primer have a similar sequence elsewhere"* but *"can a polymerase extend from it elsewhere"*. Those differ, and conflating them is why BLAST output is a poor proxy for specificity:

- A primer with 6 internal mismatches and a perfect 3' end **will** prime.
- A primer with one mismatch at its 3'-terminal base **will not**, however well the rest matches, because the polymerase needs a correctly paired 3'-OH.

Every candidate site is judged on three criteria, reported separately: mismatches in the 3'-terminal window, total mismatches, and the estimated Tm of the imperfect duplex.

### 3. Strain polymorphism

TU, AB, TL and WIK are not isogenic. A primer sitting on a SNP that segregates in your line fails on one allele and looks exactly like a genotype — the worst kind of failure, because it is silent.

```bash
danioprime genotype --template demogenea_locus.fa --target 1711-2040 \
                    --variants sanger_zfish.vcf.gz --variant-chrom chr5 \
                    --template-offset 12400000 \
                    --strain TU --heterozygous-only
```

A variant anywhere in the footprint is penalised; a variant within the 3'-terminal window is **always** disqualifying. `--heterozygous-only` is the detail that matters in practice: a position fixed homozygous-alternate in your line is *not* a hazard — the primer just has to match the line, not the reference — so excluding those recovers primer sites that naive masking throws away.

#### Published variant sets, queried by region

You do not need a local VCF. `danioprime sources` lists published resources that can be read over the network, and only the locus is transferred:

```bash
danioprime genotype \
    --region chr5:1,000,000-1,006,000 --reference danRer11.fa \
    --assembly danRer11 \
    --variant-source nhgri1 --strain NHGRI1 --heterozygous-only
```

```
note: 1,284 variant(s) from NHGRI-1 (danRer11) in chr5:1000001-1006000;
      66 kB fetched in 1 request(s)
```

`nhgri1` is the **NHGRI-1** line from the Burgess lab at NHGRI ([LaFave et al. 2014](https://doi.org/10.1534/genetics.114.166769)), the strain built so that "the exact sequence (with all variants) of a particular genomic region" is known. The VCF is 214 MB; using its tabix index, a locus costs about **66 kB of transfer regardless of dataset size**, so there is nothing to download and nothing to keep in sync. The index itself is cached after first use.

`--variants-url` takes any bgzip-compressed, tabix-indexed VCF or BED, local or remote, so a resource missing from the registry is never a blocker. The same data is also browsable as the `ZebrafishGenomics` UCSC track hub, which `danioprime sources` prints.

#### The assembly trap, and why this refuses rather than warns

Every published zebrafish variant set is on **danRer11 / GRCz11**. ZFIN has moved to GRCz12tu, and the coordinates are not transferable — shifts of tens to hundreds of kilobases are normal.

Masking a GRCz12tu template with GRCz11 coordinates would exclude the wrong bases *while reporting that known polymorphisms were avoided*. That is worse than not checking at all, so `danioprime` **refuses** the combination:

```
danioprime: NHGRI-1 is on danRer11, but the template coordinates were declared
as GRCz12tu. These assemblies' coordinates are not transferable [...] so masking
would exclude the wrong bases while reporting that known variants were avoided.
Either supply a danRer11 template, lift your coordinates over to danRer11
first, or pass --allow-assembly-mismatch if you have already done so.
```

An ad-hoc `--variants-url` carries no assembly that can be read, so its assembly is reported as `unknown (unverified)` with a warning, rather than echoing back whatever you declared as though it had been checked.

### 4. Assay geometry

| Mode | What it enforces |
|---|---|
| `genotype` | Amplicon spans the lesion; **neither primer touches it**; gel, fluorescent CRISPR-STAT (+25 bp shift), Sanger/EditR, Illumina Nextera, and Nanopore barcoding presets |
| `qpcr` | Exon-junction-spanning primer where possible (auto-reads `junctions=` from `fetch --transcript`), with graded genomic-DNA protection |
| `dcaps` | Checks **0-mismatch natural CAPS/RFLP** sites first, then mismatch-Tm-calibrated dCAPS with base-editor `--bystander` warnings |
| `arms` | Single-tube 4-primer **Tetra-Primer ARMS-PCR** (zero restriction enzymes), checking all 6 pairwise primer-dimers and Ye et al. −2/−3 destabilising mismatches |
| `junction` | One primer in genomic sequence outside the homology arm, one in the cassette — so donor plasmid cannot give false knock-in positives |
| `insitu` | Riboprobe template with T7/T3/SP6 promoter(s), checked for **whole-amplicon** ohnolog cross-hybridisation |
| `hcr` | Ohnolog-proof **HCR v3.0** split-initiator probe pools (`B1`–`B5`, Choi et al. 2018) with paralog half-probe filtering and IDT oPool TSV export |
| `multiplex` | Size-staggered 2–6 locus **Multiplex Fluorescent PCR / CRISPR-STAT** with non-overlapping ±15 bp capillary peak windows and a single shared `M13F_universal` oligo |
| `migrate` | Batch **`GRCz11 → GRCz12tu / GRCz13ab`** legacy primer auditor (`PASS`/`WARN`/`FAIL`) with amplicon size-delta detection and `--redesign-failed` replacements |
| `batch` | Up to 96 loci in one pass with ready-to-upload **IDT 96-well Plate** TSV (A1–H12, uppercase) |
| `design` | General-purpose target/exclude-region design (repeat soft-masking ON by default) |
| `check` | Evaluate primers you already ordered, including dimers and avoid-panel cross-priming |

---

## Native `GRCz12tu` & `GRCz13ab` support and Dual-Strain TU × AB proofing

`danioprime fetch` supports Ensembl (`danRer11`), UCSC / GenArk hubs (`GRCz12tu` / `GRCz13ab` / `danRer11`), and NCBI Datasets (`--source ncbi`):

```bash
# Fetch on the current ZFIN T2T Tübingen reference (GRCz12tu) and AB reference (GRCz13ab)
danioprime fetch myo7aa --source ncbi --assembly GRCz12tu --flank 1500 --out myo7aa_tu.fa
danioprime fetch myo7aa --source ncbi --assembly GRCz13ab --flank 1500 --out myo7aa_ab.fa

# Design primers that work identically across BOTH TU and AB fish
danioprime genotype --template myo7aa_tu.fa --secondary-strain myo7aa_ab.fa \
    --preset genotyping-fluorescent --tails fluorescent --idt-plate-out plate.tsv

# Audit legacy GRCz11 lab primers against GRCz12tu and redesign failures
danioprime migrate --primers lab_primers.tsv --template myo7aa_tu.fa \
    --secondary-strain myo7aa_ab.fa --redesign-failed
```

> **Warning on `GRCz12ab`:** `GCA_049306925.1` had chr4 and chr19 swapped and was superseded by `GRCz13ab` (`GCF_052040795.2`). `danioprime` flags `GRCz12ab` explicitly in both CLI and browser interfaces.

---

## Worked examples

The `examples/` directory ships a synthetic dataset built to have the properties that make zebrafish design hard — a mock ohnolog pair with a conserved exon block, a VCF with TU/AB genotypes, and a knock-in cassette — alongside 1 kb of real *myo7aa* sequence. `examples/demo.sh` runs the workflow.

### Genotype a crispant

```bash
danioprime genotype \
    --template examples/demogenea_locus.fa \
    --target 1751-1770 \
    --avoid examples/demogeneb_locus.fa \
    --variants examples/strain_variants.vcf --strain TU \
    --preset genotyping-fluorescent \
    --tails fluorescent \
    --order-out oligos.tsv \
    --idt-plate-out idt_plate.tsv \
    --crispresso-out crispresso.tsv
```

**There is no cut site here, by design.** `--target` is the region to interrogate — the exon you disrupted, or the span you edited — and the amplicon must cover it while no primer sits inside it. A predicted cut coordinate is not where the lesion is: NHEJ routinely gives deletions of tens to hundreds of bases, and an F0 mosaic carries a spectrum of them at once.

`--tails fluorescent` emits the **three** oligos the Varshney fluorescent-PCR system actually needs — an M13F-tailed forward, a pig-tailed reverse, and one labelled M13F primer listed once for the whole sheet. For NGS amplicon pipelines, use `--tails illumina-nextera` or `--tails nanopore-barcoding`.

### Point mutations: CAPS, dCAPS, or enzyme-free Tetra-Primer ARMS-PCR

```bash
# Checks 0-mismatch natural CAPS/RFLP sites first, then dCAPS (with base-editor bystander checks)
danioprime dcaps --template examples/demogenea_locus.fa \
                 --variant 1768 --variant-base C \
                 --min-product-size 150 --max-product-size 450

# Single-tube 4-primer Tetra-Primer ARMS-PCR (zero restriction enzymes!)
danioprime arms  --template examples/demogenea_locus.fa \
                 --variant 1768 --variant-base C --max-product-size 600
```

### Ohnolog-proof HCR v3.0 & riboprobes

```bash
# HCR v3.0 split-initiator probes (B1-B5, Choi et al. 2018) with IDT oPool export
danioprime hcr --template examples/demogenea_transcript.fa \
               --avoid examples/demogeneb_transcript.fa \
               --amplifier B1 --max-probes 20 --opool-out demogenea_B1_opool.tsv

# Classical riboprobe template checked for whole-amplicon cross-hybridisation
danioprime insitu --template examples/demogenea_transcript.fa \
                  --avoid examples/demogeneb_transcript.fa \
                  --scheme riboprobe-dual-t7-sp6
```

### RT-qPCR, Multiplex CRISPR-STAT, and Primer Check

```bash
danioprime qpcr --transcript examples/demogenea_transcript.fa \
                --gtf examples/demogenea.gtf --transcript-id demogenea \
                --avoid examples/demogeneb_transcript.fa --require-junction-spanning

danioprime multiplex --template my_loci.fa --scheme fluorescent --idt-plate-out mux_plate.tsv

danioprime check --primers "F=CGCTACCGACTCAAGTAAAG,R=CTATCTGTATGCCGCGATG" \
                 --avoid examples/demogeneb_locus.fa
```

---

## Hosting: GitHub Pages (Static) OR Cloud Run / Self-Host

`danioprime` ships a **100% standalone** web workbench that runs identically in two modes with zero external runtime dependencies:

### 1. GitHub Pages (Static — Pyodide WebAssembly Worker)

<https://thevarshneylab.github.io/danioprime/> serves `docs/` directly from GitHub Pages. It boots the exact Python wheel inside an off-main-thread **Pyodide Web Worker** (`web/worker.js`) so the UI never freezes and supports instant cancellation:

- **Nothing you paste leaves your machine** during primer design (optional live genome fetch queries NCBI/UCSC/Ensembl only when you click Fetch).
- Built from `web/` into `docs/` via `python web/check_wheel.py --fix && python web/build_site.py`.

### 2. Cloud Run or Self-Hosted (`danioprime serve` / `Dockerfile`)

Run the same workbench backed by native CPython (instant boot, no 12 MB WASM download, server-side `GRCz12tu`/`GRCz13ab` dual-strain fetch):

```bash
# Local or lab server
danioprime serve --host 0.0.0.0 --port 8080

# Container / Google Cloud Run
docker build -t danioprime .
docker run -p 8080:8080 danioprime
```

The frontend automatically probes `./api/health` on load: if the native server responds, it uses `/api/run` and `/api/fetch`; otherwise it automatically falls back to the Pyodide WebAssembly worker.

---

## Python API

```python
from danioprime import DesignParams, DesignRequest, ParalogPanel, read_single_fasta, run_design

result = run_design(DesignRequest(
    template=read_single_fasta("demogenea_locus.fa"),
    params=DesignParams().replace(min_product_size=200, max_product_size=600),
    panel=ParalogPanel.from_fasta("demogeneb_locus.fa"),
    name="demogenea",
))

for pair in result.pairs:
    print(pair.name, pair.product_size, pair.forward.seq, pair.reverse.seq)
    print("  why this rank:", pair.penalty_terms)
```

---

## Specificity at genome scale

The built-in scanners are exact and dependency-free for panels up to a few megabases. For whole-genome screening (~1.45 Gb `GRCz12tu`), pass `--blast-db` or `--bowtie2-index` directly to `design`, `genotype`, `qpcr`, `junction`, or `insitu`:

```bash
makeblastdb -in GRCz12tu.fa -dbtype nucl -out GRCz12tu
danioprime genotype --template myo7aa_tu.fa --target 591-767 \
    --blast-db GRCz12tu --variant-chrom chr18 --template-offset 3405000 --threads 4
```

Both `blastn` (Primer-BLAST short-query parameters) and `bowtie2` act purely as **candidate site finders**, re-judged with the same 3′-extension priming rules and excluding on-target self-hits.

---

## What this tool does not do

Being clear about the edges:

- **Ohnolog pairing is your call.** `guess_ohnolog_symbol` infers `kcnh6a` → `kcnh6b` from the ZFIN suffix convention, not an orthology assertion. Confirm against ZFIN/Alliance/Ensembl and supply the sequence with `--avoid`.
- **The thermodynamic model is two-state nearest-neighbour**, not a partition function. Mismatched-duplex Tm is a fast estimate adequate for ranking cross-reactivity and dCAPS/ARMS primers.
- **No genomic coordinate liftOver.** `migrate` audits legacy primers directly against the new assembly sequence (which is strictly safer than coordinate liftOver), and variant sources refuse cross-assembly coordinates unless `--allow-assembly-mismatch` is passed.
- **Multiplex scope.** `multiplex` optimises practical 2–6 locus single-tube CRISPR-STAT panels (up to 8); it is not a 100-plex amplicon library solver.
- **Not validated against wet-lab outcomes at scale.** Algorithms are verified by automated unit, property, and Pyodide smoke tests, but systematic wet-lab success-rate benchmarking has not yet been performed.

---

## Reproducibility

The default `builtin` thermodynamic backend is pure Python with zero required dependencies, producing byte-for-byte reproducible designs across platforms. Switch to `--thermo-backend primer3` when you need numbers matching libprimer3 directly.

---

## Repository layout

```
src/danioprime/      the pure-Python package (zero runtime dependencies)
  thermo/            nearest-neighbour model, structure, builtin & primer3 backends
  design/            spatial candidate enumeration, pairing, scoring, shared pipeline
  specificity/       priming rules, scanners, ohnolog panels, blastn/bowtie2 aligners
  assays/            genotyping, qPCR, CAPS/dCAPS, ARMS, insitu, HCR v3.0, multiplex, migrate, tails
  genome/            Ensembl, UCSC/GenArk (GRCz12tu/GRCz13ab), NCBI Datasets fetchers
  annotation/        GTF/GFF3 transcripts
  variants/          VCF/BED masking, remote BGZF/tabix, Dual-Strain TU x AB proofing
  report/            text, TSV, JSON, BED, IDT 96-well plate, CRISPResso2 writers
  webapp.py          single JSON contract shared by Pyodide & HTTP server
  server.py          standalone zero-dependency Cloud Run / self-host HTTP server
Dockerfile           container image for Cloud Run / Docker self-hosting
web/index.html       self-contained workbench UI (SVG locus map + virtual gel/capillary)
web/worker.js        off-main-thread Pyodide WebAssembly worker
web/build_site.py    assembles docs/ for GitHub Pages ; --check verifies in CI
web/check_wheel.py   verifies the committed wheel matches src/
web/smoke.mjs        runs all 12 web modes under real Pyodide
docs/                GitHub Pages build output + algorithm & zebrafish notes
examples/            real myo7aa locus + synthetic ohnolog/VCF/knock-in demos
```

## Documentation

- [`docs/algorithm.md`](docs/algorithm.md) — thermodynamics, priming rules, scanning guarantees, penalty model
- [`docs/zebrafish-notes.md`](docs/zebrafish-notes.md) — ohnologs, strain variation, `GRCz12tu`/`GRCz13ab`, presets
- [`examples/DATA.md`](examples/DATA.md) — example dataset provenance and regeneration
- [`web/`](web/) — static site build and Pyodide verification scripts

## Citation

If this is useful in published work, cite the repository and the underlying methods it builds on: SantaLucia & Hicks (2004) for thermodynamics, Neff et al. (1998) for dCAPS, Ye et al. (2001) for Tetra-Primer ARMS-PCR, Brownstein et al. (1996) for pig-tail, Varshney et al. (2015) / Carrington et al. (2015) for fluorescent-PCR / CRISPR-STAT genotyping, and Choi et al. (2018) for HCR v3.0 split-initiator probes.

## Licence

MIT — see [`LICENSE`](LICENSE).
