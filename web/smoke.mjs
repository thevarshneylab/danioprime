/**
 * Run every danioprime web mode under Pyodide — the same CPython-on-WebAssembly
 * runtime the browser page uses.
 *
 * This is the only check that the shipped `index.html` can actually execute the
 * committed wheel. Everything else tests the Python under native CPython, which
 * is not the same interpreter build and not the same Python version.
 *
 * Usage, from the repository root:
 *
 *   npm install pyodide@$(node web/pyodide_version.mjs)
 *   node web/smoke.mjs
 *
 * Options via environment:
 *   PYODIDE_INDEX  path or URL to the Pyodide distribution
 *                  (default: ./node_modules/pyodide/)
 *   DANIOPRIME_WHEEL  wheel to load (default: the one in docs/)
 */

import { readFileSync, readdirSync } from "node:fs";
import { basename, join, resolve } from "node:path";
import { pathToFileURL, fileURLToPath } from "node:url";

// fileURLToPath, not URL.pathname: the latter yields "/C:/..." on Windows.
const ROOT = fileURLToPath(new URL("..", import.meta.url));
const INDEX_URL = process.env.PYODIDE_INDEX || "./node_modules/pyodide/";
const EXAMPLES = join(ROOT, "examples");

function findWheel() {
  if (process.env.DANIOPRIME_WHEEL) return process.env.DANIOPRIME_WHEEL;
  const docs = join(ROOT, "docs");
  const hit = readdirSync(docs).find((f) => /^danioprime-.*-py3-none-any\.whl$/.test(f));
  if (!hit) throw new Error("no danioprime wheel in docs/; run python web/build_site.py");
  return join(docs, hit);
}

const read = (name) => readFileSync(join(EXAMPLES, name), "utf8");

const CASES = [
  {
    name: "genotype",
    payload: () => ({
      mode: "genotype", preset: "genotyping-gel", overrides: { max_pairs: "2" },
      template: read("demogenea_locus.fa"), avoid: read("demogeneb_locus.fa"),
      targets: "1700-1800", tails: "fluorescent",
    }),
    expect: (r) => {
      if (!r.pairs.length) return "no pairs";
      if (!r.pairs.every((p) => p.specific)) return "a reported pair cross-amplifies the panel";
      if (!r.order_sheet?.includes("M13F_universal")) return "fluorescent tails produced no companion oligo";
      if (!r.tables.some((t) => /allele sizes/i.test(t.title))) return "no allele-size table";
      return null;
    },
  },
  {
    name: "qpcr",
    payload: () => ({
      mode: "qpcr", preset: "qpcr", overrides: {},
      template: read("demogenea_transcript.fa"), avoid: read("demogeneb_transcript.fa"),
      junctions: [210, 540], require_junction_spanning: true, junction_flank: "60",
    }),
    expect: (r) => {
      if (!r.pairs.length) return "no pairs";
      if (!r.pairs.some((p) => p.spans_junction != null)) return "no junction-spanning primer";
      if (!r.tables.some((t) => /protection/i.test(t.title))) return "no gDNA protection table";
      return null;
    },
  },
  {
    name: "dcaps",
    payload: () => ({
      mode: "dcaps", preset: "genotyping-gel",
      overrides: { min_product_size: "150", max_product_size: "450" },
      template: read("demogenea_locus.fa"), variant_position: "1768", variant_base: "C",
      cut_allele: "variant", max_introduced_mismatches: "2",
    }),
    expect: (r) => (r.tables?.[0]?.rows?.length ? null : "no dCAPS assays"),
  },
  {
    name: "insitu",
    payload: () => ({
      mode: "insitu", preset: "insitu-probe",
      overrides: { min_product_size: "400", opt_product_size: "500",
                   max_product_size: "700", max_pairs: "2" },
      template: read("demogenea_transcript.fa"), avoid: read("demogeneb_transcript.fa"),
      scheme: "riboprobe-dual-t7-sp6",
    }),
    expect: (r) => {
      if (!r.pairs.length) return "no probe templates";
      // Dual promoters: different RNA polymerase sites at each end. Rows carry
      // the tail in lower case, which is how the page draws it.
      if (!r.pairs[0].forward.startsWith("atttaggtgacactatagaa")) return "no SP6 on the forward primer";
      if (!r.pairs[0].reverse.startsWith("taatacgactcactataggg")) return "no T7 on the reverse primer";
      if (r.pairs[0].forward_tail !== "SP6" || !/^#[0-9a-f]{6}$/.test(r.pairs[0].forward_tail_light)) {
        return "the page is not given a tail name and colour to draw with";
      }
      // The example ohnologs are ~94% identical in exons, so a probe over them
      // must be flagged even though the primers themselves discriminate.
      const tbl = r.tables.find((t) => /cross-hybrid/i.test(t.title));
      if (!tbl) return "no cross-hybridisation table";
      if (!tbl.rows.some((row) => row[1] === "YES"))
        return "failed to flag a probe that overlaps the conserved ohnolog block";
      return null;
    },
  },
  {
    name: "arms",
    payload: () => ({
      mode: "arms", preset: "genotyping-gel",
      overrides: { max_product_size: "600" },
      template: read("demogenea_locus.fa"), variant_position: "1768", variant_base: "C",
    }),
    expect: (r) => {
      if (!r.tables?.[0]?.rows?.length) return "no Tetra-Primer ARMS assays";
      if (!r.extra?.digest_preview?.het_bands?.length) return "no ARMS gel preview bands";
      return null;
    },
  },
  {
    name: "hcr",
    payload: () => ({
      mode: "hcr", amplifier: "B1", max_probes: "10",
      template: read("demogenea_transcript.fa"), avoid: read("demogeneb_transcript.fa"),
    }),
    expect: (r) => {
      if (!r.tables?.[0]?.rows?.length) return "no HCR v3.0 probe pairs";
      if (!r.order_sheet?.includes("Pool name")) return "no IDT oPool export";
      return null;
    },
  },
  {
    name: "junction",
    payload: () => ({
      mode: "junction", preset: "genotyping-gel", overrides: { max_pairs: "2" },
      template: read("demogenea_locus.fa"), cassette: read("reporter_cassette.fa"),
      insert_at: "1768", genomic_flank: "500", cassette_depth: "400", homology_arm: "50",
    }),
    expect: (r) => {
      if (!r.pairs.length) return "no knock-in junction pairs";
      if (!r.tables.some((t) => /junction/i.test(t.title))) return "no junction summary table";
      return null;
    },
  },
  {
    name: "multiplex",
    payload: () => ({
      mode: "multiplex", preset: "genotyping-fluorescent", tails: "fluorescent",
      template: read("myo7aa_locus.fa") + "\n" + read("demogenea_locus.fa"),
      min_size: "100", max_size: "420", min_peak_gap: "40",
    }),
    expect: (r) => {
      if (r.pairs.length < 2) return "multiplex did not return pairs for both loci";
      if (!r.order_sheet?.includes("M13F_universal")) return "missing shared fluorescent companion";
      return null;
    },
  },
  {
    name: "migrate",
    payload: () => ({
      mode: "migrate", preset: "default",
      template: read("demogenea_locus.fa"),
      primers: "legacy_good\tGTGGCTCATAACCTGTGATAG\tCTATCTGTATGCCGCGATG\nlegacy_dead\tACGTACGTACGTACGTACGT\tTGCATGCATGCATGCATGCA",
      redesign_failed: true,
    }),
    expect: (r) => {
      const tbl = r.tables?.[0];
      if (!tbl || tbl.rows.length !== 2) return "expected 2 audited legacy pairs";
      if (!tbl.rows.some((row) => row[1] === "FAIL")) return "failed to mark broken primer pair as FAIL";
      return null;
    },
  },
  {
    name: "batch",
    payload: () => ({
      mode: "batch", preset: "genotyping-gel", tails: "none", pairs_per_locus: "1",
      template: read("myo7aa_locus.fa") + "\n" + read("demogenea_locus.fa"),
    }),
    expect: (r) => {
      if (r.pairs.length < 2) return "batch did not design pairs across loci";
      if (!r.idt_plate?.includes("Well Position")) return "no IDT 96-well plate export";
      return null;
    },
  },
  {
    name: "design",
    payload: () => ({
      mode: "design", preset: "default", overrides: { max_pairs: "2" },
      template: read("demogenea_locus.fa"), avoid: "", targets: "1700-1800",
      excludes: "", tails: "none",
    }),
    expect: (r) => (r.pairs.length ? null : "no pairs"),
  },
  {
    name: "check",
    payload: () => ({
      mode: "check", preset: "default", overrides: {},
      // This reverse primer sits in the block conserved with the ohnolog, so a
      // correct run must flag it as priming on the panel.
      primers: "R_conserved=CTATCTGTATGCCGCGATG",
      avoid: read("demogeneb_locus.fa"),
    }),
    expect: (r) => {
      const panel = r.tables.find((t) => /avoid-panel/.test(t.title));
      if (!panel) return "no panel table";
      if (panel.rows[0][2] !== "YES") return "failed to flag a primer that matches the ohnolog";
      return null;
    },
  },
];

// Resolve the runtime from PYODIDE_INDEX rather than by bare package name:
// a bare `import "pyodide"` resolves against this script's directory, which
// breaks whenever node_modules lives somewhere else (CI, a scratch dir).
const entry = INDEX_URL.startsWith("http")
  ? INDEX_URL + "pyodide.mjs"
  : pathToFileURL(resolve(process.cwd(), INDEX_URL, "pyodide.mjs")).href;
const { loadPyodide } = await import(entry);

const t0 = Date.now();
const py = await loadPyodide({ indexURL: INDEX_URL });
const wheel = findWheel();
py.FS.writeFile("/danioprime.whl", readFileSync(wheel));
// A wheel is a zip, so zipimport serves it straight from sys.path: a pure
// Python package with no dependencies needs no package manager at all.
py.runPython(`import sys; sys.path.insert(0, "/danioprime.whl")`);

const version = py.runPython(`import danioprime; danioprime.__version__`);
const pyver = py.runPython(`import sys; ".".join(map(str, sys.version_info[:3]))`);
console.log(`danioprime ${version} on CPython ${pyver} (WebAssembly), booted in ${((Date.now() - t0) / 1000).toFixed(1)}s`);
console.log(`wheel: ${basename(wheel)}\n`);

function call(payload) {
  py.globals.set("_payload", JSON.stringify(payload));
  return JSON.parse(
    py.runPython(`from danioprime.webapp import run_json\nrun_json(_payload)`)
  );
}

let failures = 0;
for (const c of CASES) {
  const t = Date.now();
  let result;
  try {
    result = call(c.payload());
  } catch (err) {
    console.error(`FAIL ${c.name}: the runtime raised ${err.message?.split("\n")[0]}`);
    failures++;
    continue;
  }
  const secs = ((Date.now() - t) / 1000).toFixed(1);
  if (!result.ok) {
    console.error(`FAIL ${c.name} (${secs}s): ${result.error}`);
    failures++;
    continue;
  }
  const why = c.expect(result);
  if (why) {
    console.error(`FAIL ${c.name} (${secs}s): ${why}`);
    failures++;
    continue;
  }
  const n = result.pairs.length || result.tables?.[0]?.rows?.length || 0;
  console.log(`ok   ${c.name.padEnd(9)} ${secs}s  ${n} result(s)`);
}

// An unusable input must come back as a readable message, never an exception:
// the page has no other way to tell the user what went wrong.
const bad = call({
  mode: "genotype",
  template: read("demogenea_locus.fa"),
  targets: "900000-900100",
});
if (bad.ok || !bad.error || bad.error.includes("Traceback")) {
  console.error("FAIL error path: a target outside the template did not produce a clean message");
  failures++;
} else {
  console.log(`ok   error path returns: "${bad.error.slice(0, 60)}…"`);
}

console.log(failures ? `\n${failures} failure(s)` : "\nall web modes pass under Pyodide");
process.exit(failures ? 1 : 0);
