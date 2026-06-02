/* End-to-end verification that the built web bundle runs the clonalkin core in Pyodide.
 *
 * Usage (after `uv run python web/build.py` and `npm i pyodide@0.27.2`):
 *   node web/verify_pyodide.mjs
 *
 * Loads the same packages the browser does, mounts dist/clonalkin_pkg.zip, runs every
 * bundled example through the real pipeline, and checks the verdicts. This is the
 * reproducible proof behind the Phase-7 claim that the demo works.
 */
import { loadPyodide } from "pyodide";
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { dirname, join } from "node:path";

const DIST = join(dirname(fileURLToPath(import.meta.url)), "frontend", "dist");
const EXPECTED = {
  related: "related",
  independent: "independent",
  low_power: "indeterminate",
  germline_confounded: "indeterminate",
};

const py = await loadPyodide();
await py.loadPackage(["numpy", "polars", "pydantic"]);
py.unpackArchive(new Uint8Array(readFileSync(join(DIST, "clonalkin_pkg.zip"))), "zip");
py.runPython(readFileSync(join(DIST, "app.js"), "utf8")
  .split("const PY_GLUE = `")[1].split("`;")[0]);  // reuse the exact glue from app.js

const examples = JSON.parse(readFileSync(join(DIST, "examples", "index.json"), "utf8"));
const runReport = py.globals.get("run_report");
let failures = 0;
for (const ex of examples) {
  const b = join(DIST, "examples", ex.name);
  const read = (f) => readFileSync(join(b, f), "utf8");
  const html = runReport(read("sample_a.maf"), read("sample_b.maf"),
    read("sample_a.seg"), read("sample_b.seg"), ex.assay, ex.genome);
  const verdict = /Supports clonal relationship|Supports independent primaries|Indeterminate/
    .exec(html)?.[0] ?? "??";
  const want = EXPECTED[ex.name];
  const ok = html.toLowerCase().includes(want);
  console.log(`${ok ? "OK  " : "FAIL"} ${ex.name}: "${verdict}" (${html.length} bytes)`);
  if (!ok) failures++;
}
process.exit(failures ? 1 : 0);
