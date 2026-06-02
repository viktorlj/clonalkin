/* clonalkin web demo — runs the same Python core in the browser via Pyodide.
 *
 * Privacy: all parsing and scoring happens client-side in Pyodide. The only network
 * traffic is fetching Pyodide + its numpy/polars/pydantic wheels (code, not data) from
 * the CDN, and the bundled synthetic example files. Pasted data never leaves the page.
 */

const PYODIDE_VERSION = "0.27.2";
const PYODIDE_URL = `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`;

// Python glue: mount the package, then expose run_report(maf_a, maf_b, seg_a, seg_b, assay, genome).
const PY_GLUE = `
import sys
sys.path.insert(0, "/home/pyodide")
from pathlib import Path
from clonalkin.models import Genome, AssayType, ScoringConfig
from clonalkin.pipeline import read_sample, compare_samples
from clonalkin.reference.frequencies import bundled_fallback
from clonalkin.report.html import render_html

_FREQ = bundled_fallback()
_WORK = Path("/work"); _WORK.mkdir(exist_ok=True)

def _write(name, text):
    if not text or not text.strip():
        return None
    p = _WORK / name
    p.write_text(text)
    return str(p)

def run_report(maf_a, maf_b, seg_a, seg_b, assay, genome):
    g, a = Genome(genome), AssayType(assay)
    sa = read_sample(_write("a.maf", maf_a), genome=g, assay=a, seg=_write("a.seg", seg_a))
    sb = read_sample(_write("b.maf", maf_b), genome=g, assay=a, seg=_write("b.seg", seg_b))
    res = compare_samples(sa, sb, frequencies=_FREQ, config=ScoringConfig())
    return render_html(res, segments_a=sa.segments, segments_b=sb.segments)
`;

const $ = (id) => document.getElementById(id);
const setStatus = (msg) => { $("status").textContent = msg; };

let pyodide = null;
let examples = [];

async function fetchText(url) {
  const r = await fetch(url);
  if (!r.ok) throw new Error(`fetch ${url}: ${r.status}`);
  return r.text();
}

async function init() {
  try {
    setStatus("Loading Pyodide runtime…");
    pyodide = await loadPyodide({ indexURL: PYODIDE_URL });
    setStatus("Loading numpy, polars, pydantic…");
    await pyodide.loadPackage(["numpy", "polars", "pydantic"]);
    setStatus("Mounting clonalkin core…");
    const zip = await (await fetch("clonalkin_pkg.zip")).arrayBuffer();
    pyodide.unpackArchive(new Uint8Array(zip), "zip");
    pyodide.runPython(PY_GLUE);

    examples = JSON.parse(await fetchText("examples/index.json"));
    const sel = $("example");
    for (const ex of examples) {
      const opt = document.createElement("option");
      opt.value = ex.name;
      opt.textContent = ex.label;
      sel.appendChild(opt);
    }
    $("run-example").disabled = false;
    $("run-paste").disabled = false;
    setStatus("Ready — pick an example or paste MAF data, then Run analysis.");
  } catch (e) {
    setStatus(`Failed to initialise: ${e}`);
    throw e;
  }
}

function showReport(html) {
  $("report").srcdoc = html;
  $("report-panel").classList.remove("mp-hidden");
  $("report-panel").scrollIntoView({ behavior: "smooth" });
}

async function runExample() {
  const ex = examples.find((e) => e.name === $("example").value) || examples[0];
  setStatus(`Analysing “${ex.label}”…`);
  $("run-example").disabled = true;
  try {
    const base = `examples/${ex.name}`;
    const [mafA, mafB, segA, segB] = await Promise.all([
      fetchText(`${base}/sample_a.maf`),
      fetchText(`${base}/sample_b.maf`),
      fetchText(`${base}/sample_a.seg`),
      fetchText(`${base}/sample_b.seg`),
    ]);
    const html = pyodide.globals.get("run_report")(mafA, mafB, segA, segB, ex.assay, ex.genome);
    showReport(html);
    setStatus(`Done — “${ex.label}”.`);
  } catch (e) {
    setStatus(`Error: ${e}`);
  } finally {
    $("run-example").disabled = false;
  }
}

function runPaste() {
  const mafA = $("maf-a").value;
  const mafB = $("maf-b").value;
  if (!mafA.trim() || !mafB.trim()) {
    setStatus("Paste a MAF into both Tumour A and Tumour B.");
    return;
  }
  setStatus("Analysing pasted data (in-browser)…");
  $("run-paste").disabled = true;
  try {
    const html = pyodide.globals.get("run_report")(
      mafA, mafB, "", "", $("assay").value, $("genome").value,
    );
    showReport(html);
    setStatus("Done — pasted pair.");
  } catch (e) {
    setStatus(`Error: ${e}`);
  } finally {
    $("run-paste").disabled = false;
  }
}

function wireTabs() {
  const tabEx = $("tab-example");
  const tabPaste = $("tab-paste");
  tabEx.addEventListener("click", () => {
    tabEx.classList.add("active"); tabPaste.classList.remove("active");
    $("panel-example").classList.remove("mp-hidden");
    $("panel-paste").classList.add("mp-hidden");
  });
  tabPaste.addEventListener("click", () => {
    tabPaste.classList.add("active"); tabEx.classList.remove("active");
    $("panel-paste").classList.remove("mp-hidden");
    $("panel-example").classList.add("mp-hidden");
  });
}

wireTabs();
$("run-example").addEventListener("click", runExample);
$("run-paste").addEventListener("click", runPaste);
init();
