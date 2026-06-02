"""Assemble the static client-side web demo into ``web/frontend/dist/``.

The demo runs the *same* clonalkin core in the browser via Pyodide (verified: see
``web/verify_pyodide.mjs``). Pyodide ships numpy + polars + pydantic wasm wheels, so
we mount the package **source** (a zip) rather than installing the wheel — this
avoids micropip re-resolving our strict version pins against Pyodide's package set.

Run before deploying:  ``uv run python web/build.py``
Output (``web/frontend/dist/``) is a fully static bundle for Cloudflare Pages:
nothing is uploaded, logged, or persisted; only synthetic example pairs are shipped.
"""

from __future__ import annotations

import json
import shutil
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src" / "clonalkin"
FRONT = ROOT / "web" / "frontend"
DIST = FRONT / "dist"
EXAMPLES = ROOT / "data" / "examples"

# Demo examples and how they were generated (assay/genome the app must pass in).
DEMO_EXAMPLES = [
    {
        "name": "related",
        "label": "Metastasis / recurrence (clonally related)",
        "assay": "tumor-normal",
        "genome": "grch38",
    },
    {
        "name": "independent",
        "label": "Two independent primaries",
        "assay": "tumor-only",
        "genome": "grch38",
    },
    {
        "name": "low_power",
        "label": "Insufficient power (tiny panel)",
        "assay": "tumor-only",
        "genome": "grch37",
    },
    {
        "name": "germline_confounded",
        "label": "Shared germline + hotspots (confounded)",
        "assay": "tumor-only",
        "genome": "grch38",
    },
]
_EXAMPLE_FILES = ("sample_a.maf", "sample_b.maf", "sample_a.seg", "sample_b.seg", "truth.json")
_STATIC_FILES = ("index.html", "app.js", "molpath.css")


def build_package_zip(dest: Path) -> int:
    """Zip the clonalkin package source (arcname ``clonalkin/...``). Returns file count."""
    n = 0
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as z:
        for path in sorted(SRC.rglob("*.py")):
            if "__pycache__" in path.parts:
                continue
            z.write(path, path.relative_to(SRC.parent))
            n += 1
    return n


def build() -> Path:
    if DIST.exists():
        shutil.rmtree(DIST)
    DIST.mkdir(parents=True)

    for f in _STATIC_FILES:
        shutil.copy(FRONT / f, DIST / f)

    n = build_package_zip(DIST / "clonalkin_pkg.zip")

    ex_root = DIST / "examples"
    for ex in DEMO_EXAMPLES:
        src = EXAMPLES / ex["name"]
        out = ex_root / ex["name"]
        out.mkdir(parents=True, exist_ok=True)
        for f in _EXAMPLE_FILES:
            shutil.copy(src / f, out / f)
    (ex_root / "index.json").write_text(json.dumps(DEMO_EXAMPLES, indent=2))

    print(f"built {DIST} — {n} package modules, {len(DEMO_EXAMPLES)} example pairs")
    return DIST


if __name__ == "__main__":
    build()
