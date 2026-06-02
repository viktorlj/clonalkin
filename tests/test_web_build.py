"""Tests for the web-demo build (CLAUDE.md §9).

We can't run a browser here, but we *can* prove the property the browser relies on:
the zipped package source mounted into Pyodide is complete and importable. (A real
end-to-end Pyodide run is in ``web/verify_pyodide.mjs``.)
"""

import importlib.util
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).parent.parent
BUILD_PY = ROOT / "web" / "build.py"


def _load_build():
    spec = importlib.util.spec_from_file_location("clonalkin_web_build", BUILD_PY)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_package_zip_is_complete_and_importable(tmp_path: Path) -> None:
    build = _load_build()
    zip_path = tmp_path / "pkg.zip"
    n = build.build_package_zip(zip_path)
    assert n > 10

    names = zipfile.ZipFile(zip_path).namelist()
    for expected in (
        "clonalkin/__init__.py",
        "clonalkin/models.py",
        "clonalkin/pipeline.py",
        "clonalkin/report/html.py",
        "clonalkin/scoring/mutations.py",
        "clonalkin/reference/frequencies.py",
    ):
        assert expected in names

    # Extract and import the browser entry points from the bundled source alone.
    extract = tmp_path / "ext"
    zipfile.ZipFile(zip_path).extractall(extract)
    code = (
        "import clonalkin.pipeline, clonalkin.report.html, "
        "clonalkin.reference.frequencies, clonalkin.classify, clonalkin.scoring.mutations; "
        "print('ok')"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        env={"PYTHONPATH": str(extract), "PATH": ""},
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert "ok" in proc.stdout


def test_full_build_emits_static_bundle() -> None:
    build = _load_build()
    dist = build.build()
    try:
        for f in ("index.html", "app.js", "molpath.css", "clonalkin_pkg.zip"):
            assert (dist / f).exists(), f
        assert (dist / "examples" / "index.json").exists()
        for ex in build.DEMO_EXAMPLES:
            assert (dist / "examples" / ex["name"] / "sample_a.maf").exists()
    finally:
        import shutil

        shutil.rmtree(dist, ignore_errors=True)
