# clonalkin web

Two targets, per `CLAUDE.md` §9. The **default** is the fully client-side demo; the FastAPI backend
is an optional internal-only alternative.

## `frontend/` — client-side demo (default, privacy-first)

The **same** clonalkin Python core runs in the browser via [Pyodide](https://pyodide.org). All
parsing and scoring happen client-side: nothing is uploaded, logged, or persisted. Only synthetic
example pairs are shipped. The only network traffic is fetching Pyodide + its numpy/polars/pydantic
wheels (code, not data) from the CDN.

**Why source-mount, not pip-install:** Pyodide 0.27 ships wasm wheels for numpy, polars *and*
pydantic (verified). We `loadPackage` those and mount the package **source** (a zip) rather than
`micropip`-installing our wheel — that avoids micropip re-resolving our strict version pins against
Pyodide's (older) package versions.

```bash
uv run python web/build.py          # assemble web/frontend/dist/
cd web/frontend/dist && python -m http.server 8000   # open http://localhost:8000
```

Deploy `web/frontend/dist/` as a static bundle (e.g. Cloudflare Pages; build command
`uv run python web/build.py`, output dir `web/frontend/dist`).

### End-to-end verification

`web/verify_pyodide.mjs` runs every bundled example through the real core inside Pyodide (in Node)
and checks the verdicts — the reproducible proof that the demo works:

```bash
uv run python web/build.py
cd web && npm install pyodide@0.27.2 && node verify_pyodide.mjs
```

### Design

`frontend/molpath.css` is vendored from `molpath-design/molpath.css` (manual sync — re-copy when the
design system changes). The served demo links `molpath.css` + JetBrains Mono like the other
molpath.tools apps; the CLI report inlines an equivalent token subset and fetches nothing.

## `backend/` — optional internal-only API

`backend/main.py` is a FastAPI app for an internal / authenticated deployment **only** — never
expose it publicly. It is in-memory only (uploads parsed from `BytesIO`, nothing written to disk),
never logs variant content, enforces request-size limits, and shows a "de-identified / demo data
only — do not upload PHI" banner.

```bash
uv sync --extra web
uv run uvicorn web.backend.main:app    # internal use only
```
