"""Optional internal-only FastAPI backend (CLAUDE.md §9 — the ALTERNATIVE target).

The **default, recommended** deployment is the fully client-side demo in
``web/frontend`` (nothing leaves the browser). This backend exists only for an
internal / authenticated deployment. It is privacy-conscious by construction:

- **in-memory only** — uploads are parsed from ``BytesIO``; nothing is written to disk;
- **no content logging** — variant text is never logged;
- **aggressive request-size limits**;
- a prominent **"de-identified / demo data only — do not upload PHI"** banner.

Optional dependency: ``uv sync --extra web`` (FastAPI + uvicorn). Run:
``uv run uvicorn web.backend.main:app``. Do **not** expose this publicly.
"""

from __future__ import annotations

import io

from fastapi import FastAPI, HTTPException
from fastapi.responses import HTMLResponse, JSONResponse
from pydantic import BaseModel, Field

from clonalkin.io.maf import read_maf
from clonalkin.io.seg import read_seg
from clonalkin.models import AssayType, Genome, ScoringConfig
from clonalkin.pipeline import compare_samples
from clonalkin.reference.frequencies import bundled_fallback
from clonalkin.report.html import render_html

MAX_CHARS = 5_000_000  # ~5 MB per field — reject oversized requests

app = FastAPI(title="clonalkin (internal)", docs_url=None, redoc_url=None)
_FREQ = bundled_fallback()

_BANNER = """<!DOCTYPE html><html><head><meta charset="utf-8"><title>clonalkin (internal)</title>
<style>body{font-family:ui-monospace,monospace;max-width:640px;margin:3rem auto;color:#213448;}
.warn{background:#fff3e0;border:1px solid #ff9800;color:#e65100;padding:1rem;
border-radius:8px;}</style>
</head><body><h1>clonalkin — internal API</h1>
<div class="warn"><strong>De-identified / demo data only — do not upload PHI.</strong>
This endpoint is for authenticated internal use; processing is in-memory only and request
content is never logged or persisted. The public demo is fully client-side.</div>
<p>POST JSON to <code>/compare</code>:
{maf_a, maf_b, seg_a?, seg_b?, assay, genome, format?}.
Research / decision-support only — not a validated IVD.</p></body></html>"""


class CompareRequest(BaseModel):
    maf_a: str = Field(max_length=MAX_CHARS)
    maf_b: str = Field(max_length=MAX_CHARS)
    seg_a: str | None = Field(default=None, max_length=MAX_CHARS)
    seg_b: str | None = Field(default=None, max_length=MAX_CHARS)
    assay: AssayType
    genome: Genome
    format: str = "json"  # "json" or "json+html"


@app.get("/", response_class=HTMLResponse)
def index() -> str:
    return _BANNER


def _read(maf: str, seg: str | None, *, genome: Genome, assay: AssayType):
    segments = read_seg(io.BytesIO(seg.encode())) if seg and seg.strip() else []
    return read_maf(io.BytesIO(maf.encode()), genome=genome, assay=assay, segments=segments)


@app.post("/compare")
def compare(req: CompareRequest) -> JSONResponse:
    try:
        sa = _read(req.maf_a, req.seg_a, genome=req.genome, assay=req.assay)
        sb = _read(req.maf_b, req.seg_b, genome=req.genome, assay=req.assay)
        result = compare_samples(sa, sb, frequencies=_FREQ, config=ScoringConfig())
    except Exception as exc:  # surface a clean 422 without leaking variant content
        raise HTTPException(
            status_code=422, detail=f"could not process inputs: {type(exc).__name__}"
        ) from exc

    payload: dict[str, object] = {"result": result.model_dump(mode="json")}
    if req.format == "json+html":
        payload["html"] = render_html(result, segments_a=sa.segments, segments_b=sb.segments)
    return JSONResponse(payload)
