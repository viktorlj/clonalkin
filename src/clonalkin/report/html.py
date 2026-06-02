"""Self-contained single-file HTML report (CLAUDE.md §6).

STUB — implemented in Phase 5. Renders the verdict banner, evidence summary, shared
table (sorted by ``w_v`` descending), private/germline/CHIP sections, copy-number
track, and methods + limitations + the clinical disclaimer. Output is a single file
with inline CSS/JS and inline SVG/base64 plots.
"""

from __future__ import annotations

from clonalkin.models import PairResult


def render_html(result: PairResult) -> str:
    """Return a self-contained HTML document string for ``result``."""
    raise NotImplementedError("render_html is implemented in Phase 5")
