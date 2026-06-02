"""Optional PDF rendering of the HTML report (CLAUDE.md §6, §10).

STUB — implemented in Phase 5. Renders ``report.html`` to PDF (weasyprint or
headless print). This module is intentionally OUTSIDE the pure Pyodide core: PDF
rendering is a CLI-only, side-effecting concern.
"""

from __future__ import annotations

from pathlib import Path


def render_pdf(html: str, out: str | Path) -> None:
    """Render an HTML document string to a PDF file at ``out``."""
    raise NotImplementedError("render_pdf is implemented in Phase 5")
