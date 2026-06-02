"""Optional PDF rendering of the HTML report (CLAUDE.md §6, §10).

CLI-only and side-effecting — intentionally outside the pure Pyodide core. weasyprint
is an optional dependency, imported lazily; if it is not installed we raise a clear,
actionable error rather than failing obscurely.
"""

from __future__ import annotations

from pathlib import Path


def render_pdf(html: str, out: str | Path) -> None:
    """Render an HTML document string to a PDF at ``out`` (requires weasyprint)."""
    try:
        from weasyprint import HTML  # type: ignore[import-untyped]
    except ImportError as exc:  # pragma: no cover - exercised only without weasyprint
        raise RuntimeError(
            "PDF output requires the optional 'weasyprint' package "
            "(`uv add weasyprint`). Use --format html,json to skip PDF."
        ) from exc
    HTML(string=html).write_pdf(str(out))
