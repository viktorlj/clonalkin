# clonalkin web demo (Phase 7 — planned)

Privacy-first, client-side demo (Pyodide running the same `clonalkin` core). Nothing is uploaded,
logged, or persisted; only synthetic example pairs are shipped (see `../../data/examples/`).

## Design

`molpath.css` is vendored from the canonical source `molpath-design/molpath.css` in the molpath
monorepo (manual sync — re-copy when the design system changes). App-specific styles will layer on
top in `app.css`, consistent with the other molpath.tools apps. The served demo links
`molpath.css` + JetBrains Mono (Google Fonts); the CLI report inlines an equivalent token subset and
fetches nothing.
