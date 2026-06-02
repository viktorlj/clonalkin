# logbook.md — clonalkin

Chronological narrative of what was done and why. Newest entries at the bottom.

---

## 2026-06-02 — Phase 0 (skeleton & test data) + Phase 1 (IO & normalisation)

**Objective.** Bootstrap the project per `CLAUDE.md` §12 phases 0–1: repo skeleton, domain models,
synthetic data generator, CLI scaffold, and the full variant I/O + normalisation layer with tests.
Stop after Phase 1 for review.

**Approach.** TDD throughout for logic-bearing code (normalisation, parsers, simulator); pydantic
models and stubs treated as scaffolding. Built in dependency order (`normalize` → `maf`/`vcf`/`seg`
→ `simulate` → `cli`), which interleaves the two phases naturally since `simulate` depends on the
writers and `normalize`.

**What was built.**

- **Project setup.** `uv init --package` (src layout). `pyproject.toml`: runtime deps
  `numpy, polars, pydantic>=2, typer`; dev `ruff, pyright, pytest, hypothesis`. Configured ruff
  (E/F/I/UP/B/C4/SIM/RUF, line-length 100), pyright (standard mode), pytest (`filterwarnings=error`).
  Console entrypoint `clonalkin = clonalkin.cli:app`. README with the §1 not-IVD disclaimer.
  `.pre-commit-config.yaml` (ruff + hygiene + large-file guard) and a GitHub Actions CI workflow
  (uv sync → ruff → ruff format --check → pyright → pytest). `.gitignore` extended to block large
  genomic data / built reference parquets / caches.
- **`models.py`.** Pydantic v2 containers: `Genome`, `AssayType`, `VariantOrigin`, `Verdict`,
  `ConcordanceLevel` (all `StrEnum`); `Variant` (canonical coords + key + annotation + depth +
  `pop_af` + origin/hotspot/clinsig, with `effective_vaf` and origin-flag properties); `CopySegment`;
  `SampleVariants`; `ScoringConfig` (all §2/§3 tunables with sane, report-only defaults);
  `EvidenceRow`, `CopyNumberMetrics`, `Provenance`, `PairResult`.
- **`io/normalize.py`.** Anchor-free parsimony trimming → canonical key. (Details + the
  left-alignment caveat in `findings.md`.)
- **`io/maf.py`, `io/vcf.py`, `io/seg.py`.** polars for MAF/SEG (tabular), stdlib line-parsing for
  VCF (`##` headers + per-sample FORMAT aren't rectangular). MAF/VCF indel coordinate conventions
  reconciled so a deletion called in either format collapses to one key. Multiallelic VCF split per
  ALT; SnpEff `ANN` + VEP `CSQ` annotation parsing; AD/DP → depth/VAF. Round-trip writers for all
  three formats.
- **`simulate.py`.** `simulate_pair` (related/independent + injected germline/pathogenic/hotspot
  confounders, deterministic) and `write_pair` (MAF/VCF + SEG + `truth.json`). Generative model
  documented in `findings.md`.
- **`cli.py`.** typer app: `simulate` fully wired; `compare`, `batch`, `make-reference` scaffolded
  with the documented option surface and a clear `NotImplementedError`. `--version`, `--help`.
- **Stubs.** `classify.py`, `reference/{frequencies,build}.py`, `scoring/{mutations,copynumber,
  combine}.py`, `report/{html,pdf}.py` — typed signatures + docstrings + `NotImplementedError`.
- **Examples & fixtures.** `data/examples/{related,independent,low_power,germline_confounded}` and
  `tests/data/related_small`, the latter guarded by `test_fixtures.py`.

**Results.** 51 tests pass; `ruff check` clean; `ruff format --check` clean; `pyright` 0 errors.
Test coverage spans: normalisation (incl. hypothesis property test, scoped to the
representation-invariant regime), MAF/VCF/SEG parse + round-trip + cross-format indel matching,
simulator invariants (trunk sharing, independent disjointness, shared confounders, determinism,
disk round-trip), CLI smoke, and fixture/truth consistency.

**Interpretation.** The matching foundation is sound for the realistic uniform-calling case; the
honest limitation (no reference-FASTA left-alignment for repeat-context indels) is documented and
test-scoped rather than papered over. The simulator gives controlled ground truth with the two key
confounders (shared germline, shared hotspots) baked in, so Phase 3 can prove they don't flip an
independent pair.

**Next steps.** Await review. Then Phase 2: `classify` (germline/somatic/CHIP/hotspot) + `f_v`
frequency lookup + `make-reference` + bundled fallback table (must recognise the simulator's
`_PATHOGENIC`/`_HOTSPOTS` loci end-to-end). Also: verify polars-under-Pyodide before the web phase.
