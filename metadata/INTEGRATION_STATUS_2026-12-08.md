# Research-baseline integration and provenance note

Date: 2026-12-08. This note records the owner's requested integration of the research baseline for CI continuity. It does not certify completion of the research or an independent physical validation.

## Integration scope

- Research PR #1 head before integration: `722d75b4f9f439b59ad82df2bb8aed5e75989ff8`.
- Main baseline incorporated when resolving the README conflict: `d6ec6beb20343439eb473f81bea2afd21731a3a6`.
- The README combines the research-branch status and conventions with the main-branch shared-standards entry. Scientific source files, archived outputs, and historical provenance were not rewritten for this conflict resolution.
- `metadata/research-status.yaml`, `docs/draft-pr.md`, and similar records describe earlier states of the project and PR; their historical `open-draft` wording must not be interpreted as the current GitHub PR state.

## Validation boundary

- On Windows, CPython 3.13.15 with pytest 9.1.1, SymPy 1.14.0, and mpmath 1.3.0, the source-head `tests/` suite passed 11 tests.
- The additional `docs/theory/` tests passed 44 tests and 30 subtests with NumPy 2.3.5, SciPy 1.17.0, and `PYTHONUTF8=1`. Without UTF-8 mode, four benchmark-input tests errored on Windows because an input file was decoded using the default GBK locale.
- These software checks do not complete the DRalgo runtime comparison, the full temporal-sector 1PI audit, or other pending physics checks. No full parameter scan, bounce/percolation study, gravitational-wave spectrum, or collider re-projection is claimed.

## Historical integrity records

- `metadata/SHA256SUMS` is retained unchanged as a historical snapshot last committed at `f365f6021e5a469c189aaf834ad7acf419dc6ab6`. All 39 entries match files at that commit.
- At the research head above, two files named by that historical snapshot had later changes: `docs/theory/dralgo-cross-check.md` and `docs/theory/temporal-factor-two-audit.md`. The README is also changed by this integration. Do not treat the historical file as a complete checksum manifest for the integrated tree.
- The ten individual `docs/theory/*/SHA256SUMS.txt` files were checked against the research head; all 69 recorded entries matched. These integrity checks do not independently establish the scientific claims.
