# Analysis source inventory — Stage 2

The recovered scripts are organized by upstream module and figure role. Files retrieved from the project Library through text extraction are reconstructed from contiguous line ranges and have normalized line endings; their recovered-text SHA256 is recorded separately from any historical raw-source SHA256 listed in the source registry. Do not treat those two hashes as interchangeable.

Historical/analysis source scripts are kept separate from renderer scripts and audit-only utilities. Candidate versions, superseded renderers, stale-input renderers, and panel-export-only scripts remain labelled in `docs/UPSTREAM_SCRIPT_RECOVERY_STAGE2.csv`.

No biological/statistical analyses were rerun during Stage 2. No source script was modified for path refactoring. Public release remains closed.

## M1 R1M1 unadjusted patient-level bootstrap

`analysis/bulk/M1_patient_level_stratified_bootstrap.py` is the exact executed source recovered in Stage 16.2. It is a historical executed source, not a new reconstruction. It performs the two predeclared unadjusted patient-level bootstrap workflows and is distinct from the M6A2R Base-R Firth/viral-adjusted analysis. See `analysis/bulk/README.md` and `docs/M1_R1M1_Bootstrap_Integration_Stage16_2_20261216.md`.
