# VASCAPE-HCC M8-1 Minimal Reproducible Example

## Purpose and scope

This is a portable, explicitly labelled minimal reproducible example (MRE) for projecting the frozen VRI signatures onto one already-processed Visium section. The default demonstration section is `Tumor1`.

The MRE:

- reads one already-processed Seurat object containing a `Spatial` assay and locked `VRI_full50` / `VRI_EC_core` metadata;
- re-runs only the prespecified per-section `LogNormalize` step (scale factor 10,000);
- reads the previously audited pooled four-slide scaling reference without regenerating it;
- applies the frozen Full50 and EC-core gene lists with equal gene weights;
- computes each VRI as `TEC - HOME`;
- requires at least 70% coverage in each signature arm; and
- reconciles both spot-level VRI vectors against the locked values in the input RDS, with a maximum absolute error tolerance of `1e-8`.

It does **not** reload raw Visium ZIPs, regenerate the four-slide scaling reference, select genes, fit weights, optimize cutoffs, train a model, or recreate any manuscript figure. This is a new MRE utility, not a recovered historical M3A analysis script.

## Portable input layout

The large/private inputs are intentionally not bundled. By default, place the four exact Tumor1 inputs in this repository-relative folder (the folder is ignored by Git):

```text
data/private/spatial_mre/
  M3A_Tumor1_with_VRI.rds
  M3A_global_gene_scaling_reference.csv
  M2C_FROZEN_VRI_signature.csv
  M2C2_FROZEN_EC_CORE_VRI_signature.csv
```

For the default Tumor1 run, the archived input identity is locked as follows:

| Input | Size (bytes) | SHA256 |
|---|---:|---|
| `M3A_Tumor1_with_VRI.rds` | 147,306,960 | `8c2617585c6156887403b0a8f55f362b1181179b05efdbdec7b62107e83c70ed` |
| `M3A_global_gene_scaling_reference.csv` | 15,530 | `c353e6d4d12686e19c55af5785ef98807ee214749b96c544225f82af419a0f96` |
| `M2C_FROZEN_VRI_signature.csv` | 13,415 | `61e045a79ed200279a555f68a64e7cca653de5e0985058f73a795dce458d37d1` |
| `M2C2_FROZEN_EC_CORE_VRI_signature.csv` | 11,531 | `86fa98e92e991395ee926ac8be4984836554a59dcc611d49645292cdf95dcbb3` |

The default Tumor1 run verifies all four input sizes and SHA256 values before analysis. A mismatch is a hard stop; do not bypass it by substituting a later signature, scaling reference, or RDS.

If the files already exist elsewhere, no copying is necessary. Supply absolute paths through the environment variables below. Relative override paths are resolved from the repository root.

| Variable | Purpose | Default |
|---|---|---|
| `VASCAPE_PROJECT_ROOT` | Optional repository-root override | Auto-detected from this script's location |
| `VASCAPE_MRE_INPUT_DIR` | Directory containing private MRE inputs | `data/private/spatial_mre` |
| `VASCAPE_MRE_RDS` | Explicit Seurat RDS path | `M3A_<sample>_with_VRI.rds` in input directory |
| `VASCAPE_MRE_REFERENCE` | Explicit pooled scaling-reference path | `M3A_global_gene_scaling_reference.csv` |
| `VASCAPE_MRE_FULL50_SIGNATURE` | Explicit Full50 signature path | `M2C_FROZEN_VRI_signature.csv` |
| `VASCAPE_MRE_ECCORE_SIGNATURE` | Explicit EC-core signature path | `M2C2_FROZEN_EC_CORE_VRI_signature.csv` |
| `VASCAPE_MRE_SAMPLE` | Section identifier | `Tumor1` |
| `VASCAPE_MRE_OUTPUT_DIR` | Explicit output directory | New timestamped directory under `reproducibility/local_runs/` |
| `VASCAPE_MRE_VERIFY_INPUT_HASHES` | Verify Tumor1 frozen input hashes | `true` for Tumor1; `false` for other samples without a locked identity set |
| `VASCAPE_MRE_STRICT_ENVIRONMENT` | Require exact observed R/package versions | `false` |

The default output directory is unique per run. If an explicitly supplied output directory already contains files, the script stops rather than overwriting prior evidence.

## Runtime reference

The archived successful Tumor1 run used R 4.5.2 (Windows 11 x64 UCRT) with Seurat 5.6.0, SeuratObject 5.4.0, Matrix 1.7-5, data.table 1.18.4 and digest 0.6.39. These are recorded in `ENVIRONMENT_REQUIREMENTS.csv` and checked/reported by the script. Set `VASCAPE_MRE_STRICT_ENVIRONMENT=true` to require exact matches.

This is an observed workflow-specific runtime snapshot, **not** a complete dependency-resolution lockfile. A project-wide `renv.lock` has deliberately not been fabricated from `sessionInfo()` alone. The clean-install / independent-machine R execution remains a release test and must be documented from an actual run.

## Run the Tumor1 MRE

From the repository root, after placing the four exact inputs in `data/private/spatial_mre/`:

```bash
Rscript --vanilla analysis/spatial_mre/run_M3A_single_section_VRI_MRE.R
```

The script is independent of the current working directory when invoked by its full or repository-relative script path. It auto-detects the repository root from its own location.

If the four files are already stored elsewhere, set their paths in PowerShell rather than copying large files:

```powershell
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
$Rscript = (Get-Command Rscript -ErrorAction Stop).Source
& $Rscript --vanilla "analysis/spatial_mre/run_M3A_single_section_VRI_MRE.R"
```

The Tumor1 run stops unless all four supplied files match the archived size/SHA256 identities.

## Run the synthetic smoke test

The smoke test creates a small synthetic Seurat object, synthetic signatures and a synthetic scaling reference in a temporary directory, then launches the MRE in a separate `Rscript --vanilla` process from outside the repository working directory:

```bash
Rscript --vanilla tests/spatial_mre/run_mre_smoke_test.R
```

On Windows, the helper `scripts/Run_Stage16_5_MRE_Validation.ps1` runs the synthetic smoke test and can optionally run the frozen Tumor1 reproduction. From PowerShell:

```powershell
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
```

The second command requires the four exact private inputs and will stop if any SHA256 identity differs.

This tests path discovery, clean-session package loading, the scoring/reconciliation code path, output isolation and SHA256 output manifests. It is a software smoke test only; synthetic results are not biological evidence and do not replace the Tumor1 frozen-input reproduction.

## Outputs and acceptance

Each run writes spot scores, per-arm coverage, score reconciliation, input/output SHA256 manifests, `sessionInfo()`, a runtime-version manifest, a run report and a log to its own output directory.

Acceptance requires:

- both Full50 and EC-core score vectors to compare against locked metadata for every spot;
- maximum absolute error `<= 1e-8` for both VRI scores;
- all four signature arms to meet the `>= 0.70` coverage rule; and
- all expected output files to be hashed in the output manifest.

The previously archived Tumor1 run remains historical evidence: 1,078 spots; Full50 maximum absolute error `1.99840144432528e-15`; EC-core maximum absolute error `3.33066907387547e-15`. Those values are not presented as a new Stage 16.5 execution.

## Provenance boundary

The original v1.1 MRE script is preserved byte-for-byte under `history/`. The current portable v1.2.0 script changes path handling, output isolation and runtime/input identity reporting; it does not change the frozen scoring rules. Do not represent this utility as the historical M3A analysis script.


## Stage 16.5.1 portable Tumor1 execution evidence (2026-12-16)

The portable v1.2.0 MRE was executed by the user on the actual frozen Tumor1 input set using `Rscript --vanilla` from the v1.2.7 repository. The returned run passed: 1,078/1,078 spots; 4/4 scientific input SHA256 identities; 58 reference genes; all four signature arms at 100% coverage; both VRI vectors reconciled within `1e-8`; and 7/7 output-manifest entries independently re-hashed with matching sizes and SHA256. The four principal outputs (spot scores, gene coverage, reconciliation and sessionInfo) are byte-identical to the previously archived expected outputs.

The returned execution evidence is stored in `reproducibility/MRE_Tumor1_Portable_Run_20261216/`. Machine-specific absolute paths are redacted in the repository copies; scientific file sizes and SHA256 values are retained. The original user-returned ZIP SHA256 is recorded in the Stage 16.5.1 audit report.

The synthetic smoke test's first child execution passed its scoring/output checks, but the wrapper's second child invocation (the deliberate non-overwrite test) was falsely classified as failure because stderr was not captured. The test harness now captures stdout and stderr separately and verifies that the output directory remains byte-for-byte unchanged after the rejected overwrite. The corrected harness has not yet been re-run. This does not invalidate the actual Tumor1 execution above.

The Matrix runtime manifest's `1.7.5` value is R's normalized `packageVersion()` representation; `sessionInfo()` prints the same package as `Matrix_1.7-5`. The sessionInfo file matches the archived reference byte-for-byte. This notation difference is documented rather than silently altered.
