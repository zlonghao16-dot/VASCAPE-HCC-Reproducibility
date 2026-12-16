# M8-1 MRE source map — portable v1.2.0

| MRE operation | Frozen source / rule | Portable implementation |
|---|---|---|
| Repository discovery | Repository contains `analysis/spatial_mre/`, `config/signatures/` and `docs/release/` | Walks upward from the executing script; optional `VASCAPE_PROJECT_ROOT` override |
| Private input discovery | Four archived Tumor1 inputs in the historical input manifest | Repository-relative `data/private/spatial_mre/` by default; each path can be overridden independently |
| Tumor1 input identity | Historical MRE input manifest | Four-file size/SHA256 verification using `expected_inputs/M8-1_MRE_Tumor1_expected_input_identity.csv`; mismatch stops execution |
| Per-section normalization | Historical M3A script: Spatial assay, `LogNormalize`, scale factor 10,000 | `Seurat::NormalizeData()` on the selected section only |
| Frozen signatures | `M2C_FROZEN_VRI_signature.csv`; `M2C2_FROZEN_EC_CORE_VRI_signature.csv` | Reads `gene` and `VRI_arm`; validates 25/25 Full50 and 13/13 EC-core genes |
| Global standardization | Existing `M3A_global_gene_scaling_reference.csv`; pooled mean and applied SD | Read-only reference lookup; uses `applied_sd_for_z_scaling`; does not regenerate the four-slide reference |
| Z scaling | `(log-normalized expression - pooled mean) / applied SD`; non-finite or SD <= 1e-8 replaced by 1 | Vectorized row-wise centering and scaling |
| Arm scoring | Equal-weight arithmetic mean of gene-level z scores within TEC and HOME arms | `colMeans()`; no fitted coefficients |
| VRI | `TEC score - HOME score` | Separate Full50 and EC-core VRI values |
| Coverage | At least 70% of each frozen arm; no imputation | Explicit arm-level coverage table and stop condition |
| Reproducibility check | Compare new spot-level scores with locked metadata in the selected RDS | Maximum absolute error must be <= 1e-8 |
| Environment evidence | Archived successful Tumor1 `sessionInfo()` | Records observed R/package versions; optional exact-version enforcement; does not claim a complete `renv.lock` |
| Output safety | Preserve prior run evidence | Unique timestamped output folder; non-empty output folder is never overwritten |

This documents a new portable MRE utility. It does not claim that the MRE is the historical M3A source script or an end-to-end raw-Visium-to-figure reproduction.
