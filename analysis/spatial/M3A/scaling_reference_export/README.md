# VASCAPE M8-1 — M3A global gene-scaling reference export v1.0

## Why this step is next
The 2026-12-12 M8-1 Revision 7.2 manifest marks `M3A_global_gene_scaling_reference.csv` as a CRITICAL missing reproducibility artifact. The original M3A workflow independently LogNormalized each of four Visium slides, then standardized the frozen genes across all spots pooled across the four slides.

## What this utility does
This is a new export-only audit utility. It reads the four already-saved M3A per-slide Seurat RDS objects and the already-locked `M3A_spot_level_frozen_VRI_scores.csv`. It reconstructs the gene-wise pooled mean and sample SD used in the original global z-scaling step, then recomputes Full50, EC-core, and PanEC spot scores solely as an integrity check against the locked spot-score CSV.

It does NOT:
- reload or reprocess raw Visium ZIPs or count matrices;
- rerun M3A biological analyses;
- change gene lists, signatures, weights, thresholds, sample labels, or results;
- refit any statistical model;
- overwrite historical M3A files.

The script stops if any required frozen input is missing, the four-slide identity checks fail, or reconstructed scores do not match the locked score CSV within 1e-8.

## Required local inputs
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.

- `03_M3A_Paired_Spatial_VRI\03_RDS\M3A_Control1_with_VRI.rds`
- `03_M3A_Paired_Spatial_VRI\03_RDS\M3A_Tumor1_with_VRI.rds`
- `03_M3A_Paired_Spatial_VRI\03_RDS\M3A_Control2_with_VRI.rds`
- `03_M3A_Paired_Spatial_VRI\03_RDS\M3A_Tumor2_with_VRI.rds`
- `03_M3A_Paired_Spatial_VRI\01_tables\M3A_spot_level_frozen_VRI_scores.csv`
- `01_M1_GSE242889\14_M2C_Vascular_Remodeling_Axis\01_tables\M2C_FROZEN_VRI_signature.csv`
- `01_M1_GSE242889\15_M2C2_Cross_Lineage_Audit\01_tables\M2C2_FROZEN_EC_CORE_VRI_signature.csv`

Required R packages: `SeuratObject`, `data.table`.

## Run
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
2. Open PowerShell.
3. Run:

```powershell
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.
```

## Output
Created in:
Workstation-specific path omitted; set VASCAPE_PROJECT_ROOT where applicable.

- `M3A_global_gene_scaling_reference.csv`
- `M3A_global_gene_scaling_signature_manifest.csv`
- `M3A_global_gene_scaling_reconciliation.csv`
- `M3A_global_gene_scaling_input_manifest.csv`
- `M3A_global_gene_scaling_sessionInfo.txt`
- `M3A_global_gene_scaling_export.log`
- `M3A_global_gene_scaling_SHA256_manifest.csv`

## Provenance note
This is a new, explicitly labelled export-only utility derived from the scaling logic in the historical M3A scripts (13d/13e, global standardization and frozen score sections). It is not represented as the historical M3A analysis script. The exact original scaling method is retained: intersect frozen genes across all four Spatial assays; pool all spots; calculate gene-wise row means and sample SD; replace non-finite or SD <= 1e-8 with 1 for z-scaling; calculate equal-weight arm scores. The four reconstructed score vectors must match the locked M3A spot-score file before the scaling reference is accepted.
