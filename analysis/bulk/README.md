# M1 patient-level bootstrap (Reviewer 1 Major 1)

## Provenance
- Executed source: `M1_patient_level_stratified_bootstrap.py`
- SHA256: `f23e71e84c7cb902d2296e12b448bc5aa06ae1495b9405291b47877e4f10a09c`
- Source archive: `source_archives/M8-1_R1M1_Bootstrap_Addendum_20261212.zip`
- The script is preserved byte-for-byte from the 2026-12-12 addendum.
- This is the **unadjusted** patient-level logistic/bootstrap workflow. It is not the M6A2R Firth/viral-adjusted model.

## Locked computation
- 5,000 stratified patient-level bootstrap replicates per cohort.
- GSE20017 seed: `2026121201`.
- GSE10141 seed: `2026121202`.
- Positive and negative group sizes are held fixed within each replicate.
- OR confidence intervals are calculated on the log(OR) scale and exponentiated.
- AUC confidence intervals use percentile intervals.
- The vectorized logistic solver is independently compared with `statsmodels.Logit` on 200 stratified resamples per cohort.

## Inputs
- `source_data/GSE20017/M5A1_GSE20017_sample_ecotype_scores.csv` (135 unique GSM records).
- `source_data/GSE10141/M5F1R_GSE10141_all_80_sample_scores.csv` (80 unique hcc_key records; 17 positive, 45 negative, 18 unresolved).

These are GEO-derived sample-level score tables, not raw expression matrices or institutional clinical linkage files. Their inclusion does not authorize redistribution of other controlled or institutional data.

## Environment
The archived audit records Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and statsmodels 0.14.6. Install the pinned versions from `requirements.txt`.

## Re-run command
Run from the repository root, writing to a new directory so the historical outputs remain untouched:

```bash
python analysis/bulk/M1_patient_level_stratified_bootstrap.py \
  --gse20017 source_data/GSE20017/M5A1_GSE20017_sample_ecotype_scores.csv \
  --gse10141 source_data/GSE10141/M5F1R_GSE10141_all_80_sample_scores.csv \
  --outdir reproducibility/M1_R1M1_Rerun_Check
```

No bootstrap was rerun during Stage 16.2. The archived 5,000-replicate outputs were integrity-checked and their percentile intervals independently recalculated from the stored replicate rows.

## Historical outputs
The exact historical summary, replicate tables, audit JSON, cohort audit, run manifest, and S6E-ready table are retained at their original registered repository paths. The archived script's default output-folder behavior is distinct from this repository's curated historical output layout; do not overwrite the historical records when rerunning.
