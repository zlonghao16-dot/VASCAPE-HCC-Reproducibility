# Frozen scoring rules — Revision 7.2

Source: `VASCAPE_SupplementaryTables_Revision7_2_CrossAudit_Synchronized_20261212.docx`, Supplementary Table S2, Section E. This file is a faithful transcription of the locked definitions; it does not replace the source table.

## VRI: Full50 and EC-core
- Full50: 50 genes (25 TEC, 25 HOME); EC-core: 26 genes (13 TEC, 13 HOME).
- TEC score = arithmetic mean of gene-level z scores in the TEC arm.
- HOME score = arithmetic mean of gene-level z scores in the HOME arm.
- VRI = TEC minus HOME.
- Equal gene weights within each arm; no fitted gene coefficients.
- For purified-EC sample pseudobulk, counts are summed by sample, TMM library-size normalized with edgeR, converted to logCPM (`prior.count = 2`), and each gene is standardized across the 10 sample pseudobulks. Missing genes are not imputed; only genes present in the frozen expression matrix are scored.

## RMP1-RMP5 discovery scores
- Each RMP is the complete frozen top-30 gene set in `RMP1_RMP5_top30_frozen_genes.csv`.
- Patient score = arithmetic mean of per-gene z scores; every retained gene has equal weight. No outcome-derived gene weights.
- Counts are summed by patient, filtered with `edgeR::filterByExpr(min.count = 5)`, TMM-normalized and converted to logCPM (`prior.count = 2`). Each gene is z-standardized across the five patient pseudobulks.
- Genes absent from the pseudobulk matrix are omitted without imputation; fewer than 8 retained genes triggers a QC warning.

## Spatial VRI and partner-state programs
- VRI = mean(TEC gene z) minus mean(HOME gene z).
- Each frozen partner-state program score is an equal-weight mean of gene-level z scores.
- Each Visium slide is LogNormalized (`scale.factor = 10,000`). Each gene is z-standardized across spots pooled across the four paired primary slides; scores are equal-weight means.
- Spatial projection requires at least 70% of frozen genes on every eligible slide. Missing genes are not imputed or substituted.
- RMP3 discovery signature has 30 genes; the separate spatial projection-eligible subset contains 28 genes (ranks 6 and 22 are not in the locked spatial-eligible list). Do not silently substitute the 30-gene discovery set for the 28-gene spatial subset.

## Bulk primary Core and Extended Ecotypes
- Primary Core = mean[+z(EC-core VRI), +z(RMP3), -z(Kupffer/FOLR2-MARCO)] (1/3 weight per component).
- Extended sensitivity = equal-weight mean of six signed components: +EC-core VRI, +RMP3, -Kupffer/FOLR2-MARCO, -IL7R T, -C1Q/GPNMB TAM, -Pericyte/SMC (1/6 each).
- PanEC is a separate abundance covariate, not part of either composite.
- For microarrays, all annotated probes per frozen gene are retained after outcome-blind removal of non-finite/zero-variance probes; each probe is z-standardized across the cohort, probes are averaged to gene level, and genes are averaged within programs. No best-probe selection. Gene/component z-standardization is performed across the full cohort before endpoint restriction.
- Missing genes are handled by exact technical intersection with the available platform/expression matrix; no imputation.
- No gene, sign, component, or weight is added, substituted, re-ranked, or optimized against clinical outcomes.
