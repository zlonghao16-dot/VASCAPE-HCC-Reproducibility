# Reproducibility status and limitations

## Executed evidence
- M3A Tumor1 portable MRE: real processed input; 1,078 spots; four frozen scientific inputs hash-verified; all four signature arms achieved 100% coverage; both VRI vectors reconciled within 1e-8; seven output artifacts independently hash-verified.
- M6A2R Base-R v1.2 clean replay: historical run in R 4.5.2; five model fields matched; 11/11 registered statistical output hashes matched.

## Important qualification
The M6A2R historical clean-replay evidence applies to the original replay script hash recorded in the private audit. The path-refactored M6A2R script in this repository has a different hash and has not itself been rerun. Do not state that the repository copy has passed the 11/11 replay.

The M3A MRE begins from a processed Seurat RDS and frozen reference/signature files that are not included. It is a targeted scoring/reconciliation test, not raw-data-to-figure end-to-end reproduction.

## Environment status
The included Python environment files are workflow-specific exports. They have not all been independently restored on a clean machine. No universal R environment lock is provided. R workflows must use their workflow-specific instructions and dependency versions.

## Figure-source status
This repository contains no manuscript artwork. Exact historical renderer/Illustrator provenance remains incomplete for some current figure composites. Figure 3 A-E and original Supplementary Figure S4 14-section A-F remain locked and unchanged.
