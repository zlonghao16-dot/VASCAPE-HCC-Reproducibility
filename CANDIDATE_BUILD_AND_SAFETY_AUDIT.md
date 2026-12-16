# Candidate v0.7 build and safety audit

Date: 2026-12-16
Parent: VASCAPE_HCC_Public_Code_Candidate_v0.1_20261216.zip
Status: PRE-RELEASE ONLY; not authorized for public redistribution.

## Curation changes from v0.1

- Removed the entire `analysis/renderer_source_lineage_only/` tree. These were historical/candidate renderer sources, not certified exact renderers for all current manuscript figures.
- Removed the incomplete M1E 05b intermediate CopyKAT script; retained the canonical successful 05c path and downstream files.
- Removed the non-canonical M3B-A2 predecessor and duplicate candidate copy; retained the executed HOTFIX v1.1 source candidate.
- Removed Python `__pycache__` directories and `.pyc` bytecode artifacts.
- Preserved the analysis source files, frozen parameters/signatures, environment specifications and MRE documentation not listed above.

## Static checks

- ZIP CRC: see build output.
- SHA256 manifest: generated for every retained file except the manifest itself.
- Python AST parse: recorded separately; no bytecode generated.
- Rscript availability: not assumed; R syntax parse status explicitly reported as NOT_RUN if unavailable.
- Absolute local path / credential pattern scan: see `CANDIDATE_SCAN_REPORT.txt`.
- Static scans are not a substitute for a full privacy, legal, or clean-install review.

## Scientific protection

No biological/statistical analysis was rerun. No manuscript or figure image was included or changed. Figure 3 A–E and original S4 14-section A–F remain protected.

## Release status

No license selected; no GitHub public repository; no Zenodo DOI. Author/contributor ownership, institutional or contractual IP terms (if any), data-use permissions and third-party rights remain to be reviewed.

- Replaced the detailed internal exclusion inventory (which exposed internal source paths) with an aggregate `EXCLUDED_CONTENT_SUMMARY.csv`; the detailed inventory remains private.
