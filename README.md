# VASCAPE-HCC Reproducibility — Public Code Candidate v0.7

**Status: PRE-RELEASE CANDIDATE ONLY. Not publicly released. No license has been assigned.**

This curated candidate was derived from the private Revision 7.2 M8-1 Repository v1.3.0 via the previously assembled v0.1 selection. It is intended for author/rights review and technical validation; it is not yet authorized for public redistribution.

## Scope

The package contains selected recovered analysis scripts, frozen signatures and parameter definitions, selected Python environment specifications, and a portable M3A single-section MRE entry point. It excludes patient-level inputs, raw/processed RDS objects, WSI/Visium images, private source archives, and third-party artwork/model weights whose redistribution rights are not established.

## Important reproducibility boundaries

- The M3A MRE begins from an already processed Seurat RDS and a frozen pooled scaling reference. Neither input is bundled. It is not a raw-Visium-to-final-figure end-to-end reproduction.
- The M6A2R clean-replay script requires the restricted 60-case input file, which is not bundled.
- The non-equivalent exploratory M2A 12-provisional-state/7-module candidate is excluded; it is not the source of current S1-D.
- Some workflows depend on restricted or externally obtained inputs. Each script's README and the rights/data register must be consulted before execution or redistribution.
- The current manuscript's figure artwork and all historical/candidate figure renderers have been removed from this public-code candidate. No figure source in this package is certified as the exact renderer for every current manuscript panel.
- Figure 3 remains the author-approved A–E version without a footer. Original Supplementary Figure S4 remains the author-approved 14-section A–F version. This package contains no figure artwork and does not authorize rerendering.
- Portable path copies use `VASCAPE_PROJECT_ROOT` where documented. Path-only edits have not been execution-tested for every workflow. Original and candidate hashes are recorded in `SOURCE_CODE_TRANSFORMATION_REGISTER.csv`.
- Known incomplete, superseded, duplicate and renderer-only files removed from v0.1 are listed in `DEFERRED_SOURCE_REGISTER.csv`.

## Contents

- `analysis/`: selected recovered analysis scripts and MRE documentation.
- `config/signatures/`: frozen Full50, EC-core and RMP signature definitions.
- `config/parameters/`: frozen model/scoring definitions.
- `environments/`: selected Python conda environment YAMLs and explanatory READMEs.
- `SOURCE_CODE_TRANSFORMATION_REGISTER.csv`: original/candidate hashes and transformation types for retained files.
- `EXCLUDED_CONTENT_SUMMARY.csv`: aggregate summary of excluded content; detailed private source-path inventory is not distributed.
- `DEFERRED_SOURCE_REGISTER.csv`: v0.1 items removed from this curated candidate and reasons.
- `RIGHTS_AND_AUTHORS_REVIEW.csv`: ownership, third-party and data-use review status; no permission is presumed.
- `CODE_OWNER_CONFIRMATION_TEMPLATE.md`: optional contributor/code-owner confirmation template; institutional approval is conditional on applicable policy or contract, not presumed.
- `PUBLIC_RELEASE_GATES.md`: remaining technical and rights gates.

## License and authorization

No license has been selected. No public redistribution permission is asserted. Copyright and ownership remain with the respective authors, employers/institutions, and third-party rights holders as applicable. A license must not be added until the code ownership, contributor permissions, institutional obligations (if any), and third-party terms are reviewed.

## Before public release

1. Confirm code authorship/contributors and whether any employment, grant, collaboration or institutional IP terms apply.
2. Obtain permissions from all relevant code owners/contributors for the exact release manifest.
3. Review all text, scripts, signatures and outputs for privacy, restricted data references, credentials and local paths.
4. Complete workflow-specific clean-install tests and syntax/runtime validation of the path-refactored scripts.
5. Verify the upstream terms for GEO/TCGA-derived content, Python packages, UNI model references and any remaining third-party assets.
6. Select an appropriate license only after ownership and third-party rights review.
7. Freeze the exact release commit and archive it with Zenodo only after all blocking gates pass.

No GitHub public repository or Zenodo DOI has been created by this build.


## Protected manuscript artwork
This code candidate does not authorize modification or redistribution of manuscript artwork. Figure 3 remains the approved A-E version without a footer. Supplementary Figure S4 remains the original approved 14-section A-F version. No figure files are included in this candidate package.


## Code maintenance
Lead Code Maintainer: Longhao Zhang. This is a technical-maintenance appointment and does not transfer copyright or independently authorize licensing or public release.


## Final technical audit (v0.7)
The curated package passed archive/manifest integrity checks, source-origin hash reconciliation, Python AST parsing and static workstation-path/credential scans. R parser execution and clean environment restores were not available in the build environment; see `FINAL_TECHNICAL_AUDIT_v0.7.md` for exact limits and remaining blockers.


## Execution evidence boundaries (v0.7)
See `SCRIPT_EXECUTION_EVIDENCE_v0.7.csv`. The real Tumor1 MRE candidate hash matches the executed script. The M6A2R 11/11 clean-replay evidence applies to the earlier 29,007-byte script hash, not the further path-refactored copy included here; the included copy has not itself been rerun.


## Maintainer review
Longhao Zhang reviewed `SCRIPT_EXECUTION_EVIDENCE_v0.7.csv` and `DEPENDENCY_RUNTIME_FLAGS_v0.7.csv` on 2026-12-16. The user confirms the review passed without requested changes. This closes the maintainer review of these two registers; it does not itself grant a software license or public-release authorization.


## License status
MIT has been selected as the intended license for the 26 original R/Python analysis scripts, conditional on confirmation and consent of all relevant rightsholders. This candidate is not yet MIT-licensed. See `LICENSE_SELECTION_AND_APPROVAL_STATUS_v0.9.md` and `LICENSE_MIT_DRAFT_NOT_EFFECTIVE.txt`.


## License and release status
MIT is the intended license. The user confirms that the research-team contributors to the 26 original R/Python scripts agree to license their respective contributions under MIT. Named copyright-holder attribution and final rights checks remain pending; this candidate is not yet under an operative MIT license and has not been publicly released.
