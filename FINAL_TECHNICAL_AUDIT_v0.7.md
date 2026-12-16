# Final technical audit — VASCAPE-HCC Public Code Candidate v0.7

Date: 2026-12-16
Parent: Public Code Candidate v0.5
Lead Code Maintainer: Longhao Zhang

## Executive disposition

**CONDITIONAL PASS for a curated private pre-release candidate; NOT READY for public release.** The package integrity, source identity, basic Python syntax and static path/credential checks passed. R parser validation, isolated environment restoration and several dependency pinning tasks remain open. Do not publish or claim complete end-to-end reproducibility at this stage.

## Package integrity and identity

- ZIP CRC: PASS.
- Analysis scripts: 26 total (25 R, 1 Python).
- Source origin matched against private Repository v1.3.0 by original SHA256: 26/26 scripts.
- Byte-identical source files: 4.
- Remaining source copies: 22; registered differences are path/I-O configuration or documentation-comment edits. This static diff classification is not runtime proof.
- Current v0.7 SHA256 manifest is generated for every other package file and independently verified after ZIP creation.

## Syntax and static safety checks

- Python AST: 1/1 PASS.
- R structural delimiter scan: 25/25 balanced. This is only a lexical delimiter check, **not** an R parser or syntax guarantee.
- R parser (`Rscript`) unavailable in the build environment; all R syntax checks remain NOT RUN.
- Static source scan: no drive-letter paths, UNC paths, user-home paths, `/mnt/data` paths or common hard-coded credential assignments found in the 26 scripts.
- These static scans do not establish absence of all secrets, personal data, unsafe behavior or licensing issues.


## Critical execution-version boundary — M6A2R

The M6A2R clean-replay evidence must be attributed to the exact script hash that was executed. The Stage 15 11/11 output-hash replay is documented for the 29,007-byte `M6A2R_v1.2_CleanReplay_Stage2.R` with SHA256 `881e3e254fc1c2611883ffa498ce6701545af994e84a304a70b689cbd8e4bd5f`. The public candidate contains a further path-refactored copy (28,992 bytes; SHA256 `4024ff7d1576e65af77c62678413fd80280082e67e953c8e2ec69c9421866596`). The candidate copy was not rerun in this audit. The static source diff indicates path/I-O configuration edits, but the 11/11 runtime result must not be represented as a direct execution of the candidate-copy hash. See `SCRIPT_EXECUTION_EVIDENCE_v0.7.csv`.

The M3A MRE is different: the candidate `run_M3A_single_section_VRI_MRE.R` is byte-identical to the locked source used for the successful real Tumor1 execution.

## Runtime and dependency findings

- 10 R scripts contain runtime package installation statements. Most do not provide a complete immutable dependency lock.
- 2 R scripts install from GitHub. Their exact immutable source commit and package provenance must be recorded before a reproducibility claim.
- 1 R script downloads an external file at runtime. The CopyKAT `sysdata.rda` download currently references the moving `master` branch; the source should be pinned to an immutable commit and the expected file SHA256 verified before public release.
- 1 R script uses `source()`; verify the dependency is included and the path resolves from a clean project root.
- The M3A Tumor1 MRE has a successful real-data execution record and the M6A2R Base-R clean replay has historical output-hash evidence. These are two targeted workflow results, not validation of all 26 scripts.
- No independent clean-machine install or complete workflow-specific R lock restoration is recorded.

## Package metadata issue corrected in v0.6

- The previous v0.5 ZIP carried a top-level directory and several document headers still labelled v0.2. This is a release-packaging inconsistency, not a scientific-code change.
- v0.6 normalizes the top-level directory and current documentation to v0.6, regenerates the scan report and manifest, and retains the v0.5 archive as historical evidence outside this candidate.

## Public-release blockers

- Individual file-level contributor attribution and approval for the exact release manifest remain pending; Longhao Zhang is designated Lead Code Maintainer, not automatically sole copyright holder.
- MIT remains a proposal, not an operative license.
- Workflow-specific dependency locks and independent restore tests remain incomplete.
- CopyKAT external asset URL must be pinned and hash-verified.
- Patient-level data, processed RDS/WSI/Visium inputs, third-party model weights and artwork remain excluded or restricted.
- Exact renderers for some current figures remain unresolved; this code candidate does not claim every current figure can be regenerated.
- No GitHub public repository or Zenodo DOI has been created.

## Protected scientific and artwork boundaries

- No scientific algorithm, frozen signature, model parameter or source script was modified during the v0.6 packaging normalization.
- Figure 3 remains the approved A–E version without a footer.
- Supplementary Figure S4 remains the original approved 14-section A–F version; the separate 15-primary-section M4B2 Revision 2 analysis is not a replacement.
- No manuscript artwork is included or modified.

## Final decision

v0.7 is suitable for continued private technical and contributor review. It is **not** a final public release. The remaining work is finite and specific: immutable external asset pinning, R parser/restore validation, contributor/license confirmation, and final privacy/third-party review.
