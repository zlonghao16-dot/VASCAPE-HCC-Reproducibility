# Public release gates — candidate v0.7

| Gate | Status | Evidence / required action |
|---|---|---|
| Curated candidate integrity | BUILT_PENDING_REVIEW | Verify archive and manifest; no scientific outputs changed. |
| Source ownership and contributors | OPEN | Confirm script authorship, joint contributions, employment/contract/grant IP terms where applicable. Institutional approval is conditional on applicable policy/contract, not presumed universally mandatory. |
| Co-author/code-owner permission | OPEN | Obtain permission from relevant code owners for the exact release manifest. |
| Patient privacy/data use | OPEN_RESTRICTED | Patient-level inputs and large RDS/WSI/Visium assets excluded; review derived outputs before release. |
| Third-party assets | OPEN | Renderer assets removed; verify UNI model terms and any remaining third-party dependencies/references. |
| License selection | BLOCKED_BY_OWNERSHIP_REVIEW | Do not add MIT/Apache/GPL until rights are established. |
| R syntax and clean install | OPEN | Rscript not run in this build; workflow-specific restore and syntax checks remain. |
| Python clean install | PARTIAL | Static Python syntax check only; environment restore not performed here. |
| Path portability | PARTIAL | 50 path-refactored source copies inherited from v0.1; not all workflows executed after refactor. |
| Smoke test | PATCHED_NOT_RERUN | v1.2.8 wrapper patch not independently rerun on Windows. |
| Figure-source completeness | PARTIAL_BY_DESIGN | Renderer candidates removed from public code candidate; exact current S1-D/S1/S2/S7 and other figure assembly sources remain separately documented as unresolved. |
| Public GitHub / Zenodo | NO_GO | No public release or DOI until all blocking gates pass. |


## v0.7 final technical audit addendum
- ZIP/manifest/source-origin checks: PASS.
- Python AST: 1/1 PASS; R delimiter balance is a structural screen only; R parser not run.
- Ten R scripts contain package installation calls; two use GitHub installation; one downloads CopyKAT sysdata from a moving master branch. Pin and hash these dependencies before public release.
- Public release remains NO-GO pending immutable dependency pinning, R parser/clean restore validation, contributor/license approval and data/third-party rights review.


## Maintainer review update — 2026-12-16
- `SCRIPT_EXECUTION_EVIDENCE_v0.7.csv`: reviewed by Longhao Zhang — PASS, no changes requested.
- `DEPENDENCY_RUNTIME_FLAGS_v0.7.csv`: reviewed by Longhao Zhang — PASS, no changes requested.
- These two register reviews are closed for Candidate v0.8.
- This review does not upgrade historical execution evidence or independent clean-install status.
- Rights-holder/license confirmation remains separate; no operative LICENSE is issued by this update.
- Public release remains gated until the relevant copyright holders approve the exact release contents and license.
