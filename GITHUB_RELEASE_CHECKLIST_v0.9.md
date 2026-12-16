# GitHub release checklist — VASCAPE-HCC Candidate v0.9

## Repository metadata
- Proposed repository name: `VASCAPE-HCC-Reproducibility`
- Description: Reproducible analysis code and frozen parameter definitions for the VASCAPE-HCC study.
- Default branch: `main`
- Initial release tag: `v0.9.0-rc1` (do not use as final public release until all gates pass)
- Visibility: Public only after final rightsholder/license approval.
- Lead Code Maintainer: Longhao Zhang.

## Before public visibility
- [ ] Final rightsholder approvals for the 26 code scripts.
- [ ] Confirm no employment/grant/collaboration assignment conflicts.
- [ ] Finalize MIT copyright holder attribution and replace draft with operative `LICENSE`.
- [ ] Confirm all bundled dependency references and pin mutable GitHub dependencies to immutable commits.
- [ ] Complete R parser/runtime checks and workflow-specific restore tests.
- [ ] Confirm README accurately distinguishes executed workflows from code-only workflows.
- [ ] Confirm excluded-content register is complete; no private patient data, raw WSI/Visium, RDS, UNI weights or third-party artwork.
- [ ] Verify all SHA256 entries and ZIP/Git tree contents.
- [ ] Confirm Figure 3 A-E and original S4 14-section A-F remain unchanged and are not included in this code-only package.

## After approval
- Create the public repository under the authorized owner account.
- Push the exact approved candidate tree.
- Record repository URL, commit SHA and release tag.
- Create the GitHub release from that exact tag.
- Archive the exact release/commit in Zenodo.
- Verify the DOI resolves and that the archived source commit matches GitHub.
- Only then update manuscript Code Availability and the Major 8 response with the real links.
