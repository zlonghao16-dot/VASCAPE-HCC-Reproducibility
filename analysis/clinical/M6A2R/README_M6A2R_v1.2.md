# M6A2R v1.2 source and clean replay

- `M6A2_Firth_Repair_BaseR_v1.2_NewtonPolish(3).R` is the byte-preserved historical source (28,764 bytes; SHA256 `db0d2ac0f047c88e0ddd8c52dc1e60b82368ae48d102fc16434bae9653815c53`). It contains workstation-specific historical paths and is retained for provenance; do not publish or execute it unchanged.
- `M6A2R_v1.2_CleanReplay_Stage2.R` is the path-refactored replay script (29,007 bytes; SHA256 `881e3e254fc1c2611883ffa498ce6701545af994e84a304a70b689cbd8e4bd5f`). It expects `M6A2R_v1.2_60case_input_RECONSTRUCTED.csv` in the working directory. That patient-level input is intentionally not included.
- The clean replay return archive is stored at `reproducibility/M6A2R/M6A2R_v1.2_CleanReplay_Return.zip`. It contains model outputs and run evidence, not the 60-case input.
- The original 60-case manifest and replay input are excluded. Their SHA256 identities and schema are documented in `docs/provenance/STAGE15_M6A2R_SHA256_Manifest_20261216.csv` and `reproducibility/M6A2R/M6A2R_INPUT_SCHEMA.md`.
- Stage 15 verified ordered equality of the five model fields across all 60 cases, fixed seeds (`20261116` for both bootstrap stages), `RNGkind` Mersenne-Twister / Inversion / Rejection, clean R 4.5.2 `--vanilla` session, and 11/11 statistical output hash matches. No further model rerun is warranted for this audit.
- M6A2R is an internal bias-reduced sensitivity analysis, not independent external validation.
