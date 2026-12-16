# VASCAPE-HCC reproducibility code

**Release candidate:** 1.0.0  
**Lead code maintainer:** Longhao Zhang  
**Intended license:** MIT (selected by the research team; formal copyright attribution and operative license file are pending).

This repository contains a curated set of 26 research-team-authored R/Python analysis scripts, frozen signature and parameter definitions, selected workflow environment exports, and a minimal reproducible example (MRE) for the VASCAPE-HCC study.

## Scope and reproducibility boundaries

This is a curated code release, not a complete end-to-end data package. The repository does not contain patient-level data, private Seurat objects, raw WSI/Visium images, clinical input tables, or third-party model weights.

- **M3A single-section MRE:** starts from an already processed Seurat RDS and frozen scaling/signature inputs that are not distributed here. A successful Tumor1 run covered 1,078 spots; both VRI vectors reconciled to the locked values within the prespecified 1e-8 tolerance. This does not regenerate raw Visium processing, the pooled scaling reference, or manuscript figures.
- **M6A2R:** the historical clean-session replay reproduced 11/11 registered statistical output hashes using R 4.5.2. The patient-level 60-case input is restricted and is not included. The path-portable candidate copy in this repository has not itself been rerun; see the source transformation record.
- **Other workflows:** scripts and frozen definitions are provided where recovered. Their presence does not imply that every workflow has been independently clean-installed or executed from raw inputs.
- **Figure provenance:** exact original renderers/Illustrator sources remain unresolved for some current figure composites. This repository does not claim full end-to-end recreation of every manuscript panel.

## Repository layout

- `analysis/`: selected analysis scripts and workflow-specific instructions.
- `config/signatures/`: frozen Full50, EC-core and RMP gene signatures.
- `config/parameters/`: frozen scoring/model parameters and upstream parameter lineage.
- `environments/Python/`: selected exported Python environment specifications. These are workflow snapshots, not proof of successful clean installation on another computer.
- `tests/`: MRE smoke-test entry point.
- `manifests/`: source-candidate package hash manifest and source transformation register.
- `docs/`: data-access and reproducibility notes.

## Data access and privacy

Patient-level and controlled-access inputs are intentionally excluded. Public GEO/TCGA data should be obtained from their original repositories using the accessions and terms specified in the manuscript and workflow documentation. Do not upload patient-level inputs, private RDS files, raw imaging assets, credentials, or model weights to this repository.

## Environment notes

The Python YAML files are cleaned exports from the recorded workflow environments. They are provided as reference specifications; they have not all been independently restored in a clean environment. No single project-wide `renv.lock` is claimed. See each workflow README for specific requirements and limitations.

## Figures protected by the authors

Figure 3 remains the approved A–E version without a footer. Supplementary Figure S4 remains the original approved 14-section A–F version. No manuscript artwork or figure renderer is included in this repository, and this code release does not authorize changes to the locked figures.

## License

The research team has selected MIT as the intended license for the original analysis scripts. The operative `LICENSE` file will be added after the copyright-holder attribution is finalized. Until that file is present, no open-source license grant is made by this repository.

## Citation

Please cite the VASCAPE-HCC manuscript and, once archived, this software release using the DOI in the final `CITATION.cff` and Zenodo record. The DOI has not yet been assigned.
