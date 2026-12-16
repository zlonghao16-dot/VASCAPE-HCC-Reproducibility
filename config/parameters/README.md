# Frozen parameters

MRE parameters are documented in the executed source and source map:

- assay: `Spatial`;
- normalization: `LogNormalize`;
- scale factor: `10000`;
- global reference: 58 shared genes;
- mean column: `pooled_mean_log_normalized_expression`;
- SD column: `applied_sd_for_z_scaling`;
- Full50 arms: 25 TEC and 25 HOME genes;
- EC-core arms: 13 TEC and 13 HOME genes;
- arm scoring: equal-weight arithmetic mean of gene-level z scores;
- VRI: TEC minus HOME;
- minimum signature-arm coverage: 70%;
- spot-level reconciliation tolerance: `1e-8`.

Other workflow-specific parameters must be imported from exact frozen source files and registered with SHA256 before publication.
