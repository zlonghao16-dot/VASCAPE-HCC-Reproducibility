# VASCAPE-HCC M1E-D — POSTPROCESS JOIN HOTFIX
# Fixes broad_cluster character/integer mismatch only.
# DOES NOT rerun CopyKAT. Can run in a fresh R session.

rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

PROJECT_DIR <- Sys.getenv("VASCAPE_PROJECT_ROOT", unset = getwd())
M1_DIR <- file.path(PROJECT_DIR, "01_M1_GSE242889")
BASE_DIR <- file.path(M1_DIR, "08_M1E_CopyKAT_Audit")
TABLE_DIR <- file.path(BASE_DIR, "01_tables")
PLOT_DIR <- file.path(BASE_DIR, "02_plots")

pkgs <- c("data.table","dplyr","ggplot2")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(miss)>0) install.packages(miss, repos="https://cloud.r-project.org", dependencies=TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

cat("============================================================\n")
cat("VASCAPE-HCC M1E-D — POSTPROCESS HOTFIX\n")
cat("============================================================\n")

status_file <- file.path(TABLE_DIR, "M1E_C_CopyKAT_lazydata_hotfix_run_status.csv")
ref_file <- file.path(TABLE_DIR, "M1E_C_known_normal_reference_QC.csv")
cnv_file <- file.path(TABLE_DIR, "M1E_C_CNV_summary_patient_tissue_cluster.csv")
origin_file <- file.path(TABLE_DIR, "M1E_A_full_epithelial_tumor_origin_by_patient_cluster.csv")

req <- c(status_file, ref_file, cnv_file, origin_file)
missing <- req[!file.exists(req)]
if(length(missing)>0){
  stop("Missing existing output(s):\n", paste(missing, collapse="\n"))
}

status_df <- fread(status_file, data.table=FALSE)
ref_qc <- fread(ref_file, data.table=FALSE)
cnv_summary <- fread(cnv_file, data.table=FALSE)
origin_df <- fread(origin_file, data.table=FALSE)

# FIX THE JOIN KEYS
cnv_summary$patient_id <- as.character(cnv_summary$patient_id)
cnv_summary$broad_cluster <- as.character(cnv_summary$broad_cluster)
cnv_summary$provisional_celltype <- as.character(cnv_summary$provisional_celltype)
cnv_summary$tissue <- as.character(cnv_summary$tissue)

origin_df$patient_id <- as.character(origin_df$patient_id)
origin_df$broad_cluster <- as.character(origin_df$broad_cluster)
origin_df$provisional_celltype <- as.character(origin_df$provisional_celltype)

cat("Join-key classes repaired:\n")
cat("  cnv_summary$broad_cluster:", class(cnv_summary$broad_cluster), "\n")
cat("  origin_df$broad_cluster  :", class(origin_df$broad_cluster), "\n")

combined_audit <- cnv_summary %>%
  filter(tissue == "Tumor") %>%
  left_join(
    origin_df,
    by=c("patient_id","broad_cluster","provisional_celltype")
  ) %>%
  mutate(
    CNV_evidence = case_when(
      n_tested < 30 ~ "insufficient_cells",
      aneuploid_fraction >= 0.60 ~ "strong_CNV_support",
      aneuploid_fraction >= 0.30 ~ "intermediate_CNV_support",
      TRUE ~ "weak_CNV_support"
    ),
    tumor_origin_evidence = case_when(
      is.na(tumor_fraction_full) ~ "origin_missing",
      tumor_fraction_full >= 0.80 ~ "strong_tumor_enrichment",
      tumor_fraction_full >= 0.60 ~ "moderate_tumor_enrichment",
      TRUE ~ "mixed_origin"
    ),
    combined_audit_tier = case_when(
      CNV_evidence == "strong_CNV_support" &
        tumor_origin_evidence == "strong_tumor_enrichment" ~ "Tier_A_CNV_plus_origin",
      CNV_evidence %in% c("strong_CNV_support","intermediate_CNV_support") &
        tumor_origin_evidence %in% c("strong_tumor_enrichment","moderate_tumor_enrichment") ~ "Tier_B_probable",
      TRUE ~ "Tier_C_uncertain"
    )
  )

fwrite(combined_audit,
       file.path(TABLE_DIR,"M1E_D_tumor_epithelial_combined_CNV_origin_audit.csv"))

cluster_overview <- combined_audit %>%
  group_by(broad_cluster, provisional_celltype) %>%
  summarise(
    n_patients_tested=n_distinct(patient_id),
    n_cells_tested=sum(n_tested, na.rm=TRUE),
    median_aneuploid_fraction=median(aneuploid_fraction, na.rm=TRUE),
    max_aneuploid_fraction=max(aneuploid_fraction, na.rm=TRUE),
    median_tumor_fraction=median(tumor_fraction_full, na.rm=TRUE),
    n_Tier_A=sum(combined_audit_tier=="Tier_A_CNV_plus_origin", na.rm=TRUE),
    n_Tier_B=sum(combined_audit_tier=="Tier_B_probable", na.rm=TRUE),
    n_Tier_C=sum(combined_audit_tier=="Tier_C_uncertain", na.rm=TRUE),
    .groups="drop"
  )

fwrite(cluster_overview,
       file.path(TABLE_DIR,"M1E_D_cluster_level_CNV_overview.csv"))

fwrite(status_df,
       file.path(TABLE_DIR,"M1E_D_CopyKAT_final_run_status.csv"))

# Plot 1: known-normal reference QC
p_ref <- ggplot(ref_qc, aes(x=patient_id, y=reference_diploid_fraction)) +
  geom_col(width=0.7) +
  geom_hline(yintercept=0.80, linetype=2) +
  geom_text(aes(label=sprintf("%.1f%%",100*reference_diploid_fraction)),
            vjust=-0.3, size=3.5) +
  coord_cartesian(ylim=c(0,1.05)) +
  labs(title="Known-normal CopyKAT reference QC",
       subtitle="Dashed line = prespecified 80% diploid threshold",
       x=NULL, y="Diploid fraction") +
  theme_bw(base_size=11) +
  theme(panel.grid.minor=element_blank())

ggsave(file.path(PLOT_DIR,"M1E_D_known_normal_reference_QC.png"),
       p_ref, width=7.5, height=5, dpi=300, bg="white")

# Plot 2: CNV heatmap
heat_df <- cnv_summary %>%
  filter(n_tested >= 10) %>%
  mutate(row_label=paste(patient_id,tissue,sep=" | "))

lev <- as.character(sort(unique(as.integer(heat_df$broad_cluster))))
heat_df$broad_cluster <- factor(heat_df$broad_cluster, levels=lev)

p_heat <- ggplot(heat_df,
                 aes(x=broad_cluster,y=row_label,fill=aneuploid_fraction)) +
  geom_tile() +
  geom_text(aes(label=ifelse(n_tested>=30,sprintf("%.2f",aneuploid_fraction),"")),
            size=2.7) +
  labs(title="CopyKAT CNV audit across hepatocyte/epithelial states",
       subtitle="Patient-wise sampled analysis",
       x="Broad cluster", y=NULL, fill="Aneuploid\nfraction") +
  theme_bw(base_size=10) +
  theme(panel.grid=element_blank())

ggsave(file.path(PLOT_DIR,"M1E_D_CopyKAT_CNV_fraction_heatmap.png"),
       p_heat, width=11, height=6.5, dpi=300, bg="white")

# Plot 3: CNV vs tumor-origin
plot_audit <- combined_audit %>%
  filter(!is.na(tumor_fraction_full), !is.na(aneuploid_fraction))

p_audit <- ggplot(plot_audit,
                  aes(x=tumor_fraction_full,y=aneuploid_fraction,
                      shape=patient_id,size=n_tested)) +
  geom_point(alpha=0.8) +
  geom_vline(xintercept=c(0.60,0.80), linetype=2) +
  geom_hline(yintercept=c(0.30,0.60), linetype=2) +
  geom_text(aes(label=broad_cluster), nudge_y=0.035,
            size=3, check_overlap=TRUE) +
  coord_cartesian(xlim=c(0,1), ylim=c(0,1)) +
  labs(title="CNV evidence versus tumor-origin enrichment",
       subtitle="Patient-specific hepatocyte/epithelial states",
       x="Tumor fraction in full cluster population",
       y="CopyKAT aneuploid fraction",
       shape="Patient", size="Cells tested") +
  theme_bw(base_size=11) +
  theme(panel.grid.minor=element_blank())

ggsave(file.path(PLOT_DIR,"M1E_D_CNV_vs_tumor_origin_audit.png"),
       p_audit, width=9, height=7, dpi=300, bg="white")

pass_like <- c("PASS","PASS_prediction_recovered_after_late_error",
               "REUSED_EXISTING_M1E_C_RESULT")
n_pass <- sum(status_df$status %in% pass_like, na.rm=TRUE)

writeLines(c(
  "VASCAPE-HCC M1E-D POSTPROCESS HOTFIX",
  paste0("Completed: ", Sys.time()),
  paste0("Usable CopyKAT patients in status file: ", n_pass, "/5"),
  "No CopyKAT analysis was rerun.",
  "Fixed broad_cluster character/integer mismatch."
), file.path(BASE_DIR,"M1E_D_REPORT.txt"))

cat("\n============================================================\n")
cat("M1E-D COMPLETE\n")
cat("============================================================\n")
cat("CopyKAT was NOT rerun.\n")
cat("Usable patients in status file:", n_pass, "/5\n")
cat("Combined audit rows:", nrow(combined_audit), "\n")
cat("Output:", BASE_DIR, "\n")
