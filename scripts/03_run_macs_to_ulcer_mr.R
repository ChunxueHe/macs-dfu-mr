# ============================================================================
# 03_run_macs_to_ulcer_mr.R
#
# Primary analysis: genetically predicted mild autonomous cortisol secretion
# (MACS) -> lower-limb ulcer.
#
# Exposure instruments are produced by 01_prepare_macs_gwas.R.
# Outcome is the GWAS Catalog download GCST90476218.
# ============================================================================

source("config/project_config.R")
source(file.path(DIRS$code, "00_common_helpers.R"))

required_packages(c("data.table", "TwoSampleMR"))
assert_file(
  file.path(DIRS$intermediate, "macs_instruments_clumped.tsv"),
  "clumped MACS exposure instruments"
)
assert_file(PATHS$ulcer_catalog, "GWAS Catalog lower-limb-ulcer outcome")

exposure <- prepare_exposure_for_twosamplemr(
  file.path(DIRS$intermediate, "macs_instruments_clumped.tsv"),
  phenotype_label = "Mild autonomous cortisol secretion"
)
outcome <- read_catalog_outcome_for_snps(
  PATHS$ulcer_catalog,
  unique(exposure$SNP),
  phenotype_label = "Lower-limb ulcer (GCST90476218)"
)

catalog_raw <- attr(outcome, "catalog_raw")
if (!is.null(catalog_raw)) {
  data.table::fwrite(
    catalog_raw,
    file.path(DIRS$intermediate, "macs_to_GCST90476218_catalog_matched_raw.tsv"),
    sep = "\t"
  )
}

output_prefix <- file.path(DIRS$results, "macs_to_GCST90476218")
mr_bundle <- run_mr_bundle(exposure, outcome, output_prefix)

summary <- data.frame(
  analysis = "MACS -> GCST90476218 lower-limb ulcer",
  exposure_instruments = length(unique(exposure$SNP)),
  outcome_matched_rows = length(unique(outcome$SNP)),
  harmonised_snps = nrow(mr_bundle$harmonised),
  primary_method = "Inverse-variance weighted (IVW)",
  catalog_se_priority = "standard_error > 95% CI > p-value",
  stringsAsFactors = FALSE
)
write_tsv(summary, file.path(DIRS$results, "macs_to_GCST90476218_summary.tsv"))
write_session_info(file.path(DIRS$logs, "03_run_macs_to_ulcer_mr_sessionInfo.txt"))

message("MACS -> GCST90476218 MR complete. Harmonised SNPs: ",
        nrow(mr_bundle$harmonised))
