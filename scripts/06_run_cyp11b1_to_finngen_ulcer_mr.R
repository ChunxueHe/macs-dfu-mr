# ============================================================================
# 06_run_cyp11b1_to_finngen_ulcer_mr.R
#
# Replication analysis:
#   adrenal CYP11B1 expression -> FinnGen R13 lower-limb ulcer
#
# This analysis reuses the clumped adrenal CYP11B1 instruments from the
# primary GWAS-Catalog-outcome analysis.
# ============================================================================

source("config/project_config.R")
source(file.path(DIRS$code, "00_common_helpers.R"))

required_packages(c("data.table", "TwoSampleMR"))
assert_file(
  file.path(DIRS$intermediate, "gtex_adrenal_CYP11B1_instruments_clumped.tsv"),
  "clumped GTEx adrenal CYP11B1 exposure instruments"
)
assert_file(PATHS$ulcer_finngen, "FinnGen lower-limb-ulcer outcome")

exposure <- prepare_exposure_for_twosamplemr(
  file.path(DIRS$intermediate, "gtex_adrenal_CYP11B1_instruments_clumped.tsv"),
  phenotype_label = "Adrenal CYP11B1 expression"
)
outcome <- read_finngen_outcome_for_snps(
  PATHS$ulcer_finngen,
  unique(exposure$SNP),
  phenotype_label = "Lower-limb ulcer (FinnGen R13 L12_ULCERLOWLIMB)"
)

output_prefix <- file.path(DIRS$results, "CYP11B1_to_FinnGen_L12_ULCERLOWLIMB")
mr_bundle <- run_mr_bundle(exposure, outcome, output_prefix)

summary <- data.frame(
  analysis = "Adrenal CYP11B1 -> FinnGen lower-limb ulcer",
  exposure_instruments = length(unique(exposure$SNP)),
  outcome_matched_rows = length(unique(outcome$SNP)),
  harmonised_snps = nrow(mr_bundle$harmonised),
  primary_method = "Inverse-variance weighted (IVW)",
  role = "Replication outcome",
  stringsAsFactors = FALSE
)
write_tsv(
  summary,
  file.path(DIRS$results, "CYP11B1_to_FinnGen_L12_ULCERLOWLIMB_summary.tsv")
)
write_session_info(
  file.path(DIRS$logs, "06_run_cyp11b1_to_finngen_ulcer_mr_sessionInfo.txt")
)

message("CYP11B1 -> FinnGen lower-limb-ulcer MR complete. Harmonised SNPs: ",
        nrow(mr_bundle$harmonised))
