# ============================================================================
# run_pipeline.R
#
# Run order for the complete analysis. Run this file from the project root
# with Rscript after checking the paths in config/project_config.R. The
# preparation stages are kept separate so every intermediate instrument set
# can be inspected before MR is run.
#
# Step 0 (GWAS) is a shell script and is run separately:
#   bash scripts/00_generate_macs_gwas.sh
# ============================================================================

source(file.path("scripts", "01_prepare_macs_gwas.R"))
source(file.path("scripts", "02_prepare_gtex_cyp11b1.R"))
source(file.path("scripts", "03_run_macs_to_ulcer_mr.R"))
source(file.path("scripts", "04_run_cyp11b1_to_ulcer_mr.R"))
source(file.path("scripts", "06_run_cyp11b1_to_finngen_ulcer_mr.R"))
source(file.path("scripts", "07_plot_cyp11b1_forest.R"))

message("MACS and CYP11B1 MR pipeline complete.")
