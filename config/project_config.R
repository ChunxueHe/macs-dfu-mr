# ============================================================================
# config/project_config.R
#
# Central configuration for the MACS and CYP11B1 two-sample MR analyses.
# All paths are relative to the project root. Edit PATHS to match the local
# directory layout before running the pipeline.
# ============================================================================

# Directory layout -----------------------------------------------------------
DIRS <- list(
  root         = ".",
  code         = "scripts",
  config       = "config",
  input        = "input",
  intermediate = "intermediate",
  results      = "results",
  logs         = "logs"
)

for (.d in DIRS[c("intermediate", "results", "logs")]) {
  if (!dir.exists(.d)) dir.create(.d, recursive = TRUE, showWarnings = FALSE)
}
rm(.d)

# Input and reference files --------------------------------------------------
PATHS <- list(
  # Local MACS GWAS produced by scripts/00_generate_macs_gwas.sh
  macs_gwas = file.path("gwas_reproduction", "CY_CS_GWAS.PHENO.glm.logistic.hybrid"),

  # GTEx v10 adrenal gland significant eQTL pairs (parquet) and eGenes table
  gtex_adrenal_qtl    = file.path("input", "gtex", "Adrenal_Gland.v10.signif_pairs.parquet"),
  gtex_adrenal_egenes = file.path("input", "gtex", "Adrenal_Gland.v10.egenes.txt.gz"),

  # Outcome 1: GWAS Catalog GCST90476218 (chronic ulcer of leg or foot, MVP)
  ulcer_catalog = file.path("input", "outcomes", "GCST90476218.tsv"),

  # Outcome 2 (replication): FinnGen R13 L12_ULCERLOWLIMB summary statistics
  ulcer_finngen = file.path("input", "outcomes", "finngen_R13_L12_ULCERLOWLIMB.tsv"),

  # Local 1000 Genomes EUR reference panel for LD clumping (PLINK bed/bim/fam
  # prefix) and the PLINK executable used by ieugwasr::ld_clump
  ld_bfile  = file.path("reference", "LD", "EUR"),
  plink_bin = "plink"
)

# Analysis parameters --------------------------------------------------------
PARAMS <- list(
  # MACS exposure: genome-wide significance threshold
  macs_p_threshold = 5e-8,

  # GTEx adrenal CYP11B1 cis-eQTL exposure
  gtex_gene           = "CYP11B1",
  gtex_tissue         = "Adrenal_Gland",
  gtex_p_threshold    = 5e-5,
  gtex_min_ma_samples = 50,

  # LD clumping (shared by both exposures)
  clump_kb = 10000,
  clump_r2 = 0.6,

  genome_build  = "GRCh38",
  ld_population = "EUR"
)

# Shared checks and output helpers -------------------------------------------
assert_file <- function(path, label) {
  if (!file.exists(path)) {
    stop(label, " not found: ", path, call. = FALSE)
  }
  invisible(path)
}

assert_ld_panel <- function(bfile) {
  needed <- paste0(bfile, c(".bed", ".bim", ".fam"))
  missing <- needed[!file.exists(needed)]
  if (length(missing) > 0) {
    stop("Local LD reference panel is incomplete. Missing: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(bfile)
}

write_tsv <- function(x, path) {
  data.table::fwrite(x, path, sep = "\t")
  invisible(path)
}
