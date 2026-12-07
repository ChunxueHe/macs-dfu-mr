# ============================================================================
# requirements.R
#
# Install the R packages required by this repository. Run once from the
# project root:  Rscript requirements.R
# PLINK 2.0 (GWAS) and PLINK 1.9 (ieugwasr::ld_clump) must be installed
# separately; see README.md.
# ============================================================================

cran_packages <- c(
  "data.table",
  "TwoSampleMR",
  "ieugwasr",
  "arrow",
  "dplyr",
  "GenomicRanges",
  "forestploter"
)

bioc_packages <- c(
  "BSgenome",
  "SNPlocs.Hsapiens.dbSNP155.GRCh38"
)

install.packages(cran_packages)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(bioc_packages)
