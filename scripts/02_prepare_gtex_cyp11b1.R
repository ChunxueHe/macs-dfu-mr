# ============================================================================
# 02_prepare_gtex_cyp11b1.R
#
# Purpose
#   Prepare the adrenal-gland CYP11B1 eQTL exposure from GTEx v10 and perform
#   local EUR-LD clumping.
#
# Processing steps
#   1. Read GTEx v10 adrenal gland significant eQTL pairs.
#   2. Join eGenes to obtain the official gene symbol.
#   3. Parse the GRCh38 variant_id into chromosome, position, REF and ALT.
#   4. Map GRCh38 positions to dbSNP155 rsIDs.
#   5. Filter to CYP11B1, ma_samples >= 50 and P < 5e-5.
#   6. Clump with the local EUR LD reference panel.
# ============================================================================

source("config/project_config.R")
source(file.path(DIRS$code, "00_common_helpers.R"))

required_packages(c("data.table", "arrow", "dplyr", "ieugwasr"))
assert_file(PATHS$gtex_adrenal_qtl, "GTEx adrenal significant eQTL parquet")
assert_file(PATHS$gtex_adrenal_egenes, "GTEx adrenal eGenes file")
assert_ld_panel(PATHS$ld_bfile)

egenes <- data.table::fread(
  PATHS$gtex_adrenal_egenes,
  showProgress = TRUE,
  check.names = FALSE
)
needed_egenes <- c("gene_id", "gene_name")
if (!all(needed_egenes %in% names(egenes))) {
  stop("GTEx eGenes file is missing: ",
       paste(setdiff(needed_egenes, names(egenes)), collapse = ", "),
       call. = FALSE)
}

gene_map <- unique(egenes[
  gene_name == PARAMS$gtex_gene,
  .(gene_id, gene_name)
])
gene_map[, gene_id_base := sub("\\..*$", "", gene_id)]
if (nrow(gene_map) == 0) {
  stop("No eGenes entry was found for ", PARAMS$gtex_gene, ".", call. = FALSE)
}

# Use Arrow predicate pushdown so that only the target gene is collected from
# the potentially very large parquet dataset.
qtl_dataset <- arrow::open_dataset(PATHS$gtex_adrenal_qtl, format = "parquet")
qtl <- qtl_dataset |>
  dplyr::filter(.data$gene_id %in% gene_map$gene_id) |>
  dplyr::select(
    gene_id, variant_id, af, ma_samples, ma_count,
    pval_nominal, slope, slope_se
  ) |>
  dplyr::collect()
qtl <- data.table::as.data.table(qtl)

# Some GTEx exports differ in whether Ensembl version suffixes are present.
# If the exact-ID query returned no rows, retry using the version-free ID.
if (nrow(qtl) == 0) {
  qtl_dataset_all <- arrow::open_dataset(PATHS$gtex_adrenal_qtl, format = "parquet")
  qtl <- qtl_dataset_all |>
    dplyr::select(
      gene_id, variant_id, af, ma_samples, ma_count,
      pval_nominal, slope, slope_se
    ) |>
    dplyr::collect()
  qtl <- data.table::as.data.table(qtl)
  qtl[, gene_id_base := sub("\\..*$", "", gene_id)]
  qtl <- qtl[gene_id_base %in% gene_map$gene_id_base]
}

if (nrow(qtl) == 0) {
  stop("No adrenal CYP11B1 eQTL pairs were found in the GTEx parquet file.",
       call. = FALSE)
}

qtl[, gene_id_base := sub("\\..*$", "", gene_id)]
qtl <- merge(
  qtl,
  gene_map[, .(gene_id_base, gene_name)],
  by = "gene_id_base",
  all.x = TRUE
)

# GTEx variant_id format is chrN_position_REF_ALT_b38. No liftover is needed
# because the source coordinates are already GRCh38; variants not matching the
# expected GRCh38 format are excluded rather than silently converted.
variant_parts <- data.table::tstrsplit(qtl$variant_id, "_", fixed = TRUE)
if (length(variant_parts) < 5) {
  stop("GTEx variant_id does not contain the expected five underscore-separated fields.",
       call. = FALSE)
}
qtl[, `:=`(
  CHR = normalise_chr(sub("^chr", "", variant_parts[[1]], ignore.case = TRUE)),
  POS = as.integer(variant_parts[[2]]),
  REF = toupper(as.character(variant_parts[[3]])),
  ALT = toupper(as.character(variant_parts[[4]])),
  BUILD = as.character(variant_parts[[5]])
)]

qtl <- qtl[
  BUILD == "b38" &
    CHR %in% c(as.character(1:22), "X") &
    nchar(REF) == 1L & nchar(ALT) == 1L &
    REF %in% c("A", "C", "G", "T") & ALT %in% c("A", "C", "G", "T") &
    is.finite(POS) & is.finite(pval_nominal) &
    pval_nominal > 0 & pval_nominal < PARAMS$gtex_p_threshold &
    is.finite(slope) & is.finite(slope_se) & slope_se > 0 &
    is.finite(af) & af > 0 & af < 1 &
    is.finite(ma_samples) & ma_samples >= PARAMS$gtex_min_ma_samples
]

if (nrow(qtl) == 0) {
  stop("No CYP11B1 eQTL passed the GTEx filters.", call. = FALSE)
}

qtl[, `:=`(
  effect_allele.exposure = ALT,
  other_allele.exposure = REF,
  beta.exposure = as.numeric(slope),
  se.exposure = as.numeric(slope_se),
  pval.exposure = as.numeric(pval_nominal),
  eaf.exposure = as.numeric(af),
  exposure = paste(PARAMS$gtex_tissue, PARAMS$gtex_gene, sep = "::")
)]

mapped <- map_grch38_positions_to_rsid(qtl, chr_col = "CHR", pos_col = "POS")
mapped[, SNP := normalise_rsid(SNP)]
data.table::setorder(mapped, pval.exposure, SNP)
mapped <- mapped[!duplicated(SNP)]
mapped[, F_stat := (beta.exposure / se.exposure)^2]

write_tsv(
  mapped[, .(
    SNP, CHR, POS, REF, ALT, effect_allele.exposure,
    other_allele.exposure, beta.exposure, se.exposure,
    pval.exposure, eaf.exposure, ma_samples, F_stat,
    gene_id_base, gene_name, variant_id
  )],
  file.path(DIRS$intermediate, "gtex_adrenal_CYP11B1_candidates_rsid.tsv")
)

clump_input <- unique(mapped[, .(
  rsid = SNP,
  pval = pval.exposure,
  id = "Adrenal_CYP11B1"
)])

clumped_ids <- ieugwasr::ld_clump(
  dat = clump_input,
  clump_kb = PARAMS$clump_kb,
  clump_r2 = PARAMS$clump_r2,
  clump_p = PARAMS$gtex_p_threshold,
  bfile = PATHS$ld_bfile,
  plink_bin = PATHS$plink_bin
)

gtex_instruments <- mapped[SNP %in% clumped_ids$rsid]
data.table::setorder(gtex_instruments, pval.exposure, SNP)
if (nrow(gtex_instruments) == 0) {
  stop("GTEx CYP11B1 clumping returned zero instruments.", call. = FALSE)
}

write_tsv(
  gtex_instruments[, .(
    SNP, CHR, POS, REF, ALT, effect_allele.exposure,
    other_allele.exposure, beta.exposure, se.exposure,
    pval.exposure, eaf.exposure, ma_samples, F_stat,
    gene_id_base, gene_name, variant_id
  )],
  file.path(DIRS$intermediate, "gtex_adrenal_CYP11B1_instruments_clumped.tsv")
)

summary <- data.frame(
  item = c(
    "gtex_gene", "gtex_tissue", "genome_build", "qtl_rows_after_filters",
    "unique_rsid_candidates", "clumped_instruments", "p_threshold",
    "min_ma_samples", "clump_kb", "clump_r2", "ld_population"
  ),
  value = c(
    PARAMS$gtex_gene, PARAMS$gtex_tissue, PARAMS$genome_build,
    nrow(qtl), nrow(mapped), nrow(gtex_instruments),
    PARAMS$gtex_p_threshold, PARAMS$gtex_min_ma_samples,
    PARAMS$clump_kb, PARAMS$clump_r2, PARAMS$ld_population
  ),
  stringsAsFactors = FALSE
)
write_tsv(summary, file.path(DIRS$results, "gtex_CYP11B1_preparation_summary.tsv"))
write_session_info(file.path(DIRS$logs, "02_prepare_gtex_cyp11b1_sessionInfo.txt"))

message("GTEx CYP11B1 preparation complete. Clumped instruments: ",
        nrow(gtex_instruments))
