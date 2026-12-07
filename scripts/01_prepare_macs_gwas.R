# ============================================================================
# 01_prepare_macs_gwas.R
#
# Purpose
#   Prepare the local MACS WGS GWAS as a two-sample-MR exposure and perform
#   local EUR-LD clumping.
#
# Source
#   gwas_reproduction/CY_CS_GWAS.PHENO.glm.logistic.hybrid (see 00_generate_macs_gwas.sh)
#
# Key decisions
#   1. The PLINK2 output contains more than one TEST. Only TEST == "ADD" is
#      used, because this is the standard additive GWAS result.
#   2. The GWAS was generated on GRCh38. Variants are mapped to dbSNP155
#      GRCh38 by chromosome and position.
#   3. The effect allele is PLINK2 A1; the other allele is inferred from REF
#      and ALT. Variants whose A1 is not REF or ALT are excluded.
#   4. Clumping is local, using reference/LD/EUR.
# ============================================================================

source("config/project_config.R")
source(file.path(DIRS$code, "00_common_helpers.R"))

required_packages(c("data.table", "ieugwasr"))
assert_file(PATHS$macs_gwas, "MACS PLINK2 GWAS")
assert_ld_panel(PATHS$ld_bfile)

gwas_header <- names(data.table::fread(
  PATHS$macs_gwas, nrows = 0, check.names = FALSE, showProgress = FALSE
))

chrom_col <- if ("#CHROM" %in% gwas_header) "#CHROM" else "CHROM"
required_cols <- c(
  chrom_col, "POS", "REF", "ALT", "A1", "A1_FREQ", "OR",
  "LOG(OR)_SE", "P", "TEST"
)
missing_cols <- setdiff(required_cols, gwas_header)
if (length(missing_cols) > 0) {
  stop("MACS GWAS is missing columns: ", paste(missing_cols, collapse = ", "),
       call. = FALSE)
}

gwas <- data.table::fread(
  PATHS$macs_gwas,
  select = required_cols,
  check.names = FALSE,
  showProgress = TRUE
)

source_n <- nrow(gwas)
additive <- gwas[TEST == "ADD"]
additive_n <- nrow(additive)

additive[, `:=`(
  CHR = normalise_chr(get(chrom_col)),
  POS = as.integer(POS),
  REF = toupper(as.character(REF)),
  ALT = toupper(as.character(ALT)),
  effect_allele.exposure = toupper(as.character(A1)),
  pval.exposure = as.numeric(P),
  beta.exposure = log(as.numeric(OR)),
  se.exposure = as.numeric(`LOG(OR)_SE`),
  eaf.exposure = as.numeric(A1_FREQ)
)]

# PLINK2 reports the tested allele in A1. The non-tested allele is found from
# the REF/ALT pair instead of assuming that A1 always equals ALT.
additive[, other_allele.exposure := data.table::fifelse(
  effect_allele.exposure == ALT, REF,
  data.table::fifelse(effect_allele.exposure == REF, ALT, NA_character_)
)]

is_snv <- nchar(additive$REF) == 1L & nchar(additive$ALT) == 1L &
  additive$REF %in% c("A", "C", "G", "T") &
  additive$ALT %in% c("A", "C", "G", "T")

additive <- additive[
  is_snv &
    effect_allele.exposure %in% c("A", "C", "G", "T") &
    other_allele.exposure %in% c("A", "C", "G", "T") &
    is.finite(POS) & is.finite(pval.exposure) &
    pval.exposure > 0 & pval.exposure < PARAMS$macs_p_threshold &
    is.finite(beta.exposure) & is.finite(se.exposure) & se.exposure > 0 &
    is.finite(eaf.exposure) & eaf.exposure > 0 & eaf.exposure < 1
]

position_n <- nrow(additive)
write_tsv(
  additive[, .(CHR, POS, REF, ALT, effect_allele.exposure,
               other_allele.exposure, beta.exposure, se.exposure,
               pval.exposure, eaf.exposure, TEST)],
  file.path(DIRS$intermediate, "macs_significant_additive_positions.tsv")
)

# dbSNP155 GRCh38 mapping is done after the P-value and SNV filters to avoid
# loading unnecessary variants into the annotation step.
mapped <- map_grch38_positions_to_rsid(additive, chr_col = "CHR", pos_col = "POS")
mapped[, SNP := normalise_rsid(SNP)]
mapped <- mapped[!duplicated(SNP)]
mapped[, F_stat := (beta.exposure / se.exposure)^2]

rsid_n <- nrow(mapped)
write_tsv(
  mapped[, .(SNP, CHR, POS, REF, ALT, effect_allele.exposure,
            other_allele.exposure, beta.exposure, se.exposure,
            pval.exposure, eaf.exposure, F_stat)],
  file.path(DIRS$intermediate, "macs_significant_rsid.tsv")
)

clump_input <- unique(mapped[, .(
  rsid = SNP,
  pval = pval.exposure,
  id = "MACS"
)])

clumped_ids <- ieugwasr::ld_clump(
  dat = clump_input,
  clump_kb = PARAMS$clump_kb,
  clump_r2 = PARAMS$clump_r2,
  clump_p = PARAMS$macs_p_threshold,
  bfile = PATHS$ld_bfile,
  plink_bin = PATHS$plink_bin
)

macs_instruments <- mapped[SNP %in% clumped_ids$rsid]
data.table::setorder(macs_instruments, pval.exposure, SNP)

if (nrow(macs_instruments) == 0) {
  stop("MACS clumping returned zero instruments.", call. = FALSE)
}

write_tsv(
  macs_instruments[, .(
    SNP, CHR, POS, effect_allele.exposure, other_allele.exposure,
    beta.exposure, se.exposure, pval.exposure, eaf.exposure, F_stat
  )],
  file.path(DIRS$intermediate, "macs_instruments_clumped.tsv")
)

summary <- data.frame(
  item = c(
    "source_rows", "test_ADD_rows", "significant_valid_SNV_rows",
    "dbSNP155_rsid_rows", "clumped_instruments", "p_threshold",
    "clump_kb", "clump_r2", "genome_build", "ld_population"
  ),
  value = c(
    source_n, additive_n, position_n, rsid_n, nrow(macs_instruments),
    PARAMS$macs_p_threshold, PARAMS$clump_kb, PARAMS$clump_r2,
    PARAMS$genome_build, PARAMS$ld_population
  ),
  stringsAsFactors = FALSE
)
write_tsv(summary, file.path(DIRS$results, "macs_preparation_summary.tsv"))
write_session_info(file.path(DIRS$logs, "01_prepare_macs_gwas_sessionInfo.txt"))

message("MACS preparation complete. Clumped instruments: ",
        nrow(macs_instruments))
