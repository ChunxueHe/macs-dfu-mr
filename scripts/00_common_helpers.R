# ============================================================================
# 00_common_helpers.R
#
# Shared functions used by the MACS and GTEx preparation scripts and the
# two-sample MR scripts. This file contains no analysis commands by itself.
# ============================================================================

required_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Install the following R packages before running this script: ",
      paste(missing, collapse = ", "), call. = FALSE
    )
  }
  invisible(TRUE)
}

normalise_chr <- function(x) {
  x <- sub("^chr", "", as.character(x), ignore.case = TRUE)
  x[x %in% c("23", "X", "x")] <- "X"
  x
}

normalise_rsid <- function(x) {
  x <- as.character(x)
  x[!grepl("^rs", x, ignore.case = TRUE)] <- paste0("rs", x[!grepl("^rs", x, ignore.case = TRUE)])
  x
}

# Map GRCh38 chromosome/position pairs to dbSNP155 rsIDs. The local GWAS and
# GTEx files do not use the same variant identifier format, so position-based
# mapping is performed once in a common, explicit function.
map_grch38_positions_to_rsid <- function(dat, chr_col = "CHR", pos_col = "POS") {
  required_packages(c(
    "data.table", "GenomicRanges", "BSgenome",
    "SNPlocs.Hsapiens.dbSNP155.GRCh38"
  ))
  stopifnot(chr_col %in% names(dat), pos_col %in% names(dat))

  snplocs <- get("SNPlocs.Hsapiens.dbSNP155.GRCh38",
                 envir = asNamespace("SNPlocs.Hsapiens.dbSNP155.GRCh38"))

  x <- data.table::as.data.table(dat)
  x[, CHR_KEY := normalise_chr(get(chr_col))]
  x[, POS_KEY := as.integer(get(pos_col))]
  x <- x[CHR_KEY %in% c(as.character(1:22), "X") & is.finite(POS_KEY)]

  pieces <- lapply(split(x, x$CHR_KEY), function(one_chr) {
    if (nrow(one_chr) == 0) return(NULL)

    # SNPlocs uses chromosome names without the 'chr' prefix.
    query <- GenomicRanges::GRanges(
      seqnames = one_chr$CHR_KEY,
      ranges = IRanges::IRanges(one_chr$POS_KEY, one_chr$POS_KEY)
    )
    # snpsByOverlaps is the BSgenome generic; the SNPlocs package supplies
    # the method for the dbSNP155 object.
    hits <- BSgenome::snpsByOverlaps(snplocs, query)
    if (length(hits) == 0) return(NULL)

    hit_df <- as.data.frame(hits, stringsAsFactors = FALSE)
    id_col <- intersect(c("RefSNP_id", "SNP_id"), names(hit_df))[1]
    if (is.na(id_col)) {
      stop("The dbSNP155 SNPlocs object has no recognizable rsID column.",
           call. = FALSE)
    }

    map <- data.table::data.table(
      CHR_KEY = as.character(hit_df$seqnames),
      POS_KEY = as.integer(hit_df$start),
      SNP = normalise_rsid(hit_df[[id_col]])
    )

    # A genomic position can have multiple dbSNP records. For this analysis,
    # keep one deterministic ID per position and retain the original alleles
    # in the source data for later harmonisation.
    map <- unique(map, by = c("CHR_KEY", "POS_KEY"))
    data.table::merge.data.table(one_chr, map,
                                 by = c("CHR_KEY", "POS_KEY"),
                                 all = FALSE)
  })

  pieces <- Filter(Negate(is.null), pieces)
  if (length(pieces) == 0) {
    stop("No GRCh38 positions could be mapped to dbSNP155 rsIDs.", call. = FALSE)
  }
  data.table::rbindlist(pieces, use.names = TRUE, fill = TRUE)
}

# Standard-error recovery for the GWAS Catalog outcome. The preferred source
# is standard_error. Some catalog exports leave that column empty; in that
# case, the code uses the reported 95% CI, then p-value as a documented
# fallback. The source used for each SNP is retained in se_source.
derive_catalog_se <- function(dt) {
  dt <- data.table::as.data.table(dt)
  dt[, beta.outcome := log(as.numeric(odds_ratio))]
  dt[, se.outcome := as.numeric(standard_error)]
  dt[, se_source := "standard_error"]

  use_ci <- !is.finite(se.outcome) | se.outcome <= 0
  dt[use_ci & is.finite(ci_lower) & is.finite(ci_upper) &
       ci_lower > 0 & ci_upper > 0,
     `:=`(
       se.outcome = (log(as.numeric(ci_upper)) - log(as.numeric(ci_lower))) /
         (2 * stats::qnorm(0.975)),
       se_source = "95%_CI"
     )]

  use_p <- !is.finite(se.outcome) | se.outcome <= 0
  dt[use_p & is.finite(p_value) & p_value > 0 & p_value < 1 &
       is.finite(beta.outcome) & beta.outcome != 0,
     `:=`(
       se.outcome = abs(beta.outcome) /
         stats::qnorm(p_value / 2, lower.tail = FALSE),
       se_source = "p_value"
     )]
  dt
}

format_or_result <- function(mr_result) {
  out <- data.table::as.data.table(mr_result)
  out[, `:=`(
    OR = exp(b),
    OR_lower = exp(b - 1.96 * se),
    OR_upper = exp(b + 1.96 * se)
  )]
  out
}

write_session_info <- function(path) {
  writeLines(capture.output(sessionInfo()), con = path)
  invisible(path)
}

prepare_exposure_for_twosamplemr <- function(path, phenotype_label) {
  required_packages(c("data.table", "TwoSampleMR"))
  x <- data.table::fread(path, check.names = FALSE, showProgress = FALSE)
  needed <- c(
    "SNP", "beta.exposure", "se.exposure", "effect_allele.exposure",
    "other_allele.exposure", "eaf.exposure", "pval.exposure"
  )
  if (!all(needed %in% names(x))) {
    stop("Exposure file is missing: ",
         paste(setdiff(needed, names(x)), collapse = ", "), call. = FALSE)
  }

  x <- x[, .(
    SNP = as.character(SNP),
    beta = as.numeric(beta.exposure),
    se = as.numeric(se.exposure),
    effect_allele = as.character(effect_allele.exposure),
    other_allele = as.character(other_allele.exposure),
    eaf = as.numeric(eaf.exposure),
    pval = as.numeric(pval.exposure),
    phenotype = phenotype_label
  )]
  TwoSampleMR::format_data(
    x, type = "exposure", snp_col = "SNP", beta_col = "beta",
    se_col = "se", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", eaf_col = "eaf",
    pval_col = "pval", phenotype_col = "phenotype"
  )
}

read_catalog_outcome_for_snps <- function(path, snps, phenotype_label) {
  required_packages(c("data.table", "TwoSampleMR"))
  header <- names(data.table::fread(
    path, nrows = 0, check.names = FALSE, showProgress = FALSE
  ))
  required <- c(
    "rsid", "effect_allele", "other_allele", "odds_ratio",
    "standard_error", "effect_allele_frequency", "p_value",
    "ci_upper", "ci_lower"
  )
  if (!all(required %in% header)) {
    stop("GWAS Catalog outcome is missing: ",
         paste(setdiff(required, header), collapse = ", "), call. = FALSE)
  }

  out <- data.table::fread(
    path, select = required, check.names = FALSE, showProgress = TRUE
  )
  out[, SNP := normalise_rsid(rsid)]
  out <- out[SNP %in% snps]
  out <- out[
    is.finite(as.numeric(odds_ratio)) & as.numeric(odds_ratio) > 0 &
      is.finite(as.numeric(p_value)) & as.numeric(p_value) > 0 &
      as.numeric(p_value) <= 1
  ]
  out[, `:=`(
    effect_allele = toupper(as.character(effect_allele)),
    other_allele = toupper(as.character(other_allele)),
    eaf = as.numeric(effect_allele_frequency),
    pval = as.numeric(p_value)
  )]
  out <- derive_catalog_se(out)
  out <- out[
    nchar(effect_allele) == 1L & nchar(other_allele) == 1L &
      effect_allele %in% c("A", "C", "G", "T") &
      other_allele %in% c("A", "C", "G", "T") &
      is.finite(beta.outcome) & is.finite(se.outcome) & se.outcome > 0
  ]

  # Keep the most informative row if an exported catalog file contains a
  # duplicate rsID. The selected row is the one with the smallest P value.
  data.table::setorder(out, pval, SNP)
  out <- out[!duplicated(SNP)]

  formatted <- TwoSampleMR::format_data(
    out[, .(
      SNP, beta = beta.outcome, se = se.outcome,
      effect_allele, other_allele, eaf, pval,
      phenotype = phenotype_label
    )],
    type = "outcome", snp_col = "SNP", beta_col = "beta",
    se_col = "se", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", eaf_col = "eaf",
    pval_col = "pval", phenotype_col = "phenotype"
  )
  attr(formatted, "catalog_raw") <- out
  formatted
}

read_finngen_outcome_for_snps <- function(path, snps, phenotype_label) {
  required_packages(c("data.table", "TwoSampleMR"))
  out <- data.table::fread(path, check.names = FALSE, showProgress = TRUE)
  required <- c("rsids", "alt", "ref", "beta", "sebeta", "pval", "af_alt")
  if (!all(required %in% names(out))) {
    stop("FinnGen outcome is missing: ",
         paste(setdiff(required, names(out)), collapse = ", "), call. = FALSE)
  }
  out[, SNP := normalise_rsid(rsids)]
  out <- out[SNP %in% snps]
  out <- out[
    is.finite(beta) & is.finite(sebeta) & sebeta > 0 &
      is.finite(pval) & pval > 0 & pval <= 1
  ]
  out[, `:=`(
    effect_allele = toupper(as.character(alt)),
    other_allele = toupper(as.character(ref)),
    eaf = as.numeric(af_alt)
  )]
  data.table::setorder(out, pval, SNP)
  out <- out[!duplicated(SNP)]
  TwoSampleMR::format_data(
    out[, .(
      SNP, beta = as.numeric(beta), se = as.numeric(sebeta),
      effect_allele, other_allele, eaf, pval,
      phenotype = phenotype_label
    )],
    type = "outcome", snp_col = "SNP", beta_col = "beta",
    se_col = "se", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", eaf_col = "eaf",
    pval_col = "pval", phenotype_col = "phenotype"
  )
}

run_mr_bundle <- function(exposure_dat, outcome_dat, output_prefix) {
  required_packages(c("data.table", "TwoSampleMR"))
  harmonised <- data.table::as.data.table(TwoSampleMR::harmonise_data(
    exposure_dat = exposure_dat,
    outcome_dat = outcome_dat,
    action = 2
  ))
  harmonised <- harmonised[mr_keep == TRUE]
  if (nrow(harmonised) < 2) {
    stop("Fewer than two harmonised SNPs remain; MR is not reliable.", call. = FALSE)
  }
  data.table::fwrite(harmonised, paste0(output_prefix, "_harmonised.tsv"), sep = "\t")

  methods <- c(
    "mr_ivw", "mr_egger_regression", "mr_weighted_median",
    "mr_weighted_mode", "mr_simple_mode"
  )
  mr_result <- TwoSampleMR::mr(harmonised, method_list = methods)
  mr_result <- format_or_result(mr_result)
  data.table::fwrite(mr_result, paste0(output_prefix, "_mr.tsv"), sep = "\t")

  if (nrow(harmonised) >= 3) {
    heterogeneity <- TwoSampleMR::mr_heterogeneity(harmonised)
    pleiotropy <- TwoSampleMR::mr_pleiotropy_test(harmonised)
    loo <- TwoSampleMR::mr_leaveoneout(harmonised)
  } else {
    heterogeneity <- data.frame(note = "Not calculated: fewer than 3 SNPs")
    pleiotropy <- data.frame(note = "Not calculated: fewer than 3 SNPs")
    loo <- data.frame(note = "Not calculated: fewer than 3 SNPs")
  }
  data.table::fwrite(heterogeneity, paste0(output_prefix, "_heterogeneity.tsv"), sep = "\t")
  data.table::fwrite(pleiotropy, paste0(output_prefix, "_pleiotropy.tsv"), sep = "\t")
  data.table::fwrite(loo, paste0(output_prefix, "_leaveoneout.tsv"), sep = "\t")

  invisible(list(
    harmonised = harmonised, mr = mr_result,
    heterogeneity = heterogeneity, pleiotropy = pleiotropy,
    leaveoneout = loo
  ))
}
