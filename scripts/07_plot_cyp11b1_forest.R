# ============================================================================
# 07_plot_cyp11b1_forest.R
#
# Per-SNP (Wald ratio) and overall IVW forest plots for the drug-target MR of
# adrenal CYP11B1 expression, for both the primary GWAS Catalog outcome
# (GCST90476218) and the FinnGen R13 replication outcome.
#
# Inputs are the harmonised and MR tables written by run_mr_bundle() in
# 04_run_cyp11b1_to_ulcer_mr.R and 06_run_cyp11b1_to_finngen_ulcer_mr.R.
# ============================================================================

source("config/project_config.R")
source(file.path(DIRS$code, "00_common_helpers.R"))

required_packages(c("data.table", "forestploter", "grid"))
suppressPackageStartupMessages({
  library(data.table)
  library(forestploter)
  library(grid)
})

FIGDIR <- file.path(DIRS$results, "figures")
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)

make_forest <- function(harmonised_file, mr_file, outcome_label, file_stub, wide = FALSE) {
  h <- data.table::fread(harmonised_file, data.table = FALSE)
  h <- h[h$mr_keep == TRUE, , drop = FALSE]

  # Per-SNP Wald ratio with delta-method standard error.
  h$wald_b <- h$beta.outcome / h$beta.exposure
  h$wald_se <- sqrt(
    (h$se.outcome^2 / h$beta.exposure^2) +
      (h$beta.outcome^2 * h$se.exposure^2 / h$beta.exposure^4)
  )
  h$wald_p <- 2 * pnorm(-abs(h$wald_b / h$wald_se))
  h$wald_or <- exp(h$wald_b)
  h$wald_low <- exp(h$wald_b - 1.96 * h$wald_se)
  h$wald_high <- exp(h$wald_b + 1.96 * h$wald_se)

  mr <- data.table::fread(mr_file, data.table = FALSE)
  ivw <- mr[mr$method == "Inverse variance weighted", , drop = FALSE]
  stopifnot(nrow(ivw) == 1L)

  fmt_ci <- function(or, low, high) sprintf("%.2f (%.2f-%.2f)", or, low, high)
  fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3g", p))

  plot_df <- data.frame(
    SNP = c(h$SNP, "IVW (overall)"),
    `OR (95% CI)` = c(
      fmt_ci(h$wald_or, h$wald_low, h$wald_high),
      fmt_ci(ivw$OR, ivw$OR_lower, ivw$OR_upper)
    ),
    `P value` = c(fmt_p(h$wald_p), fmt_p(ivw$pval)),
    `Forest plot` = rep("", nrow(h) + 1L),
    check.names = FALSE
  )
  if (wide) {
    spacer <- function(n = nrow(h) + 1L) rep("            ", n)
    plot_df <- data.frame(
      SNP = plot_df$SNP,
      ` ` = spacer(),
      `OR (95% CI)` = plot_df$`OR (95% CI)`,
      `  ` = spacer(),
      `P value` = plot_df$`P value`,
      `   ` = spacer(),
      `Forest plot` = rep("                                  ", nrow(h) + 1L),
      check.names = FALSE
    )
  }
  plot_df$SNP <- c(paste0("  ", h$SNP), "IVW (overall)")
  is_summary <- c(rep(FALSE, nrow(h)), TRUE)

  # Machine-readable table behind the figure (per-SNP Wald ratios and IVW).
  data.table::fwrite(
    data.frame(
      outcome = outcome_label,
      row = c(h$SNP, "IVW (overall)"),
      method = c(rep("Wald ratio", nrow(h)), "Inverse variance weighted"),
      nsnp = c(rep(1L, nrow(h)), ivw$nsnp),
      b = c(h$wald_b, ivw$b),
      se = c(h$wald_se, ivw$se),
      pval = c(h$wald_p, ivw$pval),
      OR = c(h$wald_or, ivw$OR),
      CI_low = c(h$wald_low, ivw$OR_lower),
      CI_high = c(h$wald_high, ivw$OR_upper)
    ),
    file.path(FIGDIR, paste0(file_stub, "_forest_data.tsv")),
    sep = "\t"
  )

  tm <- forest_theme(
    base_size = 10.5,
    refline_lty = "solid",
    refline_col = "grey40",
    ci_lwd = 1.5,
    ci_Theight = 0.25,
    ci_pch = 15,
    ci_col = "#1F4E79",
    xaxis_cex = 0.85,
    core = list(
      padding = unit(c(5.5, 4), "mm"),
      bg_params = list(fill = "white", col = NA)
    ),
    summary_col = "#1F4E79"
  )

  max_upper <- max(c(h$wald_high, ivw$OR_upper), na.rm = TRUE)
  x_upper <- max(4, ceiling(max_upper * 1.15 * 2) / 2)
  ticks <- c(0.25, 0.5, 1, 2, 4, 8)
  ticks <- ticks[ticks <= x_upper]

  p <- forest(
    plot_df,
    est = c(h$wald_or, ivw$OR),
    lower = c(h$wald_low, ivw$OR_lower),
    upper = c(h$wald_high, ivw$OR_upper),
    sizes = c(rep(0.7, nrow(h)), 1.0),
    ci_column = if (wide) 7 else 4,
    ref_line = 1,
    x_trans = "log",
    xlim = c(0.25, x_upper),
    ticks_at = ticks,
    is_summary = is_summary,
    theme = tm
  )
  p <- add_border(p, row = 1, col = NULL, part = "header")
  p <- edit_plot(p, row = nrow(plot_df), gp = gpar(fontface = "bold"))
  p <- insert_text(
    p,
    text = outcome_label,
    row = 0,
    col = 1,
    part = "header",
    gp = gpar(fontface = "bold", fontsize = 12)
  )

  pdf(file.path(FIGDIR, paste0(file_stub, ".pdf")),
      width = if (wide) 13 else 11.5, height = if (wide) 6.2 else 4.8,
      useDingbats = FALSE)
  print(p)
  dev.off()
  png(file.path(FIGDIR, paste0(file_stub, ".png")),
      width = if (wide) 3900 else 3450, height = if (wide) 1860 else 1440,
      res = 300)
  print(p)
  dev.off()
  invisible(p)
}

make_forest(
  file.path(DIRS$results, "CYP11B1_to_GCST90476218_harmonised.tsv"),
  file.path(DIRS$results, "CYP11B1_to_GCST90476218_mr.tsv"),
  "GCST90476218 chronic ulcer of leg or foot",
  "CYP11B1_GCST90476218_lower_ulcer",
  wide = TRUE
)

make_forest(
  file.path(DIRS$results, "CYP11B1_to_FinnGen_L12_ULCERLOWLIMB_harmonised.tsv"),
  file.path(DIRS$results, "CYP11B1_to_FinnGen_L12_ULCERLOWLIMB_mr.tsv"),
  "FinnGen R13 L12_ULCERLOWLIMB",
  "CYP11B1_FinnGen_lower_ulcer"
)
