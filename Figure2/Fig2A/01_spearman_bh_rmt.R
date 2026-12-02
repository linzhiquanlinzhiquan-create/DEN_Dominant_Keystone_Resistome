input_file <- Sys.getenv("FIG2A_ABUNDANCE_FILE", unset = "tax_table_genus.csv")
out_dir <- "correlation"
dir.create(out_dir, showWarnings = FALSE)

abundance <- as.matrix(read.csv(input_file, row.names = 1, check.names = FALSE))
stopifnot(is.numeric(abundance), ncol(abundance) > 0L)

top <- head(order(rowSums(abundance, na.rm = TRUE), decreasing = TRUE), 500L)
abundance <- abundance[top, , drop = FALSE]

prevalence <- rowSums(abundance > 0, na.rm = TRUE) / ncol(abundance)
abundance <- abundance[prevalence >= 0.40, , drop = FALSE]

spearman <- Hmisc::rcorr(t(abundance), type = "spearman")
rho <- spearman$r
raw_p <- spearman$P
pairs <- which(upper.tri(rho), arr.ind = TRUE)
tests <- data.frame(
  Genus_1 = rownames(rho)[pairs[, 1]],
  Genus_2 = colnames(rho)[pairs[, 2]],
  Spearman_rho = rho[pairs],
  P_raw = raw_p[pairs]
)
tests$P_BH <- NA_real_
tested <- is.finite(tests$P_raw)
tests$P_BH[tested] <- p.adjust(tests$P_raw[tested], method = "BH")
write.csv(rho, file.path(out_dir, "Spearman_rho.csv"))
write.csv(tests, file.path(out_dir, "Spearman_pairwise.csv"), row.names = FALSE)

# The archived Fig. 2A matrix uses the fixed cutoff and raw P values.
corr_rawp <- rho
corr_rawp[!is.finite(rho) | !is.finite(raw_p) | abs(rho) < 0.8 | raw_p > 0.01] <- 0
diag(corr_rawp) <- 0
write.csv(corr_rawp, file.path(out_dir, "corr_rawp.csv"))

fit_rmt <- function(mat) {
  # RMThreshold saves diagnostic graphics internally. Keep them in a temporary folder.
  scratch <- tempfile("fig2a_rmt_")
  dir.create(scratch)
  previous_dir <- getwd()
  previous_devices <- grDevices::dev.list()
  previous_options <- options(device = function(...) grDevices::pdf(file = NULL))
  on.exit({
    for (device in setdiff(grDevices::dev.list(), previous_devices)) grDevices::dev.off(device)
    options(previous_options)
    setwd(previous_dir)
    unlink(scratch, recursive = TRUE)
  })
  setwd(scratch)
  invisible(capture.output(result <- RMThreshold::rm.get.threshold(
    mat, nr.thresholds = 51L, dist.method = "LL", discard.zeros = TRUE,
    interactive = FALSE, plot.comp = FALSE, save.fit = FALSE, plot.spacing = FALSE
  )))
  result
}

set.seed(20260830)
rmt <- tryCatch(fit_rmt(rho), error = function(e) {
  warning("RMT estimate unavailable: ", conditionMessage(e), call. = FALSE)
  NULL
})
if (!is.null(rmt)) {
  diagnostics <- data.frame(
    Threshold = rmt$tested.thresholds,
    Wigner_loglik = rmt$dist.Wigner,
    Exponential_loglik = rmt$dist.Expon,
    Exponential_KS_P = rmt$p.ks,
    Input_matrix_rank = rep(qr(rho)$rank, length(rmt$tested.thresholds))
  )
  delta <- diagnostics$Exponential_loglik - diagnostics$Wigner_loglik
  crossings <- which(head(delta, -1L) < 0 & tail(delta, -1L) >= 0) + 1L
  diagnostics$Selected <- seq_len(nrow(diagnostics)) %in% head(crossings, 1L)
  write.csv(diagnostics, file.path(out_dir, "RMT_diagnostics.csv"), row.names = FALSE)
  if (length(crossings)) {
    threshold <- diagnostics$Threshold[crossings[1L]]
    message("Exploratory RMT crossover: ", threshold)
    keep <- which(abs(tests$Spearman_rho) >= threshold & tests$P_BH < 0.01)
    corr_rmt <- matrix(0, nrow(rho), ncol(rho), dimnames = dimnames(rho))
    corr_rmt[pairs[keep, , drop = FALSE]] <- tests$Spearman_rho[keep]
    corr_rmt <- corr_rmt + t(corr_rmt)
    write.csv(corr_rmt, file.path(out_dir, "corr_bh_rmt.csv"))
  } else {
    warning("RMT scan found no Wigner-to-exponential crossover.", call. = FALSE)
  }
}
