#!/usr/bin/env Rscript

# Filter the global MAG abundance matrix and calculate Spearman correlations.
# Run from FigureS. Abundance values are percentages.

options(stringsAsFactors = FALSE, digits = 17, scipen = 999)
suppressPackageStartupMessages(library(data.table))

input_file <- Sys.getenv("GLOBAL_KEYSTONE_ABUNDANCE", unset = "Wastewater_relative_abundance.tsv")
work_dir <- Sys.getenv("GLOBAL_KEYSTONE_WORK_DIR", unset = ".")
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

full <- fread(input_file, check.names = FALSE, showProgress = FALSE)
stopifnot(names(full)[1L] == "MAG", nrow(full) == 6332L, ncol(full) == 956L,
          !anyDuplicated(full$MAG), !anyDuplicated(names(full)[-1L]))
abundance <- as.matrix(full[, -1L, with = FALSE])
storage.mode(abundance) <- "double"
stopifnot(all(is.finite(abundance)), all(abundance >= 0))

occurrence_n <- rowSums(abundance > 0)
metrics <- data.table(
  MAG = full$MAG,
  mean_RA_pct = rowMeans(abundance),
  occurrence_n = occurrence_n,
  occurrence_fraction = occurrence_n / ncol(abundance)
)
metrics[, occurrence_pct := 100 * occurrence_fraction]
keep <- metrics$mean_RA_pct >= 0.001 & metrics$occurrence_pct >= 20
candidate_metrics <- metrics[keep]
x <- t(abundance[keep, , drop = FALSE])
colnames(x) <- candidate_metrics$MAG
rownames(x) <- names(full)[-1L]
stopifnot(ncol(x) == 3308L, all(vapply(seq_len(ncol(x)), function(i) var(x[, i]), numeric(1)) > 0))

rc <- Hmisc::rcorr(x, type = "spearman")
rho <- rc$r
raw_p <- rc$P
diag(rho) <- 1
diag(raw_p) <- 0
stopifnot(all(is.finite(rho)), all(is.finite(raw_p)))

upper <- upper.tri(rho, diag = FALSE)
idx <- which(upper, arr.ind = TRUE)
pairs <- data.table(
  MAG1 = rownames(rho)[idx[, 1L]], MAG2 = colnames(rho)[idx[, 2L]],
  rho = rho[upper], abs_rho = abs(rho[upper]), raw_p = raw_p[upper]
)
pairs[, sign := fifelse(rho > 0, "positive", fifelse(rho < 0, "negative", "zero"))]
pairs[, BH_adjusted_p := p.adjust(raw_p, method = "BH")]

fwrite(candidate_metrics, file.path(work_dir, "GLOBAL_MAG_abundance_occurrence_metrics.csv"))
saveRDS(rho, file.path(work_dir, "GLOBAL_relaxed_Spearman_rho_matrix.rds"))
saveRDS(pairs, file.path(work_dir, "GLOBAL_relaxed_Spearman_pairwise_with_BHFDR.rds"))
