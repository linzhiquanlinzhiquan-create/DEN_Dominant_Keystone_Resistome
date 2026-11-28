#!/usr/bin/env Rscript

# Estimate the RMT cutoff and build the global RMT + BH-FDR network.

options(stringsAsFactors = FALSE, digits = 17, scipen = 999)
suppressPackageStartupMessages(library(igraph))

work_dir <- Sys.getenv("GLOBAL_KEYSTONE_WORK_DIR", unset = ".")
project_lib <- Sys.getenv("GLOBAL_KEYSTONE_R_LIBRARY", unset = "R_library")
if (dir.exists(project_lib)) .libPaths(c(project_lib, .libPaths()))
stopifnot(requireNamespace("RMThreshold", quietly = TRUE), packageVersion("RMThreshold") == "1.1")

# Required by the non-interactive plotting helper in RMThreshold 1.1.
chosen <- "none"

run_rmt <- function(mat, interval = NULL) {
  scratch <- tempfile("rmt_")
  dir.create(scratch)
  previous_dir <- getwd()
  devices <- grDevices::dev.list()
  counter <- 0L
  previous_options <- options(device = function(...) {
    counter <<- counter + 1L
    grDevices::png(filename = sprintf("device_%03d.png", counter), ...)
  })
  on.exit({
    for (device in setdiff(grDevices::dev.list(), devices)) grDevices::dev.off(device)
    options(previous_options)
    setwd(previous_dir)
    unlink(scratch, recursive = TRUE)
  }, add = TRUE)
  setwd(scratch)
  RMThreshold::rm.get.threshold(
    mat, nr.thresholds = 51L, unfold.method = "gaussian", dist.method = "LL",
    discard.outliers = TRUE, discard.zeros = TRUE, min.mat.dim = 40,
    interval = interval, interactive = FALSE, plot.comp = FALSE, save.fit = FALSE,
    plot.spacing = FALSE, wait.seconds = 0
  )
}

first_crossing <- function(scan) {
  delta <- scan$dist.Expon - scan$dist.Wigner
  previous <- delta[-length(delta)]
  current <- delta[-1L]
  hits <- which(is.finite(previous) & is.finite(current) & previous < 0 & current >= 0) + 1L
  if (!length(hits)) stop("No Wigner-to-exponential crossover was found", call. = FALSE)
  hits[1L]
}

rho <- readRDS(file.path(work_dir, "GLOBAL_relaxed_Spearman_rho_matrix.rds"))
stopifnot(is.matrix(rho), identical(dim(rho), c(3308L, 3308L)), isSymmetric(rho),
          all(is.finite(rho)), all(diag(rho) == 1))
coarse <- run_rmt(rho)
idx <- first_crossing(coarse)
bracket <- coarse$tested.thresholds[c(idx - 1L, idx)]
stopifnot(all(is.finite(bracket)), diff(bracket) > 0)
refined <- run_rmt(rho, interval = bracket)
s_rmt <- refined$tested.thresholds[first_crossing(refined)]
stopifnot(is.finite(s_rmt), s_rmt > 0, s_rmt <= 1)
writeLines(sprintf("RMT threshold = %.17g", s_rmt), file.path(work_dir, "GLOBAL_RMT_threshold.txt"))

metrics <- read.csv(file.path(work_dir, "GLOBAL_MAG_abundance_occurrence_metrics.csv"))
pairs <- readRDS(file.path(work_dir, "GLOBAL_relaxed_Spearman_pairwise_with_BHFDR.rds"))
stopifnot(identical(metrics$MAG, rownames(rho)), nrow(pairs) == choose(nrow(metrics), 2L))
edges <- pairs[pairs$abs_rho >= s_rmt & pairs$BH_adjusted_p < 0.05, , drop = FALSE]
vertices <- data.frame(name = metrics$MAG, mean_RA_percent = metrics$mean_RA_pct,
                       occurrence_n = metrics$occurrence_n, occurrence_fraction = metrics$occurrence_fraction)
network <- graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
write.csv(edges, file.path(work_dir, "GLOBAL_STRICT_RMT_BHFDR_network_edges.csv"), row.names = FALSE)
saveRDS(network, file.path(work_dir, "GLOBAL_STRICT_RMT_BHFDR_network_igraph.rds"))
