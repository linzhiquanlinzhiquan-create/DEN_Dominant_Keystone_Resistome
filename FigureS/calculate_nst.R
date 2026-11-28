#!/usr/bin/env Rscript

# Calculate Bray-Curtis NST, bootstrap summaries, and Jaccard sensitivity for Fig. S3.
# Run from FigureS/FigS3 with the feature-by-sample CSVs beside this script.
# Rscript 02_calculate_nst.R Bacteria [input.csv] [output-dir]
# Rscript 02_calculate_nst.R ARG [input.csv] [output-dir]

args <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) >= 1L) match.arg(args[[1L]], c("Bacteria", "ARG")) else "Bacteria"
default_input <- switch(dataset, Bacteria = "NCM_Bacteria.csv", ARG = "CARD_AROshortName_RPKM.csv")
input_file <- if (length(args) >= 2L) args[[2L]] else default_input
output_dir <- if (length(args) >= 3L) args[[3L]] else "."
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

abundance <- read.csv(input_file, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
abundance[] <- lapply(abundance, as.numeric)
if (any(abundance < 0, na.rm = TRUE)) stop("Negative abundance values detected.", call. = FALSE)
abundance <- abundance[rowSums(abundance, na.rm = TRUE) > 0, , drop = FALSE]
comm <- as.data.frame(t(abundance))
comm_rel <- vegan::decostand(comm, method = "total", MARGIN = 1)
group <- data.frame(Group = rep(paste0("Denitrifying_", dataset), nrow(comm_rel)),
                    row.names = rownames(comm_rel))

set.seed(12345)
bray <- NST::tNST(
  comm = comm_rel, group = group, meta.group = NULL, meta.com = NULL,
  dist.method = "bray", abundance.weighted = TRUE, rand = 1000,
  output.rand = TRUE, nworker = 4, LB = FALSE, null.model = "PF",
  dirichlet = TRUE, between.group = FALSE, SES = TRUE, RC = TRUE,
  transform.method = NULL
)

prefix <- paste0(dataset, "_NST_")
bray_prefix <- if (dataset == "Bacteria") paste0(prefix, "Bray_") else prefix
write.csv(bray$index.grp, file.path(output_dir, paste0(bray_prefix, "summary.csv")), row.names = FALSE)

set.seed(12345)
boot <- NST::nst.boot(
  nst.result = bray, group = group, rand = 999, trace = TRUE,
  two.tail = FALSE, out.detail = TRUE, between.group = FALSE,
  nworker = 4, SES = TRUE, RC = TRUE
)
write.csv(boot$summary, file.path(output_dir, paste0(bray_prefix, "bootstrap_summary.csv")), row.names = FALSE)

set.seed(12345)
jaccard <- NST::tNST(
  comm = comm_rel, group = group, meta.group = NULL, meta.com = NULL,
  dist.method = "jaccard", abundance.weighted = FALSE, rand = 1000,
  output.rand = FALSE, nworker = 4, null.model = "PF",
  between.group = FALSE, SES = TRUE, RC = TRUE
)
write.csv(jaccard$index.grp, file.path(output_dir, paste0(prefix, "Jaccard_sensitivity.csv")), row.names = FALSE)
