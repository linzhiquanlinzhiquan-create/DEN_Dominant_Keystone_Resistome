#!/usr/bin/env Rscript

# Fit Pagel's lambda PGLS for DNB versus nonDNB bacterial MAGs.
# Rscript 02_DNB_vs_nonDNB_PGLS.R [analysis_table.csv] [output_dir] [rooted_tree.nwk]

options(stringsAsFactors = FALSE, warn = 1, scipen = 999)

args <- commandArgs(trailingOnly = TRUE)
data_file <- if (length(args) >= 1L) args[[1L]] else "DNB_nonDNB_analysis_table.csv"
output_dir <- if (length(args) >= 2L) args[[2L]] else "."
tree_file <- if (length(args) >= 3L) args[[3L]] else "gcMeta_6281_bacterial_midpoint_rooted.nwk"

if (!requireNamespace("ape", quietly = TRUE)) stop("ape is not installed")
if (!requireNamespace("phylolm", quietly = TRUE)) stop("phylolm is not installed")
if (!file.exists(tree_file)) stop("Rooted tree not found: ", tree_file)

dat_all <- read.csv(data_file, check.names = FALSE, stringsAsFactors = FALSE)
required <- c("Genome", "DNB_status", "ARG_count", "ARG_density", "Completeness", "Genome_size")
if (!all(required %in% names(dat_all))) stop("Analysis table lacks required columns")
if (anyDuplicated(dat_all$Genome)) stop("Duplicated Genome IDs in analysis table")
if (!all(dat_all$DNB_status %in% c("DNB", "nonDNB"))) stop("Unexpected DNB_status values")

tree <- ape::read.tree(tree_file)
if (!ape::is.rooted(tree)) stop("Use the midpoint-rooted bacterial tree")
if (anyDuplicated(tree$tip.label)) stop("Duplicated tree tip labels")
if (is.null(tree$edge.length)) stop("Tree has no edge lengths")
if (anyNA(tree$edge.length) || any(!is.finite(tree$edge.length))) stop("Tree edge lengths contain NA/Inf")
if (any(tree$edge.length < 0)) stop("Tree has negative edge lengths")

missing_tree_data <- setdiff(tree$tip.label, dat_all$Genome)
if (length(missing_tree_data)) stop("Tree tips missing from analysis table: ", length(missing_tree_data))

pgls_dat <- dat_all[match(tree$tip.label, dat_all$Genome), , drop = FALSE]
if (!identical(tree$tip.label, pgls_dat$Genome)) stop("Data order does not match tree tip order")
if (!setequal(tree$tip.label, pgls_dat$Genome)) stop("Tree-data Genome sets do not match")

numeric_cols <- c("ARG_count", "ARG_density", "Completeness", "Genome_size")
for (nm in numeric_cols) {
  pgls_dat[[nm]] <- as.numeric(pgls_dat[[nm]])
  if (anyNA(pgls_dat[[nm]]) || any(!is.finite(pgls_dat[[nm]]))) stop(nm, " has NA/Inf")
}
if (any(pgls_dat$ARG_count < 0) || any(pgls_dat$ARG_density < 0) ||
    any(pgls_dat$Genome_size <= 0) || any(pgls_dat$Completeness < 0)) {
  stop("Invalid negative/non-positive model values")
}

pgls_dat$DNBStatus <- factor(pgls_dat$DNB_status, levels = c("nonDNB", "DNB"))
pgls_dat$log_ARG_density <- log1p(pgls_dat$ARG_density)
pgls_dat$log_ARG_count <- log1p(pgls_dat$ARG_count)
pgls_dat$log10_Genome_size <- log10(pgls_dat$Genome_size)
rownames(pgls_dat) <- pgls_dat$Genome

tree_model <- tree

models <- list(
  ARG_density_primary = log_ARG_density ~ DNBStatus + Completeness,
  ARG_density_genome_size_sensitivity = log_ARG_density ~ DNBStatus + Completeness + log10_Genome_size,
  ARG_count = log_ARG_count ~ DNBStatus + Completeness + log10_Genome_size
)

extract_lambda <- function(fit) {
  candidates <- list(fit$optpar, fit$lambda, fit$param["lambda"])
  for (x in candidates) {
    if (!is.null(x) && length(x) && is.finite(as.numeric(x)[1])) return(as.numeric(x)[1])
  }
  NA_real_
}

extract_r2 <- function(summary_fit, name) {
  x <- summary_fit[[name]]
  if (is.null(x) || !length(x)) NA_real_ else as.numeric(x)[1]
}

all_rows <- list()
key_rows <- list()

for (model_name in names(models)) {
  formula <- models[[model_name]]
  fit <- phylolm::phylolm(formula, data = pgls_dat, phy = tree_model, model = "lambda")
  s <- summary(fit)
  co <- as.data.frame(s$coefficients, stringsAsFactors = FALSE)
  co$Term <- rownames(co)
  rownames(co) <- NULL
  if (!all(c("Estimate", "StdErr", "t.value", "p.value") %in% names(co))) {
    stop("Unexpected phylolm coefficient columns: ", paste(names(co), collapse = ","))
  }
  df_resid <- length(pgls_dat$Genome) - nrow(co)
  crit <- qt(0.975, df = df_resid)
  lambda <- extract_lambda(fit)
  aic <- AIC(fit)
  r2 <- extract_r2(s, "r.squared")
  adj_r2 <- extract_r2(s, "adj.r.squared")
  rows <- data.frame(
    Model = model_name,
    Formula = paste(deparse(formula), collapse = " "),
    Outcome = ifelse(grepl("density", model_name), "log1p_ARG_density", "log1p_ARG_count"),
    Term = co$Term,
    Estimate = co$Estimate,
    SE = co$StdErr,
    t = co$t.value,
    P = co$p.value,
    CI95_low = co$Estimate - crit * co$StdErr,
    CI95_high = co$Estimate + crit * co$StdErr,
    N = nrow(pgls_dat),
    Lambda = lambda,
    AIC = aic,
    R2 = r2,
    Adjusted_R2 = adj_r2,
    stringsAsFactors = FALSE
  )
  all_rows[[model_name]] <- rows
  key <- rows[rows$Term == "DNBStatusDNB", , drop = FALSE]
  if (nrow(key) != 1L) stop("DNBStatusDNB coefficient missing or duplicated in ", model_name)
  key_rows[[model_name]] <- key
}

all_coeff <- do.call(rbind, all_rows)
key_coeff <- do.call(rbind, key_rows)
rownames(all_coeff) <- NULL
rownames(key_coeff) <- NULL
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(all_coeff, file.path(output_dir, "PGLS_all_coefficients.csv"), row.names = FALSE, na = "NA")
write.csv(key_coeff, file.path(output_dir, "PGLS_DNBStatus_key_results.csv"), row.names = FALSE, na = "NA")
