#!/usr/bin/env Rscript

# Compare MGE traits in the global largest connected component.
# Place the five archived input files in GLOBAL_KEYSTONE_TRAITS_DIR (default: current directory).

options(stringsAsFactors = FALSE, digits = 17, scipen = 999, warn = 1)
suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(phylolm)
})

work_dir <- Sys.getenv("GLOBAL_KEYSTONE_WORK_DIR", unset = ".")
traits_dir <- Sys.getenv("GLOBAL_KEYSTONE_TRAITS_DIR", unset = ".")
paths <- list(
  New_LCC = file.path(work_dir, "GLOBAL_relaxed_all_LCC_topology_keystoneness.csv"),
  Frozen_traits = file.path(traits_dir, "GLOBAL_Keystone_mobile_traits.csv"),
  New_proximity = file.path(traits_dir, "Table2_MAG_MGE_ARG_proximity_traits.csv"),
  Master = file.path(traits_dir, "MAG_master_table_6332.csv"),
  Tree = file.path(traits_dir, "gcMeta_6281_bacterial_midpoint_rooted.nwk"),
  Known_skipped = file.path(traits_dir, "RGI_plus_skipped_MAGs.csv")
)
missing <- names(paths)[!vapply(paths, file.exists, logical(1))]
if (length(missing)) stop("Missing required input(s): ", paste(missing, collapse = ", "), call. = FALSE)

lcc <- fread(paths$New_LCC, showProgress = FALSE)
frozen <- fread(paths$Frozen_traits, showProgress = FALSE)
proximity <- fread(paths$New_proximity, showProgress = FALSE)
master <- fread(paths$Master, showProgress = FALSE)
skipped <- fread(paths$Known_skipped, showProgress = FALSE)
phy <- read.tree(paths$Tree)

required <- list(
  New_LCC = c("MAG", "Degree", "BC", "Zi", "Pi", "keystoneness_score", "Keystone_A", "Keystone_B2", "Keystone_B5"),
  Frozen = c("MAG", "MGE_count", "MGE_density", "MGE_ARG_count"),
  Proximity = c("MAG", "MGE_associated_ARG_count", "MGE_associated_ARG_count_Tn80_sens"),
  Master = c("Genome", "Completeness", "Genome_size")
)
for (nm in names(required)) {
  obj <- switch(nm, New_LCC = lcc, Frozen = frozen, Proximity = proximity, Master = master)
  absent <- setdiff(required[[nm]], names(obj))
  if (length(absent)) stop(nm, " lacks: ", paste(absent, collapse = ", "), call. = FALSE)
}
stopifnot(nrow(lcc) == 2772L, uniqueN(lcc$MAG) == 2772L,
          nrow(frozen) == 6332L, uniqueN(frozen$MAG) == 6332L,
          nrow(proximity) == 6281L, uniqueN(proximity$MAG) == 6281L,
          sum(proximity$MGE_associated_ARG_count) == 821L,
          Ntip(phy) == 6281L, is.rooted(phy), !anyDuplicated(phy$tip.label),
          all(lcc$Keystone_B2 <= lcc$Keystone_B5),
          sum(lcc$Keystone_A) == 107L, sum(lcc$Keystone_B2) == 56L, sum(lcc$Keystone_B5) == 139L)

master_cov <- master[, .(MAG = as.character(Genome), Completeness = as.numeric(Completeness), Genome_size_bp = as.numeric(Genome_size))]
source_audit <- lcc[, .(MAG, In_LCC = TRUE)]
source_audit[, `:=`(
  in_frozen_traits = MAG %in% frozen$MAG,
  in_new_proximity = MAG %in% proximity$MAG,
  in_master_covariates = MAG %in% master_cov$MAG,
  in_phylogeny = MAG %in% phy$tip.label,
  known_archaea_or_missing_genome = MAG %in% skipped$MAG
)]
source_audit[, eligible := in_frozen_traits & in_new_proximity & in_master_covariates & in_phylogeny]
source_audit[, exclusion_reason := fifelse(eligible, "", fifelse(known_archaea_or_missing_genome,
  "KNOWN_ARCHAEA_OR_MISSING_GENOME", "UNEXPLAINED_SOURCE_OR_ID_MISMATCH"))]
if (source_audit[!eligible & !known_archaea_or_missing_genome, .N] > 0L)
  stop("Unexplained LCC source/tree/covariate mismatch", call. = FALSE)

analysis <- lcc[MAG %in% source_audit[eligible == TRUE, MAG], .(
  MAG, Degree, BC, CC, Zi, Pi, Role, keystoneness_score, Keystone_A, Keystone_B2, Keystone_B5)]
analysis <- merge(analysis, frozen[, .(MAG, MGE_count = as.numeric(MGE_count), MGE_density = as.numeric(MGE_density),
                                       MGE_ARG_count_OLD = as.numeric(MGE_ARG_count))], by = "MAG", all.x = TRUE, sort = FALSE)
analysis <- merge(analysis, proximity[, .(MAG,
  MGE_associated_ARG_count_NEW = as.numeric(MGE_associated_ARG_count),
  MGE_associated_ARG_count_Tn80_sens_SOURCE = as.numeric(MGE_associated_ARG_count_Tn80_sens))],
  by = "MAG", all.x = TRUE, sort = FALSE)
analysis <- merge(analysis, master_cov, by = "MAG", all.x = TRUE, sort = FALSE)
analysis[, In_LCC := TRUE]
setorder(analysis, MAG)
traits <- c("MGE_count", "MGE_density", "MGE_ARG_count_OLD", "MGE_associated_ARG_count_NEW")
if (anyNA(analysis[, c(traits, "Completeness", "Genome_size_bp"), with = FALSE])) stop("NA in eligible analysis data", call. = FALSE)
if (analysis[, any(unlist(.SD) < 0), .SDcols = traits] || any(analysis$Genome_size_bp <= 0)) stop("Invalid negative trait or genome size", call. = FALSE)
fwrite(analysis, file.path(work_dir, "GLOBAL_relaxed_LCC_mobile_traits_analysis_table.csv"))

comparison_map <- c(A = "Keystone_A", B2 = "Keystone_B2", B5 = "Keystone_B5")
comparison_labels <- c(A = "Keystone_A_vs_Other_LCC", B2 = "Keystone_B2_vs_Other_LCC", B5 = "Keystone_B5_vs_Other_LCC")
rank_biserial <- function(x, y) {
  n1 <- length(x); n2 <- length(y)
  r <- rank(c(x, y), ties.method = "average")
  u1 <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  2 * u1 / (n1 * n2) - 1
}

# Keep all 3 definitions x 4 traits in each archived BH correction family.
wilcox_rows <- list()
wi <- 1L
for (def in names(comparison_map)) {
  mask <- analysis[[comparison_map[[def]]]]
  for (trait in traits) {
    x <- analysis[[trait]][mask]; y <- analysis[[trait]][!mask]
    wt <- suppressWarnings(wilcox.test(x, y, alternative = "two.sided", exact = FALSE, correct = TRUE))
    wilcox_rows[[wi]] <- data.table(Comparison = comparison_labels[[def]], Definition = def, Trait = trait,
      n_Keystone = length(x), n_Other_LCC = length(y), Median_Keystone = median(x), Median_Other_LCC = median(y),
      Wilcoxon_W = unname(wt$statistic), Wilcoxon_raw_P = wt$p.value, r_rb = rank_biserial(x, y))
    wi <- wi + 1L
  }
}
wilcox_tbl <- rbindlist(wilcox_rows)
wilcox_tbl[, Wilcoxon_BH_P := p.adjust(Wilcoxon_raw_P, "BH")]

keep <- intersect(phy$tip.label, analysis$MAG)
stopifnot(length(keep) == nrow(analysis))
phy_sub <- drop.tip(phy, setdiff(phy$tip.label, keep))
d_base <- analysis[match(phy_sub$tip.label, MAG)]
stopifnot(identical(d_base$MAG, phy_sub$tip.label))
d_base[, log10_Genome_size := log10(Genome_size_bp)]
extract_group <- function(fit) {
  co <- summary(fit)$coefficients
  term <- grep("^GroupKeystone$", rownames(co), value = TRUE)
  if (length(term) != 1L) stop("Cannot identify GroupKeystone coefficient", call. = FALSE)
  pcol <- grep("^p", colnames(co), ignore.case = TRUE, value = TRUE)[1L]
  if (is.na(pcol)) pcol <- colnames(co)[ncol(co)]
  c(beta = unname(co[term, "Estimate"]), P = unname(co[term, pcol]))
}
pgls_rows <- list()
pi <- 1L
for (def in names(comparison_map)) {
  d <- copy(d_base)
  d[, Group := factor(ifelse(get(comparison_map[[def]]), "Keystone", "Other_LCC"), levels = c("Other_LCC", "Keystone"))]
  for (trait in traits) {
    d[, Y := log1p(get(trait))]
    dm <- as.data.frame(d); rownames(dm) <- dm$MAG
    fit_base <- phylolm(Y ~ Group + Completeness, data = dm, phy = phy_sub, model = "lambda")
    fit_adj <- phylolm(Y ~ Group + Completeness + log10_Genome_size, data = dm, phy = phy_sub, model = "lambda")
    bt <- extract_group(fit_base); at <- extract_group(fit_adj)
    pgls_rows[[pi]] <- data.table(Comparison = comparison_labels[[def]], Definition = def, Trait = trait,
      PGLS_n = nrow(d), PGLS_beta = bt[["beta"]], PGLS_raw_P = bt[["P"]], PGLS_lambda = fit_base$optpar,
      Adjusted_PGLS_n = nrow(d), Adjusted_beta = at[["beta"]], Adjusted_raw_P = at[["P"]], Adjusted_lambda = fit_adj$optpar,
      transformation = "log1p(response)", base_model = "log1p(response) ~ Group + Completeness",
      adjusted_model = "log1p(response) ~ Group + Completeness + log10(Genome_size_bp)",
      group_reference = "Other_LCC", group_coefficient = "GroupKeystone")
    pi <- pi + 1L
  }
}
pgls_tbl <- rbindlist(pgls_rows)
pgls_tbl[, PGLS_BH_P := p.adjust(PGLS_raw_P, "BH")]
pgls_tbl[, Adjusted_BH_P := p.adjust(Adjusted_raw_P, "BH")]

statistics <- merge(wilcox_tbl, pgls_tbl, by = c("Comparison", "Definition", "Trait"), sort = FALSE)
statistics[, `:=`(def_order__ = match(Definition, names(comparison_map)), trait_order__ = match(Trait, traits))]
setorder(statistics, def_order__, trait_order__)
statistics[, c("def_order__", "trait_order__") := NULL]
setcolorder(statistics, c("Comparison", "Definition", "Trait", "n_Keystone", "n_Other_LCC", "Median_Keystone", "Median_Other_LCC",
  "Wilcoxon_W", "Wilcoxon_raw_P", "Wilcoxon_BH_P", "r_rb", "PGLS_n", "PGLS_beta", "PGLS_raw_P", "PGLS_BH_P", "PGLS_lambda",
  "Adjusted_PGLS_n", "Adjusted_beta", "Adjusted_raw_P", "Adjusted_BH_P", "Adjusted_lambda", "transformation", "base_model", "adjusted_model",
  "group_reference", "group_coefficient"))

fwrite(statistics, file.path(work_dir, "GLOBAL_relaxed_LCC_Keystone_mobile_traits_statistics.csv"))
