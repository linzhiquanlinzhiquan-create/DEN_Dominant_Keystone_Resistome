# Input columns contain the analysis ID, MAG ID, fixed group, report flag and
# four MAG-level outcomes. Report = 1 selects the analysis to write to the CSV.
# Betweenness centrality was normalized within each connected
# component of the undirected, unweighted ARG-sharing network

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript effect_size_resampling.R traits.tsv results.csv", call. = FALSE)
}
if (file.exists(args[[2L]])) stop("Output already exists.", call. = FALSE)

metric_columns <- c("Participation", "Shared_ARG_MGE_carrier", "ARG_sharing_degree",
                    "ARG_sharing_betweenness")
metric_labels <- c("Participation", "Shared ARG-MGE carrier", "ARG-sharing Degree",
                   "ARG-sharing Betweenness")
metric_scales <- c("Proportion", "Proportion", "Mean node degree", "Mean node betweenness")

traits <- read.delim(args[[1L]], check.names = FALSE, quote = "", comment.char = "",
                     colClasses = c("character", "character", "integer", "integer",
                                    rep("numeric", length(metric_columns))))
stopifnot(identical(names(traits), c("Analysis", "MAG", "KeystoneB5", "Report", metric_columns)),
          !anyNA(traits), all(nzchar(traits$Analysis)), all(nzchar(traits$MAG)),
          all(traits$KeystoneB5 %in% 0:1), all(traits$Report %in% 0:1))

analyses <- lapply(split(traits, traits$Analysis), function(d) {
  d[order(d$MAG, method = "radix"), , drop = FALSE]
})
stopifnot(length(analyses) * length(metric_columns) == 60L)
reference <- analyses[[1L]]
group <- reference$KeystoneB5 == 1L
n_b5 <- sum(group)
n_others <- sum(!group)
stopifnot(n_b5 == 139L, n_others == 2605L, !anyDuplicated(reference$MAG))

report <- vapply(analyses, function(d) {
  stopifnot(identical(d$MAG, reference$MAG),
            identical(d$KeystoneB5, reference$KeystoneB5), length(unique(d$Report)) == 1L)
  d$Report[[1L]] == 1L
}, logical(1))
stopifnot(sum(report) == 1L)

x <- do.call(cbind, lapply(analyses, function(d) as.matrix(d[, metric_columns])))
stopifnot(all(is.finite(x)))
mean_b5 <- colMeans(x[group, , drop = FALSE])
mean_others <- colMeans(x[!group, , drop = FALSE])
delta <- mean_b5 - mean_others

# Shuffle the group labels while preserving both sample sizes. With sizes fixed,
# a larger B5 sum corresponds to a larger mean difference.
n_permutations <- 20000L
permutation_seed <- 20262019L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(permutation_seed)

observed_sum <- colSums(x[group, , drop = FALSE])
exceedances <- integer(ncol(x))
for (i in seq_len(n_permutations)) {
  permuted_group <- sample(group, length(group))
  permuted_sum <- colSums(x[permuted_group, , drop = FALSE])
  exceedances <- exceedances + (permuted_sum >= observed_sum - 1e-13)
}
permutation_p <- (exceedances + 1) / (n_permutations + 1)
bh_p <- p.adjust(permutation_p, method = "BH")

selected <- which(rep(report, each = length(metric_columns)))
results <- data.frame(
  Metric = metric_labels,
  Scale = metric_scales,
  "N KeystoneB5" = n_b5,
  "N Others" = n_others,
  "KeystoneB5 mean/proportion" = unname(mean_b5[selected]),
  "Others mean/proportion" = unname(mean_others[selected]),
  "Delta (B5 - Others)" = unname(delta[selected]),
  "Empirical P" = unname(permutation_p[selected]),
  "BH-adjusted P" = unname(bh_p[selected]),
  check.names = FALSE
)
write.csv(results, args[[2L]], row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("Permutations %d (seed %d). BH correction across %d tests.\n",
            n_permutations, permutation_seed, length(permutation_p)))
