network <- readRDS("Genus_network.rds")
scores <- read.csv("Keystoneness.csv")
stopifnot(identical(igraph::V(network)$name, scores$Genus))
adjacency <- as.matrix(igraph::as_adjacency_matrix(network, sparse = FALSE))
nodes <- seq_len(nrow(adjacency))
groups <- list(B5 = which(scores$Keystone_B5), C5 = which(scores$Keystone_C5))
sizes <- lengths(groups)
stopifnot(all(sizes > 0L), max(sizes) < length(nodes))

natural_connectivity <- function(adj) {
  eigenvalues <- eigen(adj, symmetric = TRUE, only.values = TRUE)$values
  largest <- max(eigenvalues)
  largest + log(mean(exp(eigenvalues - largest)))
}
after_removal <- function(removed) {
  keep <- setdiff(nodes, removed)
  natural_connectivity(adjacency[keep, keep, drop = FALSE])
}
baseline <- natural_connectivity(adjacency)

# Use the archived rounding sampler and seed for the full-removal endpoints.
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rounding")
set.seed(123)
sample_rounding <- function(size) {
  pool <- nodes
  removed <- integer(size)
  for (i in seq_len(size)) {
    j <- floor(runif(1) * length(pool)) + 1L
    removed[i] <- pool[j]
    pool[j] <- pool[length(pool)]
    pool <- pool[-length(pool)]
  }
  removed
}
n_sim <- 1000L
random_orders <- replicate(n_sim, sample_rounding(max(sizes)), simplify = FALSE)
random_declines <- lapply(unique(sizes), function(k) {
  baseline - vapply(random_orders, function(order) after_removal(head(order, k)), numeric(1))
})
names(random_declines) <- unique(sizes)

nc_after <- vapply(groups, after_removal, numeric(1))
observed <- baseline - nc_after
result <- data.frame(
  Group = names(groups),
  Candidate_n = sizes,
  Baseline_NC = baseline,
  NC_after_removal = nc_after,
  NC_decline = observed,
  Random_mean_decline = vapply(sizes, function(k) mean(random_declines[[as.character(k)]]), numeric(1)),
  Empirical_P = mapply(function(k, loss) {
    (1 + sum(random_declines[[as.character(k)]] >= loss - 1e-12)) / (n_sim + 1L)
  }, sizes, observed),
  Random_iterations = n_sim
)
write.csv(result, "Keystone_NC_summary.csv", row.names = FALSE)
