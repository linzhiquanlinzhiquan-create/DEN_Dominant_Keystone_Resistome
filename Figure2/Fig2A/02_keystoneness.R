input_file <- Sys.getenv("FIG2A_CORR_FILE", unset = file.path("correlation", "corr_rawp.csv"))
rho <- as.matrix(read.csv(input_file, row.names = 1, check.names = FALSE))
stopifnot(identical(rownames(rho), colnames(rho)), all(is.finite(rho)),
          isSymmetric(rho, tol = 1e-12), all(diag(rho) == 0))

pairs <- which(upper.tri(rho) & rho != 0, arr.ind = TRUE)
stopifnot(nrow(pairs) > 0L)
edges <- data.frame(
  from = rownames(rho)[pairs[, 1]],
  to = colnames(rho)[pairs[, 2]],
  distance = 1 / abs(rho[pairs])
)
network <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = rownames(rho))
degree <- igraph::degree(network, loops = FALSE)
bc <- igraph::betweenness(network, directed = FALSE, weights = igraph::E(network)$distance,
                          normalized = TRUE)
minmax <- function(x) {
  if (diff(range(x)) == 0) rep(0, length(x)) else (x - min(x)) / diff(range(x))
}

degree_scaled <- minmax(degree)
bc_scaled <- minmax(bc)
score_b <- (degree_scaled + (1 - bc_scaled)) / 2
score_c <- (degree_scaled + bc_scaled) / 2
top_n <- ceiling(0.05 * igraph::vcount(network))
top5 <- function(x) x >= sort(x, decreasing = TRUE)[top_n]
scores <- data.frame(
  Genus = igraph::V(network)$name,
  Degree = degree,
  Weighted_betweenness = bc,
  Degree_scaled = degree_scaled,
  BC_scaled = bc_scaled,
  Keystoneness_B = score_b,
  Keystoneness_C = score_c,
  Keystone_B5 = top5(score_b),
  Keystone_C5 = top5(score_c)
)
write.csv(scores, "Keystoneness.csv", row.names = FALSE)
saveRDS(network, "Genus_network.rds")
