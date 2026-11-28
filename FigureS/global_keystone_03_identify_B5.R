#!/usr/bin/env Rscript

# Score and rank keystoneness in the largest connected component.
# Keystone A and B2 are retained for the archived MGE test family.

options(stringsAsFactors = FALSE, digits = 17, scipen = 999)
suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
})
work_dir <- Sys.getenv("GLOBAL_KEYSTONE_WORK_DIR", unset = ".")

g_all <- readRDS(file.path(work_dir, "GLOBAL_STRICT_RMT_BHFDR_network_igraph.rds"))
stopifnot(inherits(g_all, "igraph"), vcount(g_all) == 3308L, ecount(g_all) == 72503L,
          !is_directed(g_all), !anyDuplicated(V(g_all)$name))
deg_all <- degree(g_all, loops = FALSE)
edge_names <- names(deg_all)[deg_all > 0]
g_edge <- induced_subgraph(g_all, edge_names)
comp <- components(g_edge)
lcc_component <- which.max(comp$csize)
lcc_names <- names(comp$membership)[comp$membership == lcc_component]
g <- induced_subgraph(g_edge, lcc_names)
stopifnot(vcount(g) == 2772L, all(degree(g) > 0))

rho <- as.numeric(E(g)$rho)
stopifnot(all(is.finite(rho)), all(rho > 0))
edge_distance <- 1 / abs(rho)
node_degree <- degree(g, loops = FALSE)
node_bc <- betweenness(g, directed = FALSE, normalized = TRUE, weights = edge_distance)
node_cc <- closeness(g, mode = "all", normalized = TRUE, weights = edge_distance)

set.seed(20261002)
lv <- cluster_louvain(g, weights = E(g)$abs_rho)
modules <- membership(lv)
modules <- modules[V(g)$name]

# Exact old Zi/Pi definitions: binary topology with weighted-Louvain modules.
adj <- as_adjacency_matrix(g, sparse = FALSE, attr = NULL)
storage.mode(adj) <- "double"
within_degree <- numeric(vcount(g)); names(within_degree) <- V(g)$name
zi <- numeric(vcount(g)); names(zi) <- V(g)$name
pi <- numeric(vcount(g)); names(pi) <- V(g)$name
fallback <- logical(vcount(g)); names(fallback) <- V(g)$name
for (m in sort(unique(modules))) {
  idx <- which(modules == m)
  within_degree[idx] <- rowSums(adj[idx, idx, drop = FALSE])
  s <- sd(within_degree[idx])
  if (length(idx) <= 1L || !is.finite(s) || s == 0) {zi[idx] <- 0; fallback[idx] <- TRUE}
  else zi[idx] <- (within_degree[idx] - mean(within_degree[idx])) / s
}
for (i in seq_len(vcount(g))) {
  nbr <- which(adj[i, ] > 0)
  kis <- table(modules[nbr])
  pi[i] <- 1 - sum((as.numeric(kis) / node_degree[i])^2)
}
role <- ifelse(zi > 2.5 & pi > .62, "Network hub",
        ifelse(zi > 2.5 & pi <= .62, "Module hub",
        ifelse(zi <= 2.5 & pi > .62, "Connector", "Peripheral")))
keystone_a <- role != "Peripheral"

d_scaled <- (node_degree - min(node_degree)) / diff(range(node_degree))
bc_scaled <- (node_bc - min(node_bc)) / diff(range(node_bc))
score <- (d_scaled + (1 - bc_scaled)) / 2
nominal_b2 <- ceiling(vcount(g) * .02)
nominal_b5 <- ceiling(vcount(g) * .05)
cut_b2 <- sort(score, decreasing = TRUE)[nominal_b2]
cut_b5 <- sort(score, decreasing = TRUE)[nominal_b5]
b2 <- score >= cut_b2
b5 <- score >= cut_b5
stopifnot(all(b2 <= b5))

metrics <- data.table(
  MAG = V(g)$name,
  Degree = as.integer(node_degree[V(g)$name]),
  BC = as.numeric(node_bc[V(g)$name]),
  CC = as.numeric(node_cc[V(g)$name]),
  Louvain_module = as.integer(modules[V(g)$name]),
  Within_module_degree = as.numeric(within_degree[V(g)$name]),
  Zi = as.numeric(zi[V(g)$name]), Pi = as.numeric(pi[V(g)$name]),
  Role = role, Keystone_A = keystone_a,
  D_scaled = as.numeric(d_scaled[V(g)$name]), BC_scaled = as.numeric(bc_scaled[V(g)$name]),
  reverse_BC_scaled = 1 - as.numeric(bc_scaled[V(g)$name]),
  keystoneness_score = as.numeric(score[V(g)$name]),
  Keystoneness_rank = as.integer(rank(-score[V(g)$name], ties.method = "min")),
  Keystone_B2 = as.logical(b2[V(g)$name]), Keystone_B5 = as.logical(b5[V(g)$name]),
  Zi_fallback = fallback[V(g)$name]
)
candidate_metrics <- fread(file.path(work_dir, "GLOBAL_MAG_abundance_occurrence_metrics.csv"), showProgress = FALSE)
metrics <- merge(metrics, candidate_metrics[, .(MAG, mean_RA_pct, occurrence_n, occurrence_pct)], by = "MAG", all.x = TRUE, sort = FALSE)
setorder(metrics, -keystoneness_score, MAG)

fwrite(metrics, file.path(work_dir, "GLOBAL_relaxed_all_LCC_topology_keystoneness.csv"))
fwrite(metrics[Keystone_B5 == TRUE], file.path(work_dir, "GLOBAL_relaxed_KeystoneB_top5pct.csv"))
