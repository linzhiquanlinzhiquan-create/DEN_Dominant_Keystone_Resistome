options(stringsAsFactors = FALSE, scipen = 999, digits = 15)
if (!requireNamespace("ape", quietly = TRUE)) stop("Package 'ape' is required.", call. = FALSE)

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) normalizePath(args[1L], winslash = "/", mustWork = TRUE) else "."
output_dir <- if (length(args) >= 2L) normalizePath(args[2L], winslash = "/", mustWork = TRUE) else "."

tree_file <- file.path(input_dir, "phylophlan_162QC.tre")
annotation_name <- Sys.getenv(
  "FIG2C_ANNOTATION_FILE",
  unset = "Review 3-7 MAG annotation_completed_162.csv"
)
annotation_file <- file.path(input_dir, annotation_name)
pdf_file <- file.path(output_dir, "Fig2C_phylogenetic_tree_top10Phyla_smooth_nexus.pdf")
stopifnot(file.exists(tree_file), file.exists(annotation_file))

tree <- ape::read.tree(tree_file)
annotation <- read.csv(annotation_file, check.names = FALSE, fileEncoding = "UTF-8")
required_columns <- c(
  "bin", "taxonomy", "Denitrifier_type", "Total_coverage", "Total HGT events",
  "ARG-associated HGT events", "ARG_count", "MGE_counts_60_70"
)
if (!all(required_columns %in% names(annotation))) {
  stop("Missing annotation columns: ", paste(setdiff(required_columns, names(annotation)), collapse = ", "), call. = FALSE)
}
if (ape::Ntip(tree) != 162L || nrow(annotation) != 162L) stop("Expected 162 tree tips and 162 annotation rows.", call. = FALSE)
if (anyDuplicated(tree$tip.label) || anyDuplicated(annotation$bin)) stop("Tree tips and annotation bin IDs must be unique.", call. = FALSE)
if (!setequal(tree$tip.label, annotation$bin)) {
  stop("Tree tips and annotation bin IDs do not match exactly.", call. = FALSE)
}

extract_rank <- function(x, left_token, right_token) {
  pattern <- paste0(".*", left_token, "(.*?)", right_token, ".*")
  out <- sub(pattern, "\\1", x, perl = TRUE)
  if (any(out == x)) stop("Could not parse taxonomy between ", left_token, " and ", right_token, call. = FALSE)
  out
}

phylum_palette <- c(
  Pseudomonadota = "#587A99", Bacteroidota = "#C76670", Acidobacteriota = "#86B28F",
  Chloroflexota = "#C47D52", Patescibacteria = "#A34F63", Actinomycetota = "#6BA49C",
  Nitrospirota = "#D6B85A", Planctomycetota = "#AAC8CA", Armatimonadota = "#E7B38E",
  Myxococcota = "#9B6A6C", Verrucomicrobiota = "#A8C99F", KSB1 = "#7FA6D1",
  Myxococcota_A = "#C99EBB", Desulfobacterota_D = "#8A9A8F", Calditrichota = "#D29F69",
  Unclassified_Bacteria = "#BDBDBD", Gemmatimonadota = "#B6A1CF", Bdellovibrionota = "#78A6A3"
)
denitrifier_palette <- c(complete = "#00A087", partial = "#E69F00", non = "#BDBDBD")

# Top-10 phyla are determined from the complete 162-MAG annotation table.
# Ties are resolved alphabetically so that the selection is reproducible.
annotation_phylum <- extract_rank(annotation$taxonomy, "p__", "c__")
phylum_counts <- table(annotation_phylum)
phylum_rank <- names(phylum_counts)[order(-as.integer(phylum_counts), names(phylum_counts))]
top10_phyla <- head(phylum_rank, 10L)
if (!all(top10_phyla %in% names(phylum_palette))) {
  stop("A top-10 phylum is missing from the fixed palette.", call. = FALSE)
}
phylum_display_palette <- c(phylum_palette[top10_phyla], Others = "#B8BDC6")

# Nexus MAG labels follow Supplementary Table S5.
nexus_mags <- c(
  "HZ_1_bin_35", "HZ_1_bin_21", "YT_1_bin_41", "HZ_3_bin_46",
  "HZ_3_bin_8", "YT_1_bin_21", "YT_1_bin_9", "YT_1_bin_25"
)
NEXUS_LABEL_COLOR <- "#2D9BCB"
if (!all(nexus_mags %in% tree$tip.label)) {
  stop("Nexus MAGs missing from the tree: ",
       paste(setdiff(nexus_mags, tree$tip.label), collapse = ", "), call. = FALSE)
}

make_plot_data <- function(tree, annotation) {
  idx <- match(tree$tip.label, annotation$bin)
  d <- annotation[idx, , drop = FALSE]
  genus <- extract_rank(d$taxonomy, "g__", "s__")
  genus <- gsub("[^A-Za-z0-9_.-]+", "_", genus)
  phylum_raw <- extract_rank(d$taxonomy, "p__", "c__")
  phylum <- ifelse(phylum_raw %in% top10_phyla, phylum_raw, "Others")
  denitrifier <- tolower(trimws(d$Denitrifier_type))
  if (!all(phylum %in% names(phylum_display_palette))) stop("A displayed phylum is missing from the palette.", call. = FALSE)
  if (!all(denitrifier %in% names(denitrifier_palette))) stop("Unexpected Denitrifier_type value.", call. = FALSE)
  angles <- seq(97.5, 442.5, length.out = ape::Ntip(tree))
  data.frame(
    tree_order = seq_len(ape::Ntip(tree)),
    bin = d$bin,
    MAG_label = paste(d$bin, genus, sep = "_"),
    genus = genus,
    phylum_raw = phylum_raw,
    phylum = phylum,
    taxonomy = d$taxonomy,
    Denitrifier_type = denitrifier,
    Total_coverage = as.numeric(d$Total_coverage),
    Total_coverage_log10p1 = log10(as.numeric(d$Total_coverage) + 1),
    Total_HGT_events = as.numeric(d[["Total HGT events"]]),
    ARG_associated_HGT_events = as.numeric(d[["ARG-associated HGT events"]]),
    ARG_count = as.numeric(d$ARG_count),
    MGE_count = as.numeric(d$MGE_counts_60_70),
    tip_angle_deg = angles,
    phylum_color = unname(phylum_display_palette[phylum]),
    denitrifier_color = unname(denitrifier_palette[denitrifier]),
    tip_match_status = "matched",
    check.names = FALSE
  )
}

plot_data <- make_plot_data(tree, annotation)
if (any(!is.finite(as.matrix(plot_data[, c(
  "Total_coverage", "Total_coverage_log10p1", "Total_HGT_events",
  "ARG_associated_HGT_events", "ARG_count", "MGE_count", "tip_angle_deg"
)])))) stop("Non-finite plotting values detected.", call. = FALSE)
if (!all(plot_data$tip_match_status == "matched")) stop("Not all tips are matched.", call. = FALSE)
coverage_zscore <- as.numeric(scale(plot_data$Total_coverage))
if (any(!is.finite(coverage_zscore))) stop("Non-finite Total coverage Z-scores detected.", call. = FALSE)

# Page coordinates: 16 x 14 inches represented as 1152 x 1008 points.
PAGE_W <- 1152
PAGE_H <- 1008
CX <- 690
CY <- 515
R_TREE <- 180
R_LABEL_START <- 190
R_LABEL_BG_IN <- 186
R_DENIT_IN <- 300
R_DENIT_OUT <- 312
R_COVERAGE_IN <- 317
R_COVERAGE_OUT <- 329
R_HGT_IN <- R_COVERAGE_OUT
R_HGT_OUT <- 341
R_ARGHGT_IN <- R_HGT_OUT
R_ARGHGT_OUT <- 353
R_ARG_BAR_BASE <- 360
R_MGE_BAR_BASE <- 395
BAR_MAX_HEIGHT <- 30

polar_xy <- function(radius, angle_rad) cbind(CX + radius * cos(angle_rad), CY + radius * sin(angle_rad))

draw_arc <- function(radius, angle1, angle2, col = "#666666", lwd = 0.35, lty = 1) {
  if (!is.finite(radius) || radius <= 0 || !is.finite(angle1) || !is.finite(angle2)) return(invisible(NULL))
  n <- max(3L, ceiling(abs(angle2 - angle1) * radius / 3))
  aa <- seq(angle1, angle2, length.out = n)
  xy <- polar_xy(radius, aa)
  lines(xy[, 1], xy[, 2], col = col, lwd = lwd, lty = lty,
        lend = "round", ljoin = "round")
}

draw_circle <- function(radius, col = "#BDBDBD", lwd = 0.35, lty = 2) {
  aa <- seq(0, 2 * pi, length.out = 721)
  xy <- polar_xy(radius, aa)
  lines(xy[, 1], xy[, 2], col = col, lwd = lwd, lty = lty)
}

draw_sector <- function(r_inner, r_outer, center_deg, half_deg, col, border = NA, lwd = 0.2) {
  aa <- seq((center_deg - half_deg) * pi / 180, (center_deg + half_deg) * pi / 180, length.out = 8)
  outer <- polar_xy(r_outer, aa)
  inner <- polar_xy(r_inner, rev(aa))
  polygon(c(outer[, 1], inner[, 1]), c(outer[, 2], inner[, 2]), col = col, border = border, lwd = lwd)
}

map_colors <- function(x, palette, limits = range(x, finite = TRUE)) {
  if (diff(limits) == 0) return(rep(palette[length(palette)], length(x)))
  z <- (x - limits[1]) / diff(limits)
  ramp <- grDevices::colorRampPalette(palette)(256)
  ramp[pmin(256L, pmax(1L, floor(z * 255) + 1L))]
}

coverage_colors <- map_colors(pmax(-2, pmin(2, coverage_zscore)), c("#F7F7F7", "#A8DADC", "#2A6F77"), c(-2, 2))
hgt_colors <- map_colors(plot_data$Total_HGT_events, c("#FFF7EC", "#F4A582", "#B2182B"))
arg_hgt_colors <- map_colors(plot_data$ARG_associated_HGT_events, c("#F7F4F9", "#C2A5CF", "#762A83"))

# Tree geometry derived from the supplied branch lengths and the stored tip order.
n_tip <- ape::Ntip(tree)
n_total <- n_tip + tree$Nnode
edge <- tree$edge
children <- split(edge[, 2], edge[, 1])
desc_cache <- vector("list", n_total)
get_desc_tips <- function(node) {
  if (node <= n_tip) return(node)
  if (!is.null(desc_cache[[node]])) return(desc_cache[[node]])
  kids <- children[[as.character(node)]]
  desc_cache[[node]] <<- unlist(lapply(kids, get_desc_tips), use.names = FALSE)
  desc_cache[[node]]
}
for (node in seq_len(n_total)) get_desc_tips(node)

tip_angle <- plot_data$tip_angle_deg * pi / 180
node_angle <- vapply(seq_len(n_total), function(node) mean(tip_angle[get_desc_tips(node)]), numeric(1))
depth <- ape::node.depth.edgelength(tree)
max_tip_depth <- max(depth[seq_len(n_tip)])
node_radius <- depth / max_tip_depth * R_TREE
node_phylum <- vapply(seq_len(n_total), function(node) {
  tips <- get_desc_tips(node)
  p <- unique(plot_data$phylum[match(tree$tip.label[tips], plot_data$bin)])
  if (length(p) == 1L) p else NA_character_
}, character(1))
darken_color <- function(col, amount = 0.20) {
  rgb_value <- grDevices::col2rgb(col) / 255
  grDevices::rgb(rgb_value[1, ] * (1 - amount),
                 rgb_value[2, ] * (1 - amount),
                 rgb_value[3, ] * (1 - amount))
}
BRANCH_LWD <- 0.74
BRANCH_ALPHA <- 0.82
BRANCH_MIXED_COLOR <- "#4C555D"
branch_color <- function(node) {
  base_color <- if (is.na(node_phylum[node])) {
    BRANCH_MIXED_COLOR
  } else {
    darken_color(unname(phylum_display_palette[node_phylum[node]]), amount = 0.16)
  }
  grDevices::adjustcolor(base_color, alpha.f = BRANCH_ALPHA)
}

# Smooth fan-tree edge. Node radii still come from the supplied branch lengths;
# only the rendered connection changes from an orthogonal line to a soft curve.
draw_curved_edge <- function(r0, a0, r1, a1, col = BRANCH_MIXED_COLOR, lwd = BRANCH_LWD,
                             tension = 0.46) {
  if (abs(r1 - r0) < 1e-10) {
    draw_arc(r0, a0, a1, col = col, lwd = lwd)
    return(invisible(NULL))
  }
  dr <- r1 - r0
  p0 <- as.numeric(polar_xy(r0, a0))
  p3 <- as.numeric(polar_xy(r1, a1))
  p1 <- as.numeric(polar_xy(r0 + tension * dr, a0))
  p2 <- as.numeric(polar_xy(r1 - tension * dr, a1))
  n <- max(18L, ceiling((abs(dr) + abs(a1 - a0) * max(r0, r1)) / 2.5))
  tt <- seq(0, 1, length.out = n)
  uu <- 1 - tt
  xx <- uu^3 * p0[1] + 3 * uu^2 * tt * p1[1] + 3 * uu * tt^2 * p2[1] + tt^3 * p3[1]
  yy <- uu^3 * p0[2] + 3 * uu^2 * tt * p1[2] + 3 * uu * tt^2 * p2[2] + tt^3 * p3[2]
  lines(xx, yy, col = col, lwd = lwd, lend = "round", ljoin = "round")
}

# Display-only shortening; taxonomy/genus fields and the plotting-data table remain unchanged.
display_mag_labels <- sub("_Unclassified_", "_", plot_data$MAG_label, fixed = TRUE)

draw_gradient_legend <- function(x, y, width, height, palette, label, left_text, right_text) {
  text(x, y + 14, label, adj = c(0, 0.5), cex = 0.56, font = 2, col = "#222222")
  cols <- grDevices::colorRampPalette(palette)(64)
  for (i in seq_along(cols)) {
    rect(x + (i - 1) * width / length(cols), y, x + i * width / length(cols), y + height, col = cols[i], border = NA)
  }
  rect(x, y, x + width, y + height, border = "#B0B0B0", lwd = 0.3)
  text(x, y - 7, left_text, adj = c(0, 0.5), cex = 0.46, col = "#444444")
  text(x + width, y - 7, right_text, adj = c(1, 0.5), cex = 0.46, col = "#444444")
}

draw_figure <- function() {
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
  plot.window(xlim = c(0, PAGE_W), ylim = c(0, PAGE_H), asp = 1)

  angle_step <- diff(range(plot_data$tip_angle_deg)) / (n_tip - 1)
  half_step <- angle_step * 0.48

  # Pale phylum wedges behind every full radial MAG label.
  for (i in seq_len(n_tip)) {
    draw_sector(R_LABEL_BG_IN, R_DENIT_IN - 3, plot_data$tip_angle_deg[i], half_step,
                grDevices::adjustcolor(plot_data$phylum_color[i], alpha.f = 0.13), border = NA)
  }

  # Denitrifier strip and three contiguous continuous heatmap rings.
  for (i in seq_len(n_tip)) {
    a <- plot_data$tip_angle_deg[i]
    draw_sector(R_DENIT_IN, R_DENIT_OUT, a, half_step, plot_data$denitrifier_color[i], border = "white", lwd = 0.12)
    draw_sector(R_COVERAGE_IN, R_COVERAGE_OUT, a, half_step, coverage_colors[i], border = "#F1F1F1", lwd = 0.1)
    draw_sector(R_HGT_IN, R_HGT_OUT, a, half_step, hgt_colors[i], border = "#F1F1F1", lwd = 0.1)
    draw_sector(R_ARGHGT_IN, R_ARGHGT_OUT, a, half_step, arg_hgt_colors[i], border = "#F1F1F1", lwd = 0.1)
  }

  # Ring 4: separate radial bar tracks with dashed guide circles.
  draw_circle(R_ARG_BAR_BASE, col = "#BDBDBD", lty = 2)
  draw_circle(R_ARG_BAR_BASE + BAR_MAX_HEIGHT / 2, col = "#D0D0D0", lty = 2)
  draw_circle(R_ARG_BAR_BASE + BAR_MAX_HEIGHT, col = "#BDBDBD", lty = 2)
  draw_circle(R_MGE_BAR_BASE, col = "#BDBDBD", lty = 2)
  draw_circle(R_MGE_BAR_BASE + BAR_MAX_HEIGHT / 2, col = "#D0D0D0", lty = 2)
  draw_circle(R_MGE_BAR_BASE + BAR_MAX_HEIGHT, col = "#BDBDBD", lty = 2)
  arg_max <- max(plot_data$ARG_count)
  mge_max <- max(plot_data$MGE_count)
  for (i in seq_len(n_tip)) {
    if (plot_data$ARG_count[i] > 0) {
      draw_sector(R_ARG_BAR_BASE, R_ARG_BAR_BASE + BAR_MAX_HEIGHT * plot_data$ARG_count[i] / arg_max,
                  plot_data$tip_angle_deg[i], half_step * 0.82, "#F3A38E", border = NA)
    }
    if (plot_data$MGE_count[i] > 0) {
      draw_sector(R_MGE_BAR_BASE, R_MGE_BAR_BASE + BAR_MAX_HEIGHT * plot_data$MGE_count[i] / mge_max,
                  plot_data$tip_angle_deg[i], half_step * 0.82, "#86A4C1", border = NA)
    }
  }

  # Circular phylogeny: curved edges retain the original topology, angles and
  # branch-length-derived node radii; the supplied tree is not rerooted.
  for (k in seq_len(nrow(edge))) {
    parent <- edge[k, 1]
    child <- edge[k, 2]
    draw_curved_edge(node_radius[parent], node_angle[parent],
                     node_radius[child], node_angle[child],
                     col = branch_color(child), lwd = BRANCH_LWD)
  }

  # Subtle tip guides and all 162 shortened bin_genus display labels.
  for (i in seq_len(n_tip)) {
    tip_node <- match(plot_data$bin[i], tree$tip.label)
    p1 <- polar_xy(node_radius[tip_node] + 1, tip_angle[i])
    p2 <- polar_xy(R_LABEL_START - 3, tip_angle[i])
    segments(p1[1], p1[2], p2[1], p2[2], col = grDevices::adjustcolor(plot_data$phylum_color[i], alpha.f = 0.18), lwd = 0.18, lty = 3)
    anchor <- polar_xy(R_LABEL_START, tip_angle[i])
    angle_norm <- plot_data$tip_angle_deg[i] %% 360
    is_nexus <- plot_data$bin[i] %in% nexus_mags
    label_color <- if (is_nexus) NEXUS_LABEL_COLOR else "#555555"
    label_font <- if (is_nexus) 2 else 1
    if (angle_norm > 90 && angle_norm < 270) {
      text(anchor[1], anchor[2], display_mag_labels[i], srt = angle_norm + 180,
           adj = c(1, 0.5), cex = 0.50, col = label_color, font = label_font)
    } else {
      text(anchor[1], anchor[2], display_mag_labels[i], srt = angle_norm,
           adj = c(0, 0.5), cex = 0.50, col = label_color, font = label_font)
    }
  }

  # Ring labels placed in the 15-degree opening at 12 o'clock.
  ring_labels <- data.frame(
    radius = c(306, 323, 335, 347),
    label = c("Denitrifier", "Coverage Z-score", "Total HGT", "ARG-HGT")
  )
  for (i in seq_len(nrow(ring_labels))) {
    p <- polar_xy(ring_labels$radius[i], pi / 2)
    text(p[1], p[2], ring_labels$label[i], cex = 0.56, font = 2, col = "#333333")
  }

  # Bar-ring names and numeric guide values are shown in the top opening.
  arg_max <- max(plot_data$ARG_count)
  mge_max <- max(plot_data$MGE_count)
  text(CX - 6, CY + R_ARG_BAR_BASE + BAR_MAX_HEIGHT / 2, "ARG count",
       adj = c(1, 0.5), cex = 0.56, font = 2, col = "#333333")
  text(CX - 6, CY + R_MGE_BAR_BASE + BAR_MAX_HEIGHT / 2, "MGE count",
       adj = c(1, 0.5), cex = 0.56, font = 2, col = "#333333")
  for (entry in list(c(R_ARG_BAR_BASE, arg_max), c(R_MGE_BAR_BASE, mge_max))) {
    base_radius <- entry[1]
    value_max <- entry[2]
    for (fraction in c(0, 0.5, 1)) {
      tick_y <- CY + base_radius + BAR_MAX_HEIGHT * fraction
      segments(CX + 2, tick_y, CX + 5, tick_y, col = "#777777", lwd = 0.35)
      tick_value <- value_max * fraction
      tick_label <- if (abs(tick_value - round(tick_value)) < 1e-9) {
        as.character(round(tick_value))
      } else {
        format(round(tick_value, 1), trim = TRUE, nsmall = 1)
      }
      text(CX + 8, tick_y, tick_label, adj = c(0, 0.5), cex = 0.42, col = "#444444")
    }
  }

  # Left-side legends and branch-length scale, modeled after the supplied references.
  text(22, 980, "C", adj = c(0, 0.5), cex = 1.6, font = 2, col = "#111111")
  text(25, 948, "Branch length", adj = c(0, 0.5), cex = 0.52, font = 2)
  scale_len <- 0.1 / max_tip_depth * R_TREE
  segments(25, 935, 25 + scale_len, 935, lwd = 0.8)
  segments(25, 932, 25, 938, lwd = 0.8)
  segments(25 + scale_len, 932, 25 + scale_len, 938, lwd = 0.8)
  text(25 + scale_len / 2, 925, "0.1", cex = 0.46)

  text(25, 900, "Phylum range", adj = c(0, 0.5), cex = 0.58, font = 2)
  segments(25, 892, 208, 892, col = "#444444", lwd = 0.45)
  phylum_order <- c(top10_phyla, "Others")
  y <- 878
  for (pname in phylum_order) {
    rect(25, y - 3.2, 32, y + 3.8, col = phylum_display_palette[pname], border = NA)
    text(37, y, pname, adj = c(0, 0.5), cex = 0.47, col = "#222222")
    y <- y - 10.2
  }

  y <- y - 2
  text(25, y, "Nexus MAG label", adj = c(0, 0.5), cex = 0.52,
       font = 2, col = NEXUS_LABEL_COLOR)

  y <- y - 12
  text(25, y, "Denitrifier type", adj = c(0, 0.5), cex = 0.64, font = 2)
  segments(25, y - 8, 208, y - 8, col = "#444444", lwd = 0.45)
  y <- y - 22
  for (dtype in c("complete", "partial", "non")) {
    rect(25, y - 3.2, 32, y + 3.8, col = denitrifier_palette[dtype], border = NA)
    text(37, y, dtype, adj = c(0, 0.5), cex = 0.53, col = "#222222")
    y <- y - 11
  }

  y <- y - 6
  text(25, y, "Heatmap rings", adj = c(0, 0.5), cex = 0.64, font = 2)
  segments(25, y - 8, 208, y - 8, col = "#444444", lwd = 0.45)
  y <- y - 31
  draw_gradient_legend(25, y, 155, 8, c("#F7F7F7", "#A8DADC", "#2A6F77"),
                       "Total coverage (Z-score; clipped at +/-2)", "-2.00", "2.00")
  y <- y - 43
  draw_gradient_legend(25, y, 155, 8, c("#FFF7EC", "#F4A582", "#B2182B"),
                       "Total HGT events", min(plot_data$Total_HGT_events), max(plot_data$Total_HGT_events))
  y <- y - 43
  draw_gradient_legend(25, y, 155, 8, c("#F7F4F9", "#C2A5CF", "#762A83"),
                       "ARG-associated HGT events", min(plot_data$ARG_associated_HGT_events), max(plot_data$ARG_associated_HGT_events))

  y <- y - 27
  text(25, y, "Bar rings", adj = c(0, 0.5), cex = 0.64, font = 2)
  segments(25, y - 8, 208, y - 8, col = "#444444", lwd = 0.45)
  y <- y - 23
  rect(25, y - 3.2, 32, y + 3.8, col = "#F3A38E", border = NA)
  text(37, y, paste0("ARG count (max ", arg_max, ")"), adj = c(0, 0.5), cex = 0.53)
  y <- y - 12
  rect(25, y - 3.2, 32, y + 3.8, col = "#86A4C1", border = NA)
  text(37, y, paste0("MGE count (max ", mge_max, ")"), adj = c(0, 0.5), cex = 0.53)

  box(col = NA)
}

grDevices::pdf(pdf_file, width = 16, height = 14, useDingbats = FALSE, onefile = TRUE, bg = "white")
draw_figure()
grDevices::dev.off()

cat("Fig2C complete\n")
cat("Tree tips:", ape::Ntip(tree), "\n")
cat("Matched MAGs:", sum(plot_data$tip_match_status == "matched"), "\n")
cat("Top-10 phyla:", paste(top10_phyla, collapse = ", "), "\n")
cat("MAGs grouped as Others:", sum(plot_data$phylum == "Others"), "\n")
cat("Nexus MAG labels highlighted:", sum(plot_data$bin %in% nexus_mags), "\n")
cat("Output:\n", pdf_file, "\n")
