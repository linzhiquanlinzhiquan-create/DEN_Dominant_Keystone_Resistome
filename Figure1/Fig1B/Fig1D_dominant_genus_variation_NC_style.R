#!/usr/bin/env Rscript

# Nature Communications-inspired dominant-genus variation plot.
# Wide translucent bars show the arithmetic mean relative abundance;
# foreground boxplots and jittered points show sample-level variation.

options(stringsAsFactors = FALSE, scipen = 999)

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1L) {
  args[[1]]
} else {
  "dominant_genus_read80_50_plot_data.csv"
}
output_dir <- if (length(args) >= 2L) args[[2]] else "."

input_file <- normalizePath(input_file, winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

required_packages <- c("ggplot2", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

plot_data <- utils::read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_columns <- c("sample", "genus", "relative_abundance_pct", "genus_order")
missing_columns <- setdiff(required_columns, names(plot_data))
if (length(missing_columns)) {
  stop("Input data are missing column(s): ", paste(missing_columns, collapse = ", "), call. = FALSE)
}

plot_data$sample <- trimws(as.character(plot_data$sample))
plot_data$genus <- trimws(as.character(plot_data$genus))
plot_data$relative_abundance_pct <- as.numeric(plot_data$relative_abundance_pct)
plot_data$genus_order <- as.integer(plot_data$genus_order)

if (anyNA(plot_data[c("sample", "genus", "relative_abundance_pct", "genus_order")])) {
  stop("The plotting data contain missing or non-numeric required values.", call. = FALSE)
}
if (any(plot_data$relative_abundance_pct < 0)) {
  stop("Relative abundance values must be non-negative.", call. = FALSE)
}
if (anyDuplicated(plot_data[c("sample", "genus")])) {
  stop("Duplicate sample-by-genus rows were detected.", call. = FALSE)
}
if (nrow(plot_data) != 226L || length(unique(plot_data$genus)) != 41L) {
  stop("Expected 226 observations from 41 genera.", call. = FALSE)
}

order_check <- unique(plot_data[c("genus", "genus_order")])
if (nrow(order_check) != 41L || anyDuplicated(order_check$genus_order)) {
  stop("Each genus must have one unique genus_order value.", call. = FALSE)
}

sample_counts <- table(plot_data$genus)
if (any(sample_counts < 4L | sample_counts > 7L)) {
  stop("Each genus must contain 4-7 sample observations.", call. = FALSE)
}

summary_split <- split(plot_data$relative_abundance_pct, plot_data$genus)
summary_data <- data.frame(
  genus = names(summary_split),
  n = vapply(summary_split, length, integer(1)),
  mean_relative_abundance_pct = vapply(summary_split, mean, numeric(1)),
  median_relative_abundance_pct = vapply(summary_split, stats::median, numeric(1)),
  stringsAsFactors = FALSE
)
summary_data <- summary_data[
  order(-summary_data$mean_relative_abundance_pct, summary_data$genus, method = "radix"),
]
summary_data$mean_abundance_order <- seq_len(nrow(summary_data))
genus_levels <- summary_data$genus

plot_data$genus <- factor(plot_data$genus, levels = genus_levels, ordered = TRUE)
summary_data$genus <- factor(summary_data$genus, levels = genus_levels, ordered = TRUE)

HIGHLIGHT_GENERA <- c(
  "Methylotenera",
  "Nitrospira",
  "Hyphomicrobium",
  "Candidatus_Competibacter",
  "Ahniella",
  "Thauera",
  "Ferruginibacter",
  "Denitratisoma",
  "Nitrosomonas"
)
if (!all(HIGHLIGHT_GENERA %in% genus_levels)) {
  stop("One or more requested highlighted genera are absent from the plot data.", call. = FALSE)
}

format_genus_display <- function(x) {
  bare <- sub("^g_+", "", as.character(x), ignore.case = TRUE)
  is_candidatus <- grepl("^Candidatus[ _]+", bare, ignore.case = TRUE)
  bare[is_candidatus] <- paste0(
    "Ca.",
    sub("^Candidatus[ _]+", "", bare[is_candidatus], ignore.case = TRUE)
  )
  paste0("g_", bare)
}

genus_display <- stats::setNames(format_genus_display(genus_levels), genus_levels)
genus_highlight <- stats::setNames(genus_levels %in% HIGHLIGHT_GENERA, genus_levels)
axis_genus_labels <- function(x) {
  as.expression(lapply(as.character(x), function(original) {
    display <- unname(genus_display[[original]])
    if (isTRUE(unname(genus_highlight[[original]]))) {
      bquote(bold(.(display)))
    } else {
      display
    }
  }))
}

p <- ggplot2::ggplot() +
  ggplot2::geom_col(
    data = summary_data,
    ggplot2::aes(x = genus, y = mean_relative_abundance_pct),
    width = 0.78,
    fill = "#B8D9A9",
    alpha = 0.58,
    colour = NA
  ) +
  ggplot2::geom_boxplot(
    data = plot_data,
    ggplot2::aes(x = genus, y = relative_abundance_pct),
    width = 0.30,
    fill = "#C8D4C1",
    alpha = 0.94,
    colour = "#4B4745",
    linewidth = 0.62,
    outlier.shape = NA,
    coef = 1.5
  ) +
  ggplot2::geom_point(
    data = plot_data,
    ggplot2::aes(x = genus, y = relative_abundance_pct),
    position = ggplot2::position_jitter(width = 0.105, height = 0, seed = 20261020),
    shape = 16,
    size = 1.85,
    colour = "#756761",
    alpha = 0.78
  ) +
  ggplot2::scale_x_discrete(
    drop = FALSE,
    labels = axis_genus_labels
  ) +
  ggplot2::scale_y_continuous(
    breaks = scales::breaks_pretty(n = 6),
    labels = scales::label_number(accuracy = 0.1, trim = TRUE),
    limits = c(0, NA),
    expand = ggplot2::expansion(mult = c(0, 0.08))
  ) +
  ggplot2::labs(
    x = "Locally recurrent dominant genera",
    y = "Relative abundance (%)",
    tag = "d"
  ) +
  ggplot2::theme_classic(base_size = 13, base_family = "Arial") +
  ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA),
    axis.line = ggplot2::element_line(colour = "#222222", linewidth = 0.70),
    axis.ticks = ggplot2::element_line(colour = "#222222", linewidth = 0.45),
    axis.ticks.length = grid::unit(2.0, "mm"),
    axis.text.x = ggplot2::element_text(
      angle = 58,
      hjust = 1,
      vjust = 1,
      size = 13,
      colour = "#222222"
    ),
    axis.text.y = ggplot2::element_text(size = 13, colour = "#222222"),
    axis.title.x = ggplot2::element_text(
      size = 16,
      face = "bold",
      margin = ggplot2::margin(t = 18)
    ),
    axis.title.y = ggplot2::element_text(
      size = 16,
      face = "bold",
      margin = ggplot2::margin(r = 10)
    ),
    plot.tag = ggplot2::element_text(size = 18, face = "bold", colour = "#111111"),
    plot.tag.position = c(0.006, 0.992),
    plot.margin = ggplot2::margin(t = 10, r = 14, b = 10, l = 65),
    legend.position = "none"
  )

# Verify that the three visual layers contain the intended records.
plot_build <- ggplot2::ggplot_build(p)
if (nrow(plot_build$data[[1]]) != 41L) stop("Mean-bar layer does not contain 41 genera.")
if (nrow(plot_build$data[[2]]) != 41L) stop("Boxplot layer does not contain 41 genera.")
if (nrow(plot_build$data[[3]]) != 226L) stop("Point layer does not contain 226 observations.")

plot_width <- 14.6
plot_height <- 6.9
base_file <- file.path(output_dir, "Fig1D_dominant_genus_variation_NC_style")

ggplot2::ggsave(
  paste0(base_file, ".pdf"),
  plot = p,
  device = grDevices::cairo_pdf,
  width = plot_width,
  height = plot_height,
  units = "in",
  bg = "white"
)
message("NC-style Figure 1D PDF generated successfully.")
message("Input observations: ", nrow(plot_data))
message("Displayed genera: ", nrow(summary_data))
message("Mean bars: arithmetic mean of available sample observations per genus.")
message("Genus order: descending arithmetic mean relative abundance.")
message("Bold genera: ", paste(format_genus_display(HIGHLIGHT_GENERA), collapse = ", "))
message("Original files were not modified.")
