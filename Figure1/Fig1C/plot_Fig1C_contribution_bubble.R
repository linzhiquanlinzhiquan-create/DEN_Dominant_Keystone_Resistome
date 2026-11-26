#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 999)

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args) >= 1L) args[[1]] else "."
source_dir <- if (length(args) >= 2L) {
  args[[2]]
} else {
  "source_data"
}

output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
source_dir <- normalizePath(source_dir, winslash = "/", mustWork = TRUE)

required_packages <- c("ggplot2", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

ARG_ORDER <- c(
  "aminocoumarin", "aminoglycoside", "carbapenem", "cephalosporin",
  "cephamycin", "disinfecting", "fluoroquinolone", "glycopeptide",
  "isoniazid", "macrolide", "monobactam", "penam", "peptide",
  "phenicol", "tetracycline"
)

HIGHLIGHT_GENERA <- c(
  "g_Methylotenera",
  "g_Nitrospira",
  "g_Hyphomicrobium",
  "g_Candidatus Competibacter",
  "g_Denitratisoma",
  "g_Nitrosomonas"
)

format_genus_display <- function(x) {
  bare <- sub("^g_+", "", trimws(x), ignore.case = TRUE)
  is_candidatus <- grepl("^Candidatus[ _]+", bare, ignore.case = TRUE)
  out <- trimws(x)
  out[is_candidatus] <- paste0(
    "Ca.",
    sub("^Candidatus[ _]+", "", bare[is_candidatus], ignore.case = TRUE)
  )
  out
}

plot_data_file <- file.path(output_dir, "Fig1C_contribution_bubble_plot_data.csv")

if (!file.exists(plot_data_file)) {
  summary_file <- file.path(source_dir, "Contribution_summary_mean_SD.csv")
  order_file <- file.path(source_dir, "Fig1D_genus_order.csv")
  if (!file.exists(summary_file) || !file.exists(order_file)) {
    stop("Required source summary/order files were not found in: ", source_dir, call. = FALSE)
  }

  summary_data <- utils::read.csv(
    summary_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  order_data <- utils::read.csv(
    order_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_summary <- c(
    "genus", "ARG", "n_WWTP", "HZ_1_pct", "HZ_2_pct", "HZ_3_pct",
    "YT_1_pct", "mean_pct", "sd_pct", "lower_mean_sd", "upper_mean_sd",
    "min_pct", "max_pct", "cv"
  )
  required_order <- c(
    "plot_order_bottom_to_top", "genus", "overall_mean_pct",
    "n_ARG_observed", "selection_method"
  )
  if (!all(required_summary %in% names(summary_data))) {
    stop("The source contribution summary is missing required columns.", call. = FALSE)
  }
  if (!all(required_order %in% names(order_data))) {
    stop("The source genus-order table is missing required columns.", call. = FALSE)
  }

  order_data <- order_data[order(order_data$plot_order_bottom_to_top), required_order]
  if (nrow(order_data) != 30L || anyDuplicated(order_data$genus)) {
    stop("The source genus-order table must contain 30 unique genera.", call. = FALSE)
  }

  keep <- summary_data$genus %in% order_data$genus
  plot_data <- summary_data[keep, required_summary]
  order_index <- match(plot_data$genus, order_data$genus)
  plot_data$plot_order_bottom_to_top <- order_data$plot_order_bottom_to_top[order_index]
  plot_data$overall_mean_pct <- order_data$overall_mean_pct[order_index]
  plot_data$n_ARG_observed <- order_data$n_ARG_observed[order_index]
  plot_data$selection_method <- order_data$selection_method[order_index]
  plot_data$genus_original <- plot_data$genus
  plot_data$genus_display <- format_genus_display(plot_data$genus_original)
  plot_data$highlight_label <- plot_data$genus_original %in% HIGHLIGHT_GENERA

  plot_data$ARG <- factor(plot_data$ARG, levels = ARG_ORDER, ordered = TRUE)
  plot_data <- plot_data[
    order(plot_data$ARG, plot_data$plot_order_bottom_to_top),
    c(
      "plot_order_bottom_to_top", "genus_original", "genus_display",
      "highlight_label", "ARG", "n_WWTP", "HZ_1_pct", "HZ_2_pct",
      "HZ_3_pct", "YT_1_pct", "mean_pct", "sd_pct", "lower_mean_sd",
      "upper_mean_sd", "min_pct", "max_pct", "cv", "overall_mean_pct",
      "n_ARG_observed", "selection_method"
    )
  ]
  plot_data$ARG <- as.character(plot_data$ARG)
  row.names(plot_data) <- NULL

  utils::write.csv(
    plot_data,
    plot_data_file,
    row.names = FALSE,
    quote = TRUE,
    fileEncoding = "UTF-8"
  )
}

plot_data <- utils::read.csv(
  plot_data_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_plot_columns <- c(
  "plot_order_bottom_to_top", "genus_original", "genus_display",
  "highlight_label", "ARG", "mean_pct", "sd_pct"
)
if (!all(required_plot_columns %in% names(plot_data))) {
  stop("The plotting-data CSV is missing required columns.", call. = FALSE)
}

plot_data$plot_order_bottom_to_top <- as.integer(plot_data$plot_order_bottom_to_top)
plot_data$mean_pct <- as.numeric(plot_data$mean_pct)
plot_data$sd_pct <- as.numeric(plot_data$sd_pct)
plot_data$highlight_label <- as.logical(plot_data$highlight_label)

genus_key <- unique(plot_data[
  order(plot_data$plot_order_bottom_to_top),
  c("plot_order_bottom_to_top", "genus_original", "genus_display", "highlight_label")
])
if (nrow(genus_key) != 30L || anyDuplicated(genus_key$genus_original)) {
  stop("Plotting data must contain 30 unique genera with one display label each.", call. = FALSE)
}
if (!setequal(genus_key$genus_original[genus_key$highlight_label], HIGHLIGHT_GENERA)) {
  stop("Highlighted genera do not match the requested six taxa.", call. = FALSE)
}

candidatus_rows <- grepl("^g_+Candidatus[ _]+", genus_key$genus_original, ignore.case = TRUE)
if (any(candidatus_rows) &&
    !all(grepl("^Ca\\.[^[:space:]]", genus_key$genus_display[candidatus_rows]))) {
  stop("Candidatus display labels must use the Ca.Taxon format.", call. = FALSE)
}

plot_data$ARG <- factor(plot_data$ARG, levels = ARG_ORDER, ordered = TRUE)
plot_data$genus_original <- factor(
  plot_data$genus_original,
  levels = genus_key$genus_original,
  ordered = TRUE
)

display_lookup <- stats::setNames(genus_key$genus_display, genus_key$genus_original)
highlight_lookup <- stats::setNames(genus_key$highlight_label, genus_key$genus_original)
axis_genus_labels <- function(x) {
  as.expression(lapply(as.character(x), function(original) {
    display <- unname(display_lookup[[original]])
    if (isTRUE(unname(highlight_lookup[[original]]))) {
      bquote(bold(.(display)))
    } else {
      display
    }
  }))
}

max_mean <- max(plot_data$mean_pct, na.rm = TRUE)
size_breaks <- pretty(c(0, max_mean), n = 5)
size_breaks <- size_breaks[size_breaks >= 0 & size_breaks <= max_mean]
if (!length(size_breaks)) size_breaks <- c(0, max_mean)

p_bubble <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = genus_original, y = ARG, size = mean_pct, fill = sd_pct)
) +
  ggplot2::geom_point(
    shape = 21,
    color = "black",
    stroke = 0.28,
    alpha = 0.96,
    na.rm = TRUE
  ) +
  ggplot2::scale_size_continuous(
    name = "Mean relative contribution (%)",
    range = c(0.7, 9),
    limits = c(0, max_mean),
    breaks = size_breaks
  ) +
  ggplot2::scale_fill_gradientn(
    name = "Between-WWTP SD (%)",
    colours = c("#2C7FB8", "#41B6C4", "#66C2A4", "#A6D96A"),
    na.value = "#EEEEEE"
  ) +
  ggplot2::scale_x_discrete(drop = FALSE, labels = axis_genus_labels) +
  ggplot2::scale_y_discrete(drop = FALSE) +
  ggplot2::labs(x = "Genus", y = "ARG category") +
  ggplot2::guides(
    size = ggplot2::guide_legend(order = 1, override.aes = list(fill = "#58B7AC")),
    fill = ggplot2::guide_colorbar(order = 2)
  ) +
  ggplot2::theme_bw(base_size = 13, base_family = "Arial") +
  ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA),
    panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E1E5E8", linewidth = 0.32),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      angle = 58,
      hjust = 1,
      vjust = 1,
      size = 13,
      colour = "black"
    ),
    axis.text.y = ggplot2::element_text(size = 13, colour = "black"),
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
    axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.35),
    legend.title = ggplot2::element_text(size = 12.5, face = "bold"),
    legend.text = ggplot2::element_text(size = 12),
    legend.key = ggplot2::element_rect(fill = "white", colour = NA),
    legend.position = "right",
    plot.margin = ggplot2::margin(10, 14, 10, 10)
  )

save_pdf <- function(plot, path, width, height) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = width, height = height, family = "Arial", onefile = TRUE)
  } else {
    grDevices::pdf(path, width = width, height = height, family = "Arial", onefile = TRUE)
  }
  print(plot)
  grDevices::dev.off()
}

base_file <- file.path(output_dir, "Fig1C_contribution_bubble_mean_SD")
save_pdf(p_bubble, paste0(base_file, ".pdf"), 18, 7)

message("Figure 1C PDF regenerated successfully.")
message("Plotting rows: ", nrow(plot_data))
message("Candidatus labels converted: ", sum(candidatus_rows))
message("Highlighted taxa: ", paste(genus_key$genus_display[genus_key$highlight_label], collapse = ", "))
