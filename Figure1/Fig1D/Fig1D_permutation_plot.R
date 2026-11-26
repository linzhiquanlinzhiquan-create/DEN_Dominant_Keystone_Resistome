#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 999)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
  stop(
    "Usage: Rscript Fig1D_permutation_plot.R [permutation_plot_data.csv] [output_directory]",
    call. = FALSE
  )
}

input_file <- if (length(args) >= 1L) args[[1]] else "Fig1D_permutation_plot_data.csv"
output_dir <- if (length(args) >= 2L) args[[2]] else "."
input_file <- normalizePath(input_file, winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

required_packages <- c("ggplot2", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required R package(s): ", paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

input_data <- utils::read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_columns <- c("overlap_count", "frequency", "probability")
missing_columns <- setdiff(required_columns, names(input_data))
if (length(missing_columns) > 0L) {
  stop(
    "Input data are missing column(s): ", paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

input_data <- input_data[, required_columns]
input_data$overlap_count <- as.integer(input_data$overlap_count)
input_data$frequency <- as.integer(input_data$frequency)
input_data$probability <- as.numeric(input_data$probability)
input_data <- input_data[order(input_data$overlap_count), ]

if (anyNA(input_data) || any(input_data$overlap_count < 0L) ||
    any(input_data$frequency < 0L) || anyDuplicated(input_data$overlap_count)) {
  stop("Input overlap counts, frequencies, and probabilities must be complete and valid.", call. = FALSE)
}

n_permutations <- sum(input_data$frequency)
if (n_permutations <= 0L) {
  stop("The total permutation frequency must be positive.", call. = FALSE)
}

if (!isTRUE(all.equal(
  input_data$probability,
  input_data$frequency / n_permutations,
  tolerance = 1e-12
))) {
  stop("Input probability does not equal frequency / total frequency.", call. = FALSE)
}

# Analysis parameters preserved from the audited Figure 1D permutation test.
N <- 414L
m <- 13L
k <- 92L
observed <- 9L
seed <- 20260911L

if (m > N || k > N || observed < 0L) {
  stop("Invalid permutation-test parameters.", call. = FALSE)
}

set.seed(seed)
null_overlap <- stats::rhyper(n_permutations, m = m, n = N - m, k = k)

all_levels <- seq.int(
  0L,
  max(observed, max(null_overlap), max(input_data$overlap_count))
)
frequency <- tabulate(null_overlap + 1L, nbins = length(all_levels))

input_frequency <- integer(length(all_levels))
input_frequency[input_data$overlap_count + 1L] <- input_data$frequency
if (!identical(as.integer(frequency), as.integer(input_frequency))) {
  stop(
    "The supplied permutation frequencies do not match the distribution regenerated from the audited seed and parameters.",
    call. = FALSE
  )
}

expected_overlap <- mean(null_overlap)
null_sd <- stats::sd(null_overlap)
fold_enrichment <- observed / expected_overlap
empirical_p <- (1 + sum(null_overlap >= observed)) / (n_permutations + 1)

plot_data <- data.frame(
  overlap_count = all_levels,
  frequency = frequency,
  probability = frequency / n_permutations,
  observed_overlap = observed,
  expected_overlap = expected_overlap,
  fold_enrichment = fold_enrichment,
  empirical_p = empirical_p,
  observed_or_more = all_levels >= observed,
  universe_size = N,
  dominant_in_universe = m,
  contributors_in_universe = k,
  n_permutations = n_permutations,
  seed = seed,
  stringsAsFactors = FALSE
)

raw_values <- data.frame(
  permutation_id = seq_len(n_permutations),
  overlap_count = null_overlap,
  stringsAsFactors = FALSE
)

utils::write.csv(
  plot_data,
  file.path(output_dir, "Fig1D_permutation_plot_data.csv"),
  row.names = FALSE,
  quote = TRUE
)
utils::write.csv(
  raw_values,
  file.path(output_dir, "Fig1D_permutation_values.csv"),
  row.names = FALSE,
  quote = TRUE
)

format_p <- function(x) {
  if (x < 0.001) {
    return(formatC(x, format = "e", digits = 2))
  }
  sprintf("%.3f", x)
}

annotation_text <- paste0(
  "Observed = ", observed,
  "\nExpected = ", formatC(expected_overlap, format = "f", digits = 2),
  "\nFold enrichment = ", formatC(fold_enrichment, format = "f", digits = 2),
  "\nPermutation P = ", format_p(empirical_p)
)

x_max <- max(all_levels) + 0.65
max_frequency <- max(plot_data$frequency)
bar_colours <- c(`FALSE` = "#7DB8C7", `TRUE` = "#1F78B4")

p <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(
    x = overlap_count,
    y = frequency,
    fill = observed_or_more
  )
) +
  ggplot2::geom_col(
    width = 0.86,
    colour = "#2C6F89",
    linewidth = 0.35
  ) +
  ggplot2::geom_vline(
    xintercept = expected_overlap,
    colour = "#66757A",
    linewidth = 0.75,
    linetype = "22"
  ) +
  ggplot2::geom_vline(
    xintercept = observed,
    colour = "#1F78B4",
    linewidth = 1.05
  ) +
  ggplot2::annotate(
    "label",
    x = x_max - 0.15,
    y = max_frequency * 0.96,
    label = annotation_text,
    hjust = 1,
    vjust = 1,
    size = 5.0,
    lineheight = 1.18,
    family = "Arial",
    colour = "#263238",
    fill = "white",
    alpha = 0.94,
    label.size = 0,
    label.padding = grid::unit(0.12, "lines")
  ) +
  ggplot2::scale_fill_manual(values = bar_colours, guide = "none") +
  ggplot2::scale_x_continuous(
    breaks = all_levels,
    limits = c(min(all_levels) - 0.55, x_max),
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::scale_y_continuous(
    breaks = scales::breaks_pretty(n = 5),
    labels = scales::label_comma(),
    limits = c(0, max_frequency * 1.08),
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::labs(
    x = "Overlap count under randomization",
    y = "Permutation frequency",
    tag = "d"
  ) +
  ggplot2::theme_classic(base_size = 15, base_family = "Arial") +
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(size = 18, margin = ggplot2::margin(t = 11)),
    axis.title.y = ggplot2::element_text(size = 18, margin = ggplot2::margin(r = 11)),
    axis.text = ggplot2::element_text(size = 15, colour = "#222222"),
    axis.line = ggplot2::element_line(colour = "#222222", linewidth = 0.55),
    axis.ticks = ggplot2::element_line(colour = "#222222", linewidth = 0.5),
    aspect.ratio = 0.84,
    axis.ticks.length = grid::unit(2.3, "mm"),
    plot.tag = ggplot2::element_text(size = 22, face = "bold", colour = "#111111"),
    plot.tag.position = c(0.012, 0.99),
    plot.margin = ggplot2::margin(t = 14, r = 14, b = 10, l = 12)
  )

# Exact final page size requested for figure assembly: 170 x 200 mm.
plot_width <- 170 / 25.4
plot_height <- 170 / 25.4

ggplot2::ggsave(
  file.path(output_dir, "Fig1D_permutation_test.pdf"),
  plot = p,
  device = grDevices::cairo_pdf,
  width = plot_width,
  height = plot_height,
  units = "in",
  bg = "white"
)
message("Figure 1D PDF regenerated successfully.")
message("Observed overlap: ", observed)
message("Expected overlap: ", formatC(expected_overlap, format = "f", digits = 6))
message("Fold enrichment: ", formatC(fold_enrichment, format = "f", digits = 6))
message("Empirical P: ", formatC(empirical_p, format = "f", digits = 12))
