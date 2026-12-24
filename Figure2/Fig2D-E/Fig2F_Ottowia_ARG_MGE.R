#!/usr/bin/env Rscript
# Fig. 2F | Ottowia ARG-MGE architecture and distance calculation
# Usage: Rscript Fig2F_Ottowia_ARG_MGE.R
# Reads Fig2F_Ottowia_ARG_MGE_data.csv from the same folder and writes
# Fig2F_Ottowia_ARG_MGE_architecture.pdf next to this script.

suppressPackageStartupMessages({
  library(ggplot2)
  library(gggenes)
  library(scales)
  library(grid)
})

full_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", full_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/"))
} else getwd()
args <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[1] else file.path(script_dir, "Fig2F_Ottowia_ARG_MGE_data.csv")
outfile <- if (length(args) >= 2) args[2] else file.path(script_dir, "Fig2F_Ottowia_ARG_MGE_architecture.pdf")
if (!file.exists(infile)) stop("Input file not found: ", infile)

genes <- read.csv(infile, stringsAsFactors = FALSE, check.names = FALSE,
                  na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
required <- c("panel_order", "sample", "contig_id", "gene_id", "start_bp", "end_bp",
              "strand", "gene_category", "annotation", "plotted_in_fig2f",
              "window_start_bp", "window_end_bp")
stopifnot(all(required %in% names(genes)))

contig_meta <- unique(genes[, c("panel_order", "contig_id")])
contig_meta <- contig_meta[order(contig_meta$panel_order), , drop = FALSE]
contig_order <- as.character(contig_meta$contig_id)
genes$contig <- factor(genes$contig_id, levels = contig_order)

# ---- ARG-MGE interval distance (same-contig pairs, <= 10 kb) --------------
distance_bp <- function(a0, a1, b0, b1) {
  a <- sort(c(a0, a1)); b <- sort(c(b0, b1))
  max(0, max(a[1], b[1]) - min(a[2], b[2]))
}
arg_f <- genes[genes$gene_category %in% c("ARG", "ARG-MGE"), , drop = FALSE]
mge_f <- genes[genes$gene_category %in% c("MGE", "ARG-MGE"), , drop = FALSE]
pairs <- list()
for (i in seq_len(nrow(arg_f))) {
  for (j in seq_len(nrow(mge_f))) {
    if (arg_f$contig_id[i] != mge_f$contig_id[j]) next
    d <- distance_bp(arg_f$start_bp[i], arg_f$end_bp[i],
                     mge_f$start_bp[j], mge_f$end_bp[j])
    if (d <= 10000) {
      pairs[[length(pairs) + 1]] <- data.frame(
        contig_id = arg_f$contig_id[i],
        arg_gene_id = arg_f$gene_id[i], arg_aro_accession = arg_f$aro_accession[i],
        mge_gene_id = mge_f$gene_id[j], mge_annotation = mge_f$annotation[j],
        distance_bp = d, stringsAsFactors = FALSE)
    }
  }
}
pairs <- if (length(pairs)) do.call(rbind, pairs) else data.frame()
cat("ARG-MGE pairs <= 10 kb in the six representative contigs: ",
    nrow(pairs), "\n", sep = "")
if (nrow(pairs)) print(pairs, row.names = FALSE)

# ---- gggenes panel --------------------------------------------------------
PAL <- c("ARG" = "#EA9D8A", "MGE" = "#829EB9", "ARG-MGE" = "#B0D8DA")
plotdf <- genes[genes$plotted_in_fig2f %in% c(TRUE, "TRUE"), , drop = FALSE]
plotdf$gene_category <- factor(plotdf$gene_category,
                               levels = c("ARG", "MGE", "ARG-MGE"))
plotdf$start_kb <- plotdf$start_bp / 1000
plotdf$end_kb <- plotdf$end_bp / 1000
plotdf$forward <- plotdf$strand == "+"

bounds <- unique(genes[, c("contig_id", "window_start_bp", "window_end_bp")])
bounds$contig <- factor(bounds$contig_id, levels = contig_order)
y_labels <- sub("^(.+)_([^_]+)$", "\\1_\n\\2", contig_order)
names(y_labels) <- contig_order

p <- ggplot(plotdf, aes(xmin = start_kb, xmax = end_kb, y = 1, fill = gene_category)) +
  geom_blank(data = bounds,
             aes(xmin = window_start_bp / 1000, xmax = window_end_bp / 1000, y = 1),
             inherit.aes = FALSE) +
  geom_gene_arrow(aes(forward = forward),
                  arrowhead_width = unit(1.25, "mm"),
                  arrowhead_height = unit(1.7, "mm"),
                  arrow_body_height = unit(1.0, "mm"),
                  colour = "#555555", size = 0.10) +
  facet_wrap(~contig, ncol = 1, scales = "free_x", strip.position = "left",
             labeller = as_labeller(y_labels)) +
  scale_x_continuous(labels = label_number(accuracy = 1, big.mark = ""),
                     breaks = breaks_pretty(n = 4),
                     expand = expansion(mult = c(0.03, 0.03))) +
  scale_y_continuous(limits = c(0.25, 1.75), breaks = NULL,
                     expand = expansion(add = 0)) +
  scale_fill_manual(name = NULL, values = PAL,
                    breaks = c("ARG", "MGE", "ARG-MGE"), drop = FALSE) +
  labs(title = "Ottowia ARG-MGE architectures (6 contigs)",
       x = "Genomic position (kb)") +
  gggenes::theme_genes() +
  theme(
    text = element_text(family = "sans", colour = "#222222"),
    plot.title = element_text(size = 5.8, face = "bold", hjust = 0,
                              margin = margin(t = 0, b = 0, unit = "mm")),
    axis.title.x = element_text(size = 3.6, margin = margin(t = 0.5, unit = "mm")),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 3.0, colour = "#333333",
                               margin = margin(t = 0.5, unit = "mm")),
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(linewidth = 0.18, colour = "#333333"),
    axis.ticks.x = element_line(linewidth = 0.18, colour = "#333333"),
    axis.ticks.length = unit(0.7, "mm"),
    strip.background = element_blank(),
    strip.text = element_text(size = 4.0, colour = "#222222",
                              lineheight = 0.85, angle = 0, hjust = 1),
    strip.text.y.left = element_text(size = 4.0, colour = "#222222",
                                     lineheight = 0.85, angle = 0, hjust = 0.5),
    legend.position = "top", legend.justification = "left",
    legend.direction = "horizontal", legend.title = element_blank(),
    legend.text = element_text(size = 3.8, margin = margin(l = 0.4, r = 1.6, unit = "mm")),
    legend.key.size = unit(2.2, "mm"), legend.key.width = unit(2.2, "mm"),
    legend.margin = margin(t = -0.6, b = 0.1, l = 0, r = 0, unit = "mm"),
    legend.box.spacing = unit(0.2, "mm"),
    panel.spacing.y = unit(0.25, "mm"),
    plot.margin = margin(t = 0.9, r = 1.2, b = 0.6, l = 0.8, unit = "mm")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE,
                             override.aes = list(colour = "#555555", size = 0.15)))

ggsave(outfile, plot = p, width = 2.30, height = 1.98, units = "in",
       device = cairo_pdf, bg = "white", limitsize = FALSE)
cat("wrote: ", outfile, "\n", sep = "")
