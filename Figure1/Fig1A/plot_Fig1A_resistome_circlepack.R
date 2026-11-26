#!/usr/bin/env Rscript

# Figure 1A: resistome composition circle packing.
# Low-saturation palette harmonized with the Figure 1 Sankey and companion plots.

options(stringsAsFactors = FALSE)

input_file <- Sys.getenv(
  "FIG1A_RESISTOME_INPUT",
  unset = "CARD_AROshortName_TPM_drugclass_HZYT.csv"
)
output_dir <- Sys.getenv(
  "FIG1A_RESISTOME_OUTPUT_DIR",
  unset = "."
)

required_packages <- c("dplyr", "stringr", "igraph", "ggraph", "ggplot2", "ragg")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "))
}
if (!file.exists(input_file)) stop("Input file not found: ", input_file)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Unable to create output directory: ", output_dir)

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(igraph)
  library(ggraph)
  library(ggplot2)
})

keep_classes <- c(
  "multidrug",
  "aminoglycoside",
  "MLS",
  "glycopeptide",
  "tetracycline",
  "peptide",
  "phosphonic acid",
  "phenicol",
  "diaminopyrimidine",
  "fluoroquinolone",
  "nitroimidazole",
  "disinfecting agents and antiseptics",
  "aminocoumarin",
  "polyamine",
  "elfamycin"
)

# Pastel qualitative palette derived from the Tableau/Sankey color language.
# All categories receive a color; none fall back to white because of key mismatch.
class_colors <- c(
  "multidrug" = "#B8D8D3",
  "aminoglycoside" = "#D8C7B7",
  "MLS" = "#DEC1D0",
  "glycopeptide" = "#B9C8E0",
  "tetracycline" = "#E8B9BC",
  "peptide" = "#BFD9B8",
  "phosphonic acid" = "#F0DFA6",
  "phenicol" = "#D7C7E0",
  "diaminopyrimidine" = "#C8DBD9",
  "fluoroquinolone" = "#F2C9AA",
  "nitroimidazole" = "#D7DEE8",
  "disinfecting agents and antiseptics" = "#DCCCA9",
  "aminocoumarin" = "#C8D1E5",
  "polyamine" = "#E7CCD6",
  "elfamycin" = "#C9DDD2"
)
stopifnot(identical(sort(names(class_colors)), sort(keep_classes)))

raw <- read.csv(
  input_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
required_columns <- c("drug_class", "gene_name", "abundance")
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns)) {
  stop("Missing input column(s): ", paste(missing_columns, collapse = ", "))
}

dt <- raw %>%
  transmute(
    drug_class = str_squish(as.character(drug_class)),
    gene_name = str_squish(as.character(gene_name)),
    abundance = suppressWarnings(as.numeric(abundance))
  ) %>%
  filter(
    drug_class %in% keep_classes,
    nzchar(gene_name),
    is.finite(abundance),
    abundance > 0
  ) %>%
  group_by(drug_class) %>%
  arrange(desc(abundance), gene_name, .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  arrange(desc(abundance))

if (!nrow(dt)) stop("No records remained after filtering")
missing_classes <- setdiff(keep_classes, unique(dt$drug_class))
if (length(missing_classes)) {
  stop("Requested drug classes absent after filtering: ",
       paste(missing_classes, collapse = ", "))
}
if (anyDuplicated(dt$gene_name)) {
  duplicated_genes <- unique(dt$gene_name[duplicated(dt$gene_name)])
  stop("Duplicate gene names across selected classes: ",
       paste(duplicated_genes, collapse = ", "))
}

drugs <- unique(dt$drug_class)
edges <- rbind(
  data.frame(from = rep("ARG", length(drugs)), to = drugs),
  data.frame(from = dt$drug_class, to = dt$gene_name)
)
gene_vertices <- data.frame(
  name = dt$gene_name,
  size = dt$abundance,
  drug_class = dt$drug_class,
  node_type = "gene"
)
group_vertices <- data.frame(
  name = c("ARG", drugs),
  size = 30,
  drug_class = c("ARG", drugs),
  node_type = c("root", rep("drug_class", length(drugs)))
)
vertices <- rbind(group_vertices, gene_vertices)
graph <- graph_from_data_frame(edges, vertices = vertices)
V(graph)$is_root <- degree(graph, mode = "in") == 0
V(graph)$is_leaf <- degree(graph, mode = "out") == 0

set.seed(1122)
p <- ggraph(graph, layout = "circlepack", weight = size) +
  geom_node_circle(
    aes(
      fill = ifelse(is_leaf, drug_class, NA_character_),
      filter = !is_root
    ),
    color = "#5F6770",
    linewidth = 0.22
  ) +
  coord_fixed(clip = "off") +
  scale_fill_manual(values = class_colors, na.value = "transparent", drop = FALSE) +
  theme_void(base_family = "Arial") +
  theme(
    legend.position = "none",
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(10, 10, 10, 10)
  )

base <- file.path(output_dir, "Fig1A_resistome_circlepack_pastel")
ggsave(paste0(base, ".pdf"), p, width = 8, height = 6,
       device = cairo_pdf, family = "Arial", bg = "white")
ggsave(paste0(base, ".svg"), p, width = 8, height = 6,
       device = svg, family = "Arial", bg = "white")
ragg::agg_tiff(paste0(base, "_600dpi.tiff"), width = 8, height = 6,
               units = "in", res = 600, compression = "lzw", background = "white")
print(p)
invisible(dev.off())
ragg::agg_png(paste0(base, "_preview.png"), width = 8, height = 6,
              units = "in", res = 220, background = "white")
print(p)
invisible(dev.off())

outputs <- paste0(
  base,
  c(".pdf", ".svg", "_600dpi.tiff", "_preview.png")
)
if (!all(file.exists(outputs))) stop("One or more figure outputs were not created")
if (any(file.info(outputs)$size <= 0)) stop("One or more figure outputs are empty")

message(
  "Completed: ", nrow(dt), " genes across ", length(drugs),
  " drug classes. Outputs saved to: ", normalizePath(output_dir, winslash = "/")
)
