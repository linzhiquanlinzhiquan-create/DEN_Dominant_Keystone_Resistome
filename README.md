# Figure 1 reproduction

From this repository root, change into the listed panel directory and run its
command there. Each command uses the bundled inputs and writes outputs in its
current directory.

| Panel directory | Command | Panel |
| --- | --- | --- |
| `Figure1/Fig1A` | `Rscript plot_Fig1A_resistome_circlepack.R` | Resistome circle pack |
| `Figure1/Fig1B` | `Rscript Fig1D_dominant_genus_variation_NC_style.R` | Dominant-genus relative abundance |
| `Figure1/Fig1C` | `Rscript plot_Fig1C_contribution_bubble.R` | Mean relative contribution and between-plant variation |
| `Figure1/Fig1D` | `Rscript Fig1D_permutation_plot.R` | Permutation test |
| `Figure1/Fig1E` | `python plot_Fig1E_ARG_count.py` | Local MAG ARG counts, Dom_P vs Dom_N |
| `Figure1/Fig1F` | `python plot_fig1f_globalmag_arg_density.py` | Global MAG ARG density, Dom_DNB vs Other taxa |
| `Figure1/Fig1G` | `python plot_Fig1G_ARG_density_effect_final.py` | ARG density PGLS, Dom_DNB vs NonDom_DNB |

The scripts were tested with R 4.5.0 and Python 3.11.5. R needs Cairo support and
the packages `dplyr`, `stringr`, `igraph`, `ggraph`, `ggplot2`, `ragg`, and
`scales`. Python needs NumPy, pandas, SciPy, Matplotlib, and openpyxl. Arial
reproduces the panel typography.

## Files and outputs

- **Fig1A** reads the bundled CARD table. `FIG1A_RESISTOME_INPUT` and
  `FIG1A_RESISTOME_OUTPUT_DIR` remain available as overrides.
- **Fig1B** retains the legacy `Fig1D` prefix in its script and PDF names.
- **Fig1C** uses the included plotting CSV. If that file is absent, the script
  rebuilds it from the summary and genus-order CSVs in `source_data/`.
- **Fig1D** checks the supplied frequencies against a rerun of the seeded
  permutation test and regenerates the two CSVs and PDF.
- **Fig1E** reads the per-bin and summary sheets of the workbook in
  `source_data/` and regenerates the plotting CSV. **Fig1F** uses the global
  MAG table and both Wilcoxon result tables in `source_data/`. It produces two
  density comparisons. The main figure uses `Fig1F_ARG_density_Dom_DNB_vs_Other_taxa.pdf`.
  The separate DNB vs nonDNB E/F panels use `plot_global_dnb_panels.py` in the
  source archive.
- **Fig1G** reads the bundled PGLS results from `source_data/` and exports
  `Fig1G_ARG_density_PGLS_effect.pdf` and its plotting CSV. The assembled
  Figure 1 uses the same estimates and labels the vertical axis
  `PGLS coefficient (β)` in Illustrator.

Default runs reproduced the standalone panel PDFs at 125 dpi. Panel lettering
and other assembly edits are applied in Illustrator.
