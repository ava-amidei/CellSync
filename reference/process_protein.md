# Normalize protein counts in a Protein altExp

Apply DSB or CLR normalization to protein counts and store results in
the Protein altExp.

## Usage

``` r
process_protein(
  sce,
  protein_altExp = c("Protein", "protein"),
  counts_assays = c("counts", "Protein", "ADT", "adt", "read_counts"),
  normalization_method = c("dsb", "clr"),
  empty_cell_col = "low_quality",
  dsb_assay = "dsb",
  clr_assay = "clr",
  use_isotype_control = TRUE,
  isotype_control_name = "mmIgG",
  denoise_counts = FALSE,
  empty_from_h5 = TRUE,
  empty_protein_quantile = 0.01,
  empty_dna_quantile = NULL,
  empty_max_barcodes = 50000,
  empty_h5_path = NULL,
  empty_chunk_size = 50000L,
  verbose = TRUE,
  make_plots = TRUE,
  plot_out_png = NULL,
  plot_out_dir = NULL,
  plot_assay_candidates = c("dsb", "clr", "logcounts", "counts", "Protein"),
  plot_markers = NULL,
  plot_args = list(),
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain a Protein altExp with a raw counts
  assay (e.g., \`counts\`, \`Protein\`, \`ADT\`, or \`read_counts\`).

- protein_altExp:

  character vector; candidate Protein altExp names.

- counts_assays:

  character vector; candidate assay names for raw counts.

- normalization_method:

  character(1); \`"dsb"\` or \`"clr"\`.

- empty_cell_col:

  character(1); colData column used for empty cells.

- dsb_assay:

  character(1); assay name for DSB-normalized output.

- clr_assay:

  character(1); assay name for CLR-normalized output.

- use_isotype_control:

  logical(1); use isotype controls in DSB.

- isotype_control_name:

  character vector; isotype control feature names.

- denoise_counts:

  logical(1); pass through to DSB normalization.

- empty_from_h5:

  logical(1); derive empty background from H5 when possible.

- empty_protein_quantile:

  numeric(1); protein quantile for empty definition.

- empty_dna_quantile:

  numeric(1) or NULL; DNA quantile filter (optional).

- empty_max_barcodes:

  integer(1); maximum empty barcodes to use.

- empty_h5_path:

  character(1) or NULL; H5 path for empty background.

- empty_chunk_size:

  integer(1); chunk size for streaming reads.

- verbose:

  logical(1); whether to emit progress messages.

- make_plots:

  logical(1); run \`plot_protein_umap_panel()\` after normalization.

- plot_out_png:

  character(1) or NULL; filename for plot output.

- plot_out_dir:

  character(1) or NULL; directory for plot output.

- plot_assay_candidates:

  character vector; assays for plotting.

- plot_markers:

  character vector or NULL; markers to plot.

- plot_args:

  list; additional arguments passed to \`plot_protein_umap_panel()\`.

- ...:

  additional arguments passed to DSB normalization or plot overrides.

## Value

SingleCellExperiment with normalized protein assay added to Protein
altExp.

## Details

Adds an assay named by \`dsb_assay\` or \`clr_assay\` to the Protein
altExp. May populate metadata fields \`empty_protein_matrix\`,
\`empty_barcodes\`, \`empty_definition\`, and \`dsb_stats\`.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  prot <- matrix(1:6, nrow = 3, ncol = 2,
                 dimnames = list(c("CD3", "CD4", "CD8"), c("cell1", "cell2")))
  prot_sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(Protein = prot)
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(0, 1, 2)),
    colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2"))
  )
  SingleCellExperiment::altExp(sce, "Protein") <- prot_sce
  process_protein(sce, normalization_method = "clr", make_plots = FALSE)
}
#> Using raw protein counts assay: 'Protein'
#> Running CLR normalization...
#> Protein altExp updated. Assays now: Protein, clr
#> class: SingleCellExperiment 
#> dim: 1 2 
#> metadata(0):
#> assays(1): counts
#> rownames: NULL
#> rowData names(0):
#> colnames(2): cell1 cell2
#> colData names(0):
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(1): Protein
```
