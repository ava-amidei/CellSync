# Infer cell types using classification workflow

Wrapper that runs \`visualize_cell_types()\` and
\`assign_cell_types()\`.

## Usage

``` r
infer_cell_types(
  sce,
  out_dir = NULL,
  cfg = NULL,
  write_plots = TRUE,
  protein_normalization = NULL,
  verbose = TRUE,
  vdj_chain = NULL,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment; object to classify.

- out_dir:

  character(1) or NULL; output directory for plots.

- cfg:

  list or NULL; classification configuration.

- write_plots:

  logical(1); whether to write plots.

- protein_normalization:

  character(1) or NULL; \`"dsb"\` or \`"clr"\`.

- verbose:

  logical(1); whether to emit progress messages.

- vdj_chain:

  character(1) or NULL; VDJ chain mode for clonotype-based
  seeding/plots: \`"full"\`, \`"heavy"\`, or \`"light"\`.

- ...:

  additional configuration overrides.

## Value

list with \`sce\`, \`per_cell\`, \`cluster_log\`, \`cluster_plots\`,
\`biology_qc_plot\`, and \`config\`.

## Examples

``` r
h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
sce <- create_sce_from_h5(h5_path = h5, verbose = FALSE)
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
res <- infer_cell_types(sce, write_plots = FALSE, verbose = FALSE)
table(res$sce$cell_classification)
#> 
#>     tumor reference ambiguous 
#>       130        70         0 
```
