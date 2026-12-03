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
if (FALSE) { # \dontrun{
infer_cell_types(sce, out_dir = "cell_type_plots")
} # }
```
