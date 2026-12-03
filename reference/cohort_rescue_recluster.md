# Run rescue reclustering for a cohort

Run \`assign_cell_types()\` and rescue reclustering steps for each
sample using saved visualization outputs.

## Usage

``` r
cohort_rescue_recluster(
  vis_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  out_dir = file.path(.default_results_dir(), "02_cell_types"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  vis_args = list(),
  assign_args = list(),
  rescue_args = list(),
  sample_ids = NULL,
  ...,
  summary_path = file.path(out_dir, "cohort_rescue_recluster_summary.csv")
)
```

## Arguments

- vis_dir:

  character(1); directory with visualization \`.rds\` files.

- out_dir:

  character(1); output directory for assigned \`.rds\` files.

- plot_dir:

  character(1); base directory for assignment outputs.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- vis_args:

  list; extra arguments passed to \`visualize_cell_types()\` when
  recomputing UMAPs/clusters (non-empty triggers recomputation).

- assign_args:

  list; extra arguments passed to \`assign_cell_types()\`.

- rescue_args:

  list; extra arguments passed to \`rescue_recluster_visualize()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides for the rescue workflow. Unprefixed arguments are
  applied to \`rescue_args\` by default. Use \`vis\_\`, \`assign\_\`, or
  \`rescue\_\` prefixes to target a specific step.

- summary_path:

  character(1) or NULL; output CSV path for the cohort summary (set to
  NULL to skip writing).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, \`error\`, \`final_panel_assay\`, rescue flag, and
silhouette metrics.
