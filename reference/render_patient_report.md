# Render a patient report

Render a PDF patient report using results already computed by the
CellSync pipeline (cell classification, CNV, somatic/LOH, clone
inference). The report template mirrors the existing Patient Reports
layout but uses pipeline outputs instead of re-running analyses.

## Usage

``` r
render_patient_report(
  sce,
  sample_id = NULL,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = DEFAULT_REPORT_CLASS_COLS,
  out_dir = "reports",
  output_file = NULL,
  report_template = NULL,
  variant_plot_df = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  clone_plot_path = NULL,
  clone_assignments = NULL,
  umap_df = NULL,
  umap_coords = NULL,
  compute_umap = TRUE,
  cnv_plot_path = NULL,
  cnv_plot_dir = NULL,
  tx_history = NULL,
  verbose = TRUE,
  render_args = list()
)
```

## Details

\`render_patient_report()\` does not run analysis steps; it only renders
a report from existing outputs. For a full report, run
\`run_mm_pipeline()\` or \`make_patient_report()\` first, or provide the
supporting inputs explicitly (e.g., \`variant_plot_df\`,
\`clone_out_dir\`, \`cnv_plot_path\`/\`cnv_plot_dir\`, and
\`umap_df\`/\`umap_coords\`). If only an SCE is supplied, sections
without data are omitted or shown as unavailable.

## Arguments

- sce:

  SingleCellExperiment with pipeline outputs.

- sample_id:

  Character vector of sample IDs to render; defaults to all samples.

- sample_col:

  Candidate sample columns in colData.

- class_col:

  Candidate tumor/reference columns in colData.

- out_dir:

  Output directory for rendered reports.

- output_file:

  Optional file name for a single-sample report.

- report_template:

  Optional path to a custom Rmd template.

- variant_plot_df:

  Data frame from
  [`classify_variants_and_collect()`](https://ava-amidei.github.io/CellSync/reference/classify_variants_and_collect.md)
  used to build somatic/LOH tables. When NULL, the function will look
  for `metadata(sce)$variant_plot_df`.

- clone_info:

  Clone info list from
  [`infer_clones()`](https://ava-amidei.github.io/CellSync/reference/infer_clones.md).

- clone_out_dir:

  Directory containing clone outputs (step6 CSVs/plots).

- clone_plot_path:

  Explicit path to a clone circle plot.

- clone_assignments:

  Optional data frame with `cell_id` and `clone_id`.

- umap_df:

  Optional data frame with UMAP1/UMAP2 and cell IDs.

- umap_coords:

  Optional matrix/data.frame of UMAP coordinates.

- compute_umap:

  Logical; compute UMAP if not provided.

- cnv_plot_path:

  Optional path to a CNV plot to include.

- cnv_plot_dir:

  Optional directory to search for a CNV plot.

- tx_history:

  Optional treatment history data frame for the report.

- verbose:

  Logical; whether to emit progress messages.

- render_args:

  Named list forwarded to
  [`rmarkdown::render()`](https://pkgs.rstudio.com/rmarkdown/reference/render.html).

## Value

Invisibly returns a named list of rendered report paths.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- classify_variants_and_collect(sce)
clone_res <- infer_clones(sce)
render_patient_report(
  sce,
  sample_id = "TAP-0000",
  out_dir = "reports",
  variant_plot_df = res$plot.df,
  clone_info = clone_res$clone_info,
  clone_out_dir = file.path("outputs", "clones")
)
} # }
```
