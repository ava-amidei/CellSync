# Run a simplified patient report pipeline

Convenience wrapper around \`run_mm_pipeline()\` for patient-level
reporting.

## Usage

``` r
make_patient_report(
  sce = NULL,
  h5_dir = NULL,
  out_dir = NULL,
  run_annovar = FALSE,
  run_cnv = TRUE,
  run_somatic = TRUE,
  run_clones = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment or NULL; input object.

- h5_dir:

  character(1) or NULL; H5 path or directory if \`sce\` is NULL.

- out_dir:

  character(1) or NULL; output directory.

- run_annovar:

  logical(1); run ANNOVAR annotation.

- run_cnv:

  logical(1); run CNV processing.

- run_somatic:

  logical(1); run somatic classification.

- run_clones:

  logical(1); run clone inference.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  forwarded to \`run_mm_pipeline()\`.

## Value

list as returned by \`run_mm_pipeline()\`.

## Details

\`make_patient_report()\` runs the same steps as \`run_mm_pipeline()\`
(QC, basic annotation, VDJ, protein normalization, and cell type
inference by default) and can optionally run ANNOVAR, CNV, somatic
calls, and clone inference. It writes outputs under \`out_dir\` and
returns the pipeline result list (including the updated SCE). It does
not render the PDF report; use \`render_patient_report()\` with the
returned outputs.

## Examples

``` r
if (FALSE) { # \dontrun{
make_patient_report(h5_dir = "path/to/data", out_dir = "patient_report")
} # }
```
