# Run VDJ processing for a cohort

Run \`add_vdj_to_coldata()\` for each sample and save the updated SCE.

## Usage

``` r
cohort_add_vdj(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_vdj"),
  overwrite = FALSE,
  verbose = TRUE,
  vdj_chain = "full",
  light_chain_only = FALSE,
  vdj_args = list(),
  ...
)
```

## Arguments

- qc_dir:

  character(1); directory with QC \`.rds\` files.

- out_dir:

  character(1); output directory for VDJ-processed \`.rds\` files.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- vdj_chain:

  character(1); "full" (default), "heavy", or "light" to set
  selected-chain mirror columns (\`selected\_\*\`). Canonical
  full/heavy/light clonotype columns are always added.

- light_chain_only:

  logical(1); convenience alias for \`vdj_chain = "light"\`.

- vdj_args:

  list; extra arguments passed to \`add_vdj_to_coldata()\`.

- ...:

  optional overrides forwarded to \`add_vdj_to_coldata()\`. You can
  prefix arguments with \`vdj\_\` to avoid name collisions.

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
base <- tempfile("cellsync_")
qc_dir <- file.path(base, "02_qc")
dir.create(qc_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(qc_dir, "TAP-0000.qc.rds")))
res <- cohort_add_vdj(qc_dir = qc_dir, out_dir = file.path(base, "02_vdj"),
                      verbose = FALSE)
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
