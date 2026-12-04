# Import Mission Bio H5 files for a cohort

Iterate over H5 files and create one SingleCellExperiment per sample.

## Usage

``` r
cohort_import_h5(
  h5_dir,
  out_dir = file.path(.default_results_dir(), "01_import"),
  pattern = "\\.h5$",
  recursive = FALSE,
  run_qc = FALSE,
  overwrite = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- h5_dir:

  character(1); directory containing \`.h5\` files.

- out_dir:

  character(1); output directory for SCE \`.rds\` files.

- pattern:

  character(1); regex used to identify H5 files.

- recursive:

  logical(1); whether to search subdirectories.

- run_qc:

  logical(1); whether to run QC during import (default FALSE).

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  named arguments passed to \`create_sce_from_h5()\`.

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
base <- tempfile("cellsync_")
h5_dir <- file.path(base, "h5_files")
dir.create(h5_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.h5", package = "CellSync"), h5_dir))
res <- cohort_import_h5(h5_dir, out_dir = file.path(base, "01_import"),
                        verbose = FALSE)
#> 
#> Processing H5 file: /tmp/RtmpxXv4ls/cellsync_1d2d75f843be/h5_files/TAP-0000.h5
#>   Removed duplicated barcodes: 0
#>   SNV dimensions (variants x cells): 1000 x 200
#>   VDJ data loaded: 60 features.
#>   Computing empty background from H5...
#>   Empty background stored in metadata (n=253).
#>   Genome build: hg19 (from H5 'hg19').
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
