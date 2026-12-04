# Cohort CNV report

Summarize CNV burden and CNV similarity across samples.

## Usage

``` r
cohort_cnv_report(
  cnv_dir = file.path(.default_results_dir(), "03_cnv"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "02_cnv"),
  sample_order = NULL,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- cnv_dir:

  character(1); directory with CNV \`.rds\` files (as written by
  \`cohort_cnv()\`).

- out_dir:

  character(1); output directory.

- sample_order:

  character vector or NULL; if NULL, use CNV clustering order.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with tables, plots, and sample order.

## Examples

``` r
base <- tempfile("cellsync_")
cnv_dir <- file.path(base, "03_cnv")
dir.create(cnv_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(cnv_dir, "TAP-0000.cnv.rds")))
rep <- cohort_cnv_report(cnv_dir = cnv_dir,
                         out_dir = file.path(base, "cohort_report", "02_cnv"),
                         verbose = FALSE)
names(rep)
#> [1] "cnv_burden"            "cnv_burden_path"       "cnv_similarity_matrix"
#> [4] "cnv_similarity_path"   "sample_order"          "sample_order_path"    
#> [7] "cnv_burden_plot"       "cnv_similarity_plot"  
```
