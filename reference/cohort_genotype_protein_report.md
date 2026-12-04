# Cohort genotype-protein association report

Compute variant/clone associations with protein markers across a cohort.

## Usage

``` r
cohort_genotype_protein_report(
  somatic_dir = file.path(.default_results_dir(), "04_somatic"),
  clones_dir = NULL,
  out_dir = file.path(.default_results_dir(), "cohort_report", "03_geno_protein"),
  protein_assay = "dsb",
  event_mode = NULL,
  top_n_per_sample = 10L,
  top_k_events = 20L,
  n_min_per_group = 10L,
  sample_order = NULL,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- somatic_dir:

  character(1); directory with somatic \`.rds\` files (list with \`sce\`
  and \`plot.df\`, as written by \`cohort_somatic()\`).

- clones_dir:

  character(1) or NULL; directory with clone \`.rds\` files.

- out_dir:

  character(1); output directory.

- protein_assay:

  character(1); protein assay to use (default "dsb").

- event_mode:

  character(1); "variant", "clone", or "both".

- top_n_per_sample:

  integer(1); top variants per sample to seed events.

- top_k_events:

  integer(1); max events to keep across cohort.

- n_min_per_group:

  integer(1); minimum cells per group.

- sample_order:

  character vector or NULL; if NULL, load from \`sample_order.tsv\` in
  \`out_dir\`.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with association table and plot paths.

## Examples

``` r
res_dir <- tempfile("results_")
dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
               out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#> Classifying variants and collecting metrics...
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> annotation_action='label': keeping 0 annotation-failing variants alongside 1000 passing (nothing removed).
#> Optional per-variant background-error filter disabled.
#> Variant classification complete.
#> Warning: Removed 15 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).
#> Warning: Directory not found: /tmp/RtmpxXv4ls/results_1d2d359e6ba7/clones
#>   sample_id                                                   input_path
#> 1  TAP-0000 /tmp/RtmpxXv4ls/results_1d2d359e6ba7/03_cnv/TAP-0000.cnv.rds
#>                                                            output_path
#> 1 /tmp/RtmpxXv4ls/results_1d2d359e6ba7/04_somatic/TAP-0000.somatic.rds
#>                                                                                       plot_path
#> 1 /tmp/RtmpxXv4ls/results_1d2d359e6ba7/04_somatic/somatic_plots/somatic_enrichment_TAP-0000.png
#>   status error
#> 1  saved  <NA>
rep <- cohort_genotype_protein_report(
    somatic_dir = file.path(res_dir, "04_somatic"),
    out_dir = file.path(res_dir, "cohort_report", "03_geno_protein"),
    verbose = FALSE)
names(rep)
#> [1] "associations"      "associations_path" "bubble_plot"      
#> [4] "violin_plot"      
```
