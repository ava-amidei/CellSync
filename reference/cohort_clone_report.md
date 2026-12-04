# Cohort clone composition report

Summarize clone composition and diversity across samples.

## Usage

``` r
cohort_clone_report(
  clones_dir = file.path(.default_results_dir(), "05_clones"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "04_clones"),
  sample_order = NULL,
  min_clone_frac = 0.01,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- clones_dir:

  character(1); directory with clone \`.rds\` files (as written by
  \`cohort_clones()\`).

- out_dir:

  character(1); output directory.

- sample_order:

  character vector or NULL; if NULL, load from \`sample_order.tsv\` in
  \`out_dir\`.

- min_clone_frac:

  numeric(1); mean fraction cutoff for collapsing clones into "Other".

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with tables and plots.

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
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a522ed604/clones
#>   sample_id                                                   input_path
#> 1  TAP-0000 /tmp/RtmpBiRUzh/results_1c5a522ed604/03_cnv/TAP-0000.cnv.rds
#>                                                            output_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a522ed604/04_somatic/TAP-0000.somatic.rds
#>                                                                                       plot_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a522ed604/04_somatic/somatic_plots/somatic_enrichment_TAP-0000.png
#>   status error
#> 1  saved  <NA>
cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
              out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#>   sample_id
#> 1  TAP-0000
#>                                                             input_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a522ed604/04_somatic/TAP-0000.somatic.rds
#>                                                          output_path status
#> 1 /tmp/RtmpBiRUzh/results_1c5a522ed604/05_clones/TAP-0000.clones.rds  saved
#>   error
#> 1  <NA>
rep <- cohort_clone_report(clones_dir = file.path(res_dir, "05_clones"),
                           out_dir = file.path(res_dir, "cohort_report", "04_clones"),
                           verbose = FALSE)
names(rep)
#>  [1] "clone_fractions"          "clone_fractions_path"    
#>  [3] "clone_diversity"          "clone_diversity_path"    
#>  [5] "clone_similarity_matrix"  "clone_similarity_path"   
#>  [7] "clone_stacked_bars"       "clone_abundance_heatmap" 
#>  [9] "clone_shannon_dot"        "clone_similarity_heatmap"
```
