# Cohort clone feature table

Build clone feature tables for every \`.clones.rds\` file in a cohort
directory. Writes one CSV per sample and a combined CSV across all
samples.

## Usage

``` r
cohort_clone_feature_table(
  clones_dir = file.path(.default_results_dir(), "05_clones"),
  out_dir = file.path(clones_dir, "clone_tables"),
  combined_name = "clone_features_all_samples.csv",
  overwrite = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- clones_dir:

  character(1); directory containing \`.clones.rds\` files.

- out_dir:

  character(1); output directory for clone feature CSVs.

- combined_name:

  character(1); filename for the combined CSV.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  forwarded to \`clone_feature_table()\`.

## Value

list with \`per_sample_paths\`, \`combined_path\`, and
\`combined_table\`.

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
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a3fb7ca6c/clones
#>   sample_id                                                   input_path
#> 1  TAP-0000 /tmp/RtmpBiRUzh/results_1c5a3fb7ca6c/03_cnv/TAP-0000.cnv.rds
#>                                                            output_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a3fb7ca6c/04_somatic/TAP-0000.somatic.rds
#>                                                                                       plot_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a3fb7ca6c/04_somatic/somatic_plots/somatic_enrichment_TAP-0000.png
#>   status error
#> 1  saved  <NA>
cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
              out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#>   sample_id
#> 1  TAP-0000
#>                                                             input_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a3fb7ca6c/04_somatic/TAP-0000.somatic.rds
#>                                                          output_path status
#> 1 /tmp/RtmpBiRUzh/results_1c5a3fb7ca6c/05_clones/TAP-0000.clones.rds  saved
#>   error
#> 1  <NA>
tab <- cohort_clone_feature_table(clones_dir = file.path(res_dir, "05_clones"),
                                  verbose = FALSE)
head(tab$combined_table)
#>     TAP_ID    Clone  Fraction
#> 1 TAP-0000 Clone 01 0.4380165
#> 2 TAP-0000 Clone 02 0.5619835
#>                                                                                                      Mutations
#> 1 [HET] VAR:12:25245350 C>T chr12:25245350:C/T (Somatic); [HET] VAR:17:7673802 C>T chr17:7673802:C/T (Somatic)
#> 2                                                       [HET] VAR:12:25245350 C>T chr12:25245350:C/T (Somatic)
#>   CN_TP53 CN_CRBN CN_TNFSRF17 CN_TRAF3 CN_MYC CN_CDKN2C CN_RB1 CN_GPRC5D
#> 1      NA      NA          NA       NA     NA        NA     NA        NA
#> 2      NA      NA          NA       NA     NA        NA     NA        NA
#>   CN_CD38 CN_RAS CN_chr1p CN_chr1q CN_chr2p CN_chr2q CN_chr3p CN_chr3q CN_chr4p
#> 1      NA     NA 2.165144 2.910441 2.012340 2.036399 2.077657 2.093125 2.111607
#> 2      NA     NA 2.110754 2.900477 1.919516 2.005913 2.038742 2.092991 2.084491
#>   CN_chr4q CN_chr5p CN_chr5q CN_chr6p CN_chr6q CN_chr7p CN_chr7q CN_chr8p
#> 1 2.009272 2.006283 1.989710 1.964827 1.938622 1.907461 2.044007 1.974609
#> 2 1.971416 1.968063 2.062941 2.083362 2.065493 1.929767 2.040263 2.055485
#>   CN_chr8q CN_chr9p CN_chr9q CN_chr10p CN_chr10q CN_chr11p CN_chr11q CN_chr12p
#> 1 2.070476 2.054286 2.053842  1.970395  2.039887  2.011733  1.924600  1.929162
#> 2 2.011276 2.059600 1.970025  1.998416  2.042408  2.024244  1.927524  2.012254
#>   CN_chr12q CN_chr13p CN_chr13q CN_chr14p CN_chr14q CN_chr15p CN_chr15q
#> 1  2.123280        NA 0.9921161        NA  1.959381        NA  2.022153
#> 2  2.068269        NA 0.9761296        NA  1.973934        NA  1.984526
#>   CN_chr16p CN_chr16q CN_chr17p CN_chr17q CN_chr18p CN_chr18q CN_chr19p
#> 1  1.990165  1.939217  2.077699  2.052059  1.959489  2.071601        NA
#> 2  2.085894  1.843508  2.067689  2.103271  1.986669  2.070066        NA
#>   CN_chr19q CN_chr20p CN_chr20q CN_chr21p CN_chr21q CN_chr22p CN_chr22q
#> 1  2.019127  2.054279  1.782575        NA  2.082600        NA  2.009879
#> 2  1.973631  1.969021  1.826693        NA  1.963497        NA  1.908816
#>       CD38 CD117(c-kit) CD138(Syndecan-1)     CD19 CD200(OX2)     CD22
#> 1 139.9765     30.33283          137.8942 45.70228   92.31830 42.96082
#> 2 132.4654     29.45619          136.3024 45.54782   90.15577 39.12208
#>   CD269(BCMA)     CD28      CD3 CD307e(FcRL5)     CD33      CD45     CD47
#> 1    178.8778 37.90128 40.36159      87.54569 50.08693 10.725554 94.32391
#> 2    175.4044 36.90767 35.55060      82.82284 44.90057  9.989584 88.67986
#>   CD56(NCAM)      CD7 CD81(TAPA-1)     CD83 GPRC5D_(5026_Custom)   HLA-DR
#> 1   117.7271 37.27959     72.19735 33.39767             146.5869 33.35441
#> 2   112.3931 37.51111     66.18641 31.48624             143.2016 31.34625
#>      mmIgG   GPRC5D
#> 1 32.83619 146.5869
#> 2 34.62606 143.2016
```
