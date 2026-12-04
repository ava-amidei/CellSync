# Write TAP clone summary CSV

Build a clone-level summary table and write \`\<TAP-ID\>\_summary.csv\`
with: TAP ID, clone number, clone fraction, somatic mutation labels
(HET/HOM), LOH labels, focal copy number for key genes, chromosome-arm
copy number (chr1-22 p/q), and normalized protein expression per clone
(z-scored by default).

## Usage

``` r
write_tap_clone_summary(
  clone_res = NULL,
  sce = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  sample_id = NULL,
  tap_id = NULL,
  protein_assay = c("clr", "dsb", "logcounts", "counts", "Protein", "ADT", "adt"),
  protein_scale = c("zscore", "raw"),
  protein_altExp = c("Protein", "protein"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_arm_altExp = c("CNV_arm", "cnv_arm"),
  cnv_assay = c("copy_number", "centered", "cn_centered", "log2ratio", "counts"),
  out_dir = ".",
  write_csv = TRUE,
  out_path = NULL,
  mutation_sep = ", ",
  loh_sep = ", ",
  verbose = TRUE
)
```

## Arguments

- clone_res:

  list or NULL; output from \`infer_clones()\` containing \`sce\` and
  \`clone_info\`.

- sce:

  SingleCellExperiment or NULL; used if \`clone_res\` is not provided.

- clone_info:

  list or NULL; clone info list if \`clone_res\` is not provided.

- clone_out_dir:

  character(1) or NULL; clone output directory containing
  \`step6_clone_variant_labels\_\*.csv\`.

- sample_id:

  character(1) or NULL; sample override for selecting clone rows.

- tap_id:

  character(1) or NULL; TAP ID override (for output filename and
  \`TAP_ID\` column). If NULL, parsed from \`sample_id\`.

- protein_assay:

  character vector; candidate protein assays to summarize.

- protein_scale:

  character(1); protein summary scale: \`"zscore"\` (default) or
  \`"raw"\` to return clone-level normalized protein means without
  z-scoring.

- protein_altExp:

  character vector; candidate Protein altExp names.

- cnv_altExp:

  character vector; candidate CNV altExp names.

- cnv_arm_altExp:

  character vector; candidate CNV arm altExp names.

- cnv_assay:

  character vector; candidate CNV assays for copy-number values.

- out_dir:

  character(1); output directory when \`out_path\` is NULL.

- write_csv:

  logical(1); whether to write CSV output.

- out_path:

  character(1) or NULL; explicit output CSV path.

- mutation_sep:

  character(1); separator for somatic mutation labels.

- loh_sep:

  character(1); separator for LOH labels.

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame summary table. When \`write_csv = TRUE\`, an \`out_path\`
attribute is attached.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
out <- write_tap_clone_summary(clone_res = fit, out_dir = tempfile(),
                               verbose = FALSE)
out
#>                  TAP_ID Clone_number  Fraction
#> TAP-0000_C0001 TAP-0000            1 0.4380165
#> TAP-0000_C0002 TAP-0000            2 0.5619835
#>                           Somatic_coding_nonsynonymous_mutations LOH_genes
#> TAP-0000_C0001 chr12:25,245,350:C/T HET, chr17:7,673,802:C/T HET      <NA>
#> TAP-0000_C0002                          chr12:25,245,350:C/T HET      <NA>
#>                CN_TP53 CN_CRBN CN_TNFSRF17 CN_TRAF3 CN_MYC CN_CDKN2C CN_RB1
#> TAP-0000_C0001      NA      NA          NA       NA     NA        NA     NA
#> TAP-0000_C0002      NA      NA          NA       NA     NA        NA     NA
#>                CN_GPRC5D CN_chr1p CN_chr1q CN_chr2p CN_chr2q CN_chr3p CN_chr3q
#> TAP-0000_C0001        NA 2.165144 2.910441 2.012340 2.036399 2.077657 2.093125
#> TAP-0000_C0002        NA 2.110754 2.900477 1.919516 2.005913 2.038742 2.092991
#>                CN_chr4p CN_chr4q CN_chr5p CN_chr5q CN_chr6p CN_chr6q CN_chr7p
#> TAP-0000_C0001 2.111607 2.009272 2.006283 1.989710 1.964827 1.938622 1.907461
#> TAP-0000_C0002 2.084491 1.971416 1.968063 2.062941 2.083362 2.065493 1.929767
#>                CN_chr7q CN_chr8p CN_chr8q CN_chr9p CN_chr9q CN_chr10p CN_chr10q
#> TAP-0000_C0001 2.044007 1.974609 2.070476 2.054286 2.053842  1.970395  2.039887
#> TAP-0000_C0002 2.040263 2.055485 2.011276 2.059600 1.970025  1.998416  2.042408
#>                CN_chr11p CN_chr11q CN_chr12p CN_chr12q CN_chr13p CN_chr13q
#> TAP-0000_C0001  2.011733  1.924600  1.929162  2.123280        NA 0.9921161
#> TAP-0000_C0002  2.024244  1.927524  2.012254  2.068269        NA 0.9761296
#>                CN_chr14p CN_chr14q CN_chr15p CN_chr15q CN_chr16p CN_chr16q
#> TAP-0000_C0001        NA  1.959381        NA  2.022153  1.990165  1.939217
#> TAP-0000_C0002        NA  1.973934        NA  1.984526  2.085894  1.843508
#>                CN_chr17p CN_chr17q CN_chr18p CN_chr18q CN_chr19p CN_chr19q
#> TAP-0000_C0001  2.077699  2.052059  1.959489  2.071601        NA  2.019127
#> TAP-0000_C0002  2.067689  2.103271  1.986669  2.070066        NA  1.973631
#>                CN_chr20p CN_chr20q CN_chr21p CN_chr21q CN_chr22p CN_chr22q
#> TAP-0000_C0001  2.054279  1.782575        NA  2.082600        NA  2.009879
#> TAP-0000_C0002  1.969021  1.826693        NA  1.963497        NA  1.908816
#>                CD117(c-kit) CD138(Syndecan-1)       CD19 CD200(OX2)       CD22
#> TAP-0000_C0001    0.7071068         0.7071068  0.7071068  0.7071068  0.7071068
#> TAP-0000_C0002   -0.7071068        -0.7071068 -0.7071068 -0.7071068 -0.7071068
#>                CD269(BCMA)       CD28        CD3 CD307e(FcRL5)       CD33
#> TAP-0000_C0001   0.7071068  0.7071068  0.7071068     0.7071068  0.7071068
#> TAP-0000_C0002  -0.7071068 -0.7071068 -0.7071068    -0.7071068 -0.7071068
#>                      CD38       CD45       CD47 CD56(NCAM)        CD7
#> TAP-0000_C0001  0.7071068  0.7071068  0.7071068  0.7071068 -0.7071068
#> TAP-0000_C0002 -0.7071068 -0.7071068 -0.7071068 -0.7071068  0.7071068
#>                CD81(TAPA-1)       CD83     GPRC5D     HLA-DR      mmIgG
#> TAP-0000_C0001    0.7071068  0.7071068  0.7071068  0.7071068 -0.7071068
#> TAP-0000_C0002   -0.7071068 -0.7071068 -0.7071068 -0.7071068  0.7071068
```
