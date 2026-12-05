# Clone-level feature table

Build a per-clone table with clone fractions, mutation labels, CNV
values, and protein marker summaries. Designed to run after
\`infer_clones()\` on a single sample or on per-sample results produced
by \`cohort_clones()\`.

## Usage

``` r
clone_feature_table(
  clone_res = NULL,
  sce = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  sample_id = NULL,
  tap_id_trim = FALSE,
  protein_assay = c("dsb", "clr", "logcounts", "counts", "Protein", "ADT", "adt"),
  protein_altExp = c("Protein", "protein"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_arm_altExp = c("CNV_arm", "cnv_arm"),
  gene_coords = NULL,
  mutation_sep = "; ",
  include_genotype = TRUE,
  write_csv = FALSE,
  out_path = NULL,
  verbose = TRUE
)
```

## Arguments

- clone_res:

  list or NULL; output from \`infer_clones()\` (or a \`.clones.rds\`)
  that contains \`sce\` and \`clone_info\`.

- sce:

  SingleCellExperiment or NULL; used if \`clone_res\` is not provided.

- clone_info:

  list or NULL; clone info list if \`clone_res\` is not provided.

- clone_out_dir:

  character(1) or NULL; directory with clone outputs (used to read
  \`step6_clone_variant_labels\_\*.csv\` if present).

- sample_id:

  character(1) or NULL; optional sample ID override.

- tap_id_trim:

  logical(1); if TRUE, extract the numeric portion from \`TAP-####\`
  (default FALSE).

- protein_assay:

  character vector; candidate protein assays to summarize.

- protein_altExp:

  character vector; candidate Protein altExp names.

- cnv_altExp:

  character vector; candidate CNV altExp names.

- cnv_arm_altExp:

  character vector; candidate CNV arm altExp names.

- gene_coords:

  data.frame or NULL; optional gene coordinate overrides with columns
  \`gene\`, \`chrom\`, \`start\`, and \`end\` (hg38). If NULL, gene
  positions are inferred from variant rowData when possible.

- mutation_sep:

  character(1); separator for mutation labels.

- include_genotype:

  logical(1); prepend genotype labels (HET/HOM/LOH) when building
  mutation strings (default TRUE).

- write_csv:

  logical(1); write the table to \`out_path\` if TRUE.

- out_path:

  character(1) or NULL; path for CSV output (required if \`write_csv\`
  is TRUE).

- verbose:

  logical(1); whether to emit progress messages.

## Value

data.frame with the requested columns.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
feat <- clone_feature_table(clone_res = fit, verbose = FALSE)
head(feat)
#>     TAP_ID    Clone  Fraction                                         Mutations
#> 1 TAP-0000 Clone 01 0.4380165 [HET] chr12:25245350:C/T; [HET] chr17:7673802:C/T
#> 2 TAP-0000 Clone 02 0.5619835                          [HET] chr12:25245350:C/T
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
#> 1 17.93112     4.288280          31.75897 4.819223   11.68646 5.096610
#> 2 16.84378     4.117799          31.35461 4.797338   11.38253 4.451816
#>   CD269(BCMA)     CD28      CD3 CD307e(FcRL5)     CD33       CD45     CD47
#> 1    32.59292 5.157401 3.799326      17.76656 6.841277 -0.4474882 13.82439
#> 2    31.92049 4.984278 3.147502      16.70154 5.897151 -0.5670309 12.90862
#>   CD56(NCAM)      CD7 CD81(TAPA-1)     CD83 GPRC5D_(5026_Custom)   HLA-DR
#> 1   13.79678 4.738665     8.494156 4.409293             22.05175 3.705496
#> 2   13.09457 4.778913     7.647396 4.053227             21.49929 3.395672
#>      mmIgG   GPRC5D
#> 1 4.168368 22.05175
#> 2 4.464095 21.49929
```
