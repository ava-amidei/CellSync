# Compute arm-level copy number summaries

Aggregate per-bin copy number to chromosome arms using median per arm.

## Usage

``` r
.compute_arm_level_cn(
  copy_number_full,
  rd_cnv,
  col_data,
  arm_boundaries = NULL
)
```

## Arguments

- copy_number_full:

  matrix-like; bin-by-cell copy number matrix.

- rd_cnv:

  data.frame or DataFrame; CNV rowData with CHROM/START/END.

- col_data:

  data.frame or DataFrame; colData for the resulting object.

- arm_boundaries:

  data.frame or NULL; custom arm boundaries.

## Value

SummarizedExperiment with a \`copy_number\` assay per chromosome arm, or
NULL if required columns are missing.

## Examples

``` r
cn <- matrix(2, nrow = 2, ncol = 2)
rd <- data.frame(CHROM = c("chr1", "chr1"), START = c(1, 100), END = c(50, 150))
cd <- data.frame(row.names = c("cell1", "cell2"))
.compute_arm_level_cn(cn, rd, cd)
#> class: SummarizedExperiment 
#> dim: 1 2 
#> metadata(0):
#> assays(1): copy_number
#> rownames(1): chr1p
#> rowData names(4): chrom arm start end
#> colnames(2): cell1 cell2
#> colData names(0):
```
