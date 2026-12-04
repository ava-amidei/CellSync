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
