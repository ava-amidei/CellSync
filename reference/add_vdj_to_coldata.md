# Add VDJ clonotype annotations to colData

Compute clonotypes from a VDJ altExp and add per-cell summaries to
colData.

## Usage

``` r
add_vdj_to_coldata(
  sce,
  vdj_altExp = c("VDJ", "vdj"),
  vdj_assay_candidates = c("counts", "read_counts"),
  sample_col_candidates = c("Sample", "full_sample_name", "sample_name", "sample",
    "Sample_ID"),
  sample_col_out = "full_sample_name",
  clonotype_freq_col = "clonotype_freq",
  primary_clonotype_col = "PrimaryClonotype",
  vdj_chain = "full",
  light_chain_only = FALSE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain VDJ altExp with counts assay.

- vdj_altExp:

  character vector; candidate VDJ altExp names.

- vdj_assay_candidates:

  character vector; candidate assay names for VDJ counts.

- sample_col_candidates:

  character vector; candidate colData sample columns.

- sample_col_out:

  character(1); output colData column for sample names.

- clonotype_freq_col:

  character(1); colData column to store clonotype frequency.

- primary_clonotype_col:

  character(1); colData column to store primary clonotype.

- vdj_chain:

  character(1); "full" (default), "heavy", or "light" to control which
  clonotype is mirrored to \`primary_clonotype_col\` and
  \`clonotype_freq_col\` (when those are custom columns).

- light_chain_only:

  logical(1); convenience alias for \`vdj_chain = "light"\`.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`sce\` (updated) and \`clone_table\` (data.frame).

## Details

Always adds canonical full/heavy/light VDJ columns to colData:
\`PrimaryClonotype\`, \`clonotype_freq\`, \`PrimaryHeavyClonotype\`,
\`heavy_clonotype_freq\`, \`PrimaryLightClonotype\`, and
\`light_clonotype_freq\`. Also writes \`selected_primary_clonotype\`,
\`selected_clonotype_freq\`, and \`selected_vdj_chain\`. If
\`primary_clonotype_col\`/\`clonotype_freq_col\` are custom names, the
selected chain is mirrored there for convenience.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  vdj_counts <- matrix(0, nrow = 2, ncol = 2,
    dimnames = list(c("IGHV1", "IGHJ1"), c("cell1", "cell2")))
  vdj_counts["IGHV1", "cell1"] <- 5
  vdj_counts["IGHJ1", "cell1"] <- 5
  vdj_sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = vdj_counts)
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(0, 1, 2)),
    colData = S4Vectors::DataFrame(sample = c("S1", "S1"), row.names = c("cell1", "cell2"))
  )
  SingleCellExperiment::altExp(sce, "VDJ") <- vdj_sce
  add_vdj_to_coldata(sce)
}
#> $sce
#> class: SingleCellExperiment 
#> dim: 1 2 
#> metadata(0):
#> assays(1): counts
#> rownames: NULL
#> rowData names(0):
#> colnames(2): cell1 cell2
#> colData names(11): sample full_sample_name ... light_clonotype_freq
#>   selected_clonotype_freq
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(1): VDJ
#> 
#> $clone_table
#>    Cell IGH1 IGH.Counts.1 IGL1 IGL.Counts.1 IGH2 IGH.Counts.2 IGL2 IGL.Counts.2
#> 1 cell1   NA           NA   NA           NA   NA           NA   NA           NA
#>   PrimaryClonotype SecondaryClonotype PrimaryHeavyClonotype
#> 1             <NA>               <NA>                  <NA>
#>   PrimaryLightClonotype clonotype full_sample_name clonotype_freq
#> 1                  <NA>      <NA>               S1             NA
#>   heavy_clonotype_freq light_clonotype_freq
#> 1                   NA                   NA
#> 
```
