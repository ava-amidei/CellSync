# Get marker expression vector

Retrieve marker expression from Protein altExp assays or colData.

## Usage

``` r
get_marker_vector(sce, cfg, sample_vec, markers)
```

## Arguments

- sce:

  SingleCellExperiment; may include Protein altExp with assays listed in
  \`cfg\$protein_assay\`.

- cfg:

  list; configuration list.

- sample_vec:

  character vector (length = ncol(sce)); sample IDs per cell.

- markers:

  character vector; marker names to extract.

## Value

numeric vector of marker expression values (length = ncol(sce)).

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  prot <- matrix(1:4, nrow = 2, dimnames = list(c("CD3", "CD4"), c("c1", "c2")))
  prot_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = prot))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 1, 2)))
  SingleCellExperiment::altExp(sce, "Protein") <- prot_sce
  cfg <- default_cell_classification_config()
  get_marker_vector(sce, cfg, sample_vec = c("S1", "S1"), markers = c("CD3"))
}
#> Warning: 'colnames(value)' are not the same as 'colnames(x)' for 'altExp<-'.
#> This will be an error in the next release of Bioconductor.
#> [1] 1 3
```
