# Compute per-sample PCA embedding from Protein altExp

Compute a 2D PCA embedding using Protein assays for a single sample.

## Usage

``` r
.compute_pca_from_protein(
  sce,
  cells,
  cfg,
  assay_candidates = NULL,
  scale_features = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment.

- cells:

  integer or character vector of cell indices/IDs for one sample.

- cfg:

  list; configuration list.

- assay_candidates:

  character vector or NULL; default uses \`cfg\$protein_assay\`.

- scale_features:

  logical(1); z-score markers before PCA.

## Value

numeric matrix (cells x 2) with columns \`UMAP1\` and \`UMAP2\`
(PC1/PC2).
