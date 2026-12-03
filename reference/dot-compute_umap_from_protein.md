# Compute per-sample UMAP embedding from Protein altExp

Compute a 2D UMAP embedding using DSB-normalized Protein assays for a
single sample.

## Usage

``` r
.compute_umap_from_protein(
  sce,
  cells,
  cfg,
  assay_candidates = NULL,
  scale_features = TRUE,
  pca_before_umap = FALSE,
  pca_components = 30L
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

  logical(1); z-score markers before UMAP.

- pca_before_umap:

  logical(1); reduce features with PCA before UMAP.

- pca_components:

  integer(1); number of PCs used when \`pca_before_umap = TRUE\`.

## Value

numeric matrix (cells x 2) with columns \`UMAP1\` and \`UMAP2\`.
