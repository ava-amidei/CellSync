# Build protein feature matrix for embeddings

Extract a cells x markers matrix from the Protein altExp, with optional
variance-based feature capping and scaling.

## Usage

``` r
.protein_matrix_for_embedding(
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

  integer indices for cells.

- cfg:

  list; configuration list.

- assay_candidates:

  character vector or NULL; assays to try.

- scale_features:

  logical(1); z-score markers.

## Value

numeric matrix (cells x markers).
