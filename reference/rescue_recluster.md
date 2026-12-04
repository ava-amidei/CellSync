# Rescue reclustering for samples with missing silhouette score

Wrapper that runs \`rescue_recluster_visualize()\` and
\`rescue_recluster_assign()\` to recompute labels for rescue-eligible
samples.

## Usage

``` r
rescue_recluster(
  clustered,
  cfg = default_cell_classification_config(),
  min_cells = 100L,
  max_cells = NULL,
  force_samples = NULL,
  protein_assay = "dsb",
  rescue_use_pca = FALSE,
  protein_max_features = NULL,
  umap_point_size = NULL,
  umap_n_neighbors = NULL,
  umap_min_dist = NULL,
  filter_low_quality = FALSE,
  umap_coords = NULL,
  vdj_sparsity_correction = NULL,
  vdj_sparsity_tumor_seed_frac_min = NULL,
  vdj_sparsity_non_seed_frac_min = NULL,
  vdj_sparsity_min_seed_total = NULL,
  vdj_sparsity_min_tumor_seed_n = NULL,
  write_plots = TRUE,
  verbose = TRUE
)
```

## Arguments

- clustered:

  list; output from \`cluster_and_label()\` or \`assign_cell_types()\`.

- cfg:

  list; classification configuration (same one used originally).

- min_cells:

  integer(1); minimum total cells required to attempt rescue.

- max_cells:

  integer(1) or NULL; maximum total cells allowed for rescue per sample
  (samples above this are skipped).

- force_samples:

  character vector or NULL; sample IDs to force into rescue eligibility
  even when silhouette is finite. \`min_cells\`/\`max_cells\` gates
  still apply.

- protein_assay:

  character vector or NULL; Protein assays to try (default \`"dsb"\`).

- rescue_use_pca:

  logical(1); apply PCA before UMAP for rescue embedding.

- protein_max_features:

  integer(1) or NULL; maximum number of protein markers
  (highest-variance) to keep for protein UMAP.

- umap_point_size:

  numeric(1) or NULL; point size for UMAP plots.

- umap_n_neighbors:

  integer(1) or NULL; UMAP neighbors override.

- umap_min_dist:

  numeric(1) or NULL; UMAP min_dist override.

- filter_low_quality:

  logical(1); drop \`low_quality\` cells before rescue
  embedding/clustering (QC-pass cells only).

- umap_coords:

  list/matrix/data.frame or NULL; existing UMAP coordinates to score
  silhouettes when \`per_cell\` lacks \`UMAP1/UMAP2\`.

- vdj_sparsity_correction:

  logical(1) or NULL; override for VDJ sparsity correction used during
  rescue assignment.

- vdj_sparsity_tumor_seed_frac_min:

  numeric(1) or NULL; override for minimum tumor-seed fraction used by
  VDJ sparsity correction.

- vdj_sparsity_non_seed_frac_min:

  numeric(1) or NULL; override for minimum non-seed fraction used by VDJ
  sparsity correction.

- vdj_sparsity_min_seed_total:

  integer(1) or NULL; override for minimum seeded cells required by VDJ
  sparsity correction.

- vdj_sparsity_min_tumor_seed_n:

  integer(1) or NULL; override for minimum tumor-seed count required by
  VDJ sparsity correction.

- write_plots:

  logical(1); whether to write QC plots.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list like \`assign_cell_types()\` plus \`silhouette_before\`,
\`silhouette_after\`, and \`rescued_samples\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
cfg <- default_cell_classification_config()
feat <- build_features_and_seeds(sce, cfg)
cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
rr <- rescue_recluster(cl, cfg = cfg, min_cells = 50L, write_plots = FALSE,
                       verbose = FALSE)
rr$rescued_samples
#> character(0)
```
