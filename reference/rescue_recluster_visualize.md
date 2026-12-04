# Rescue visualization for samples with missing silhouette score

If a sample has NA silhouette and at least \`min_cells\` total cells,
re-embed that sample using DSB-normalized Protein and compute new
clusters for visualization. This mirrors \`visualize_cell_types()\`
output but only runs on rescue-eligible samples.

## Usage

``` r
rescue_recluster_visualize(
  clustered,
  cfg = NULL,
  min_cells = 100L,
  max_cells = NULL,
  force_samples = NULL,
  protein_assay = "dsb",
  rescue_use_pca = FALSE,
  protein_max_features = NULL,
  umap_n_neighbors = NULL,
  umap_min_dist = NULL,
  umap_coords = NULL,
  marker_zscore = FALSE,
  umap_point_size = NULL,
  filter_low_quality = FALSE,
  cluster_id_map = NULL,
  cluster_method = NULL,
  cluster_k_values = NULL,
  kmeans_nstart = NULL,
  leiden_k = NULL,
  leiden_resolution = NULL,
  cluster_embedding = NULL,
  vdj_sparsity_correction = NULL,
  vdj_sparsity_tumor_seed_frac_min = NULL,
  vdj_sparsity_non_seed_frac_min = NULL,
  vdj_sparsity_min_seed_total = NULL,
  vdj_sparsity_min_tumor_seed_n = NULL,
  cluster_assay_label = NULL,
  save_panel = TRUE,
  panel_path = NULL,
  panel_width = NULL,
  panel_height = NULL,
  panel_dpi = 300,
  out_dir = NULL,
  verbose = TRUE
)
```

## Arguments

- clustered:

  list; output from \`cluster_and_label()\` or \`assign_cell_types()\`
  (must include \`sce\` and \`per_cell\`).

- cfg:

  list or NULL; classification configuration (same one used originally).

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

- umap_n_neighbors:

  integer(1) or NULL; UMAP neighbors override.

- umap_min_dist:

  numeric(1) or NULL; UMAP min_dist override.

- umap_coords:

  list/matrix/data.frame or NULL; existing UMAP coordinates to score
  silhouettes when \`per_cell\` lacks \`UMAP1/UMAP2\`.

- marker_zscore:

  logical(1); z-score marker expression.

- umap_point_size:

  numeric(1) or NULL; point size for UMAP plots.

- filter_low_quality:

  logical(1); drop \`low_quality\` cells before rescue
  embedding/clustering (QC-pass cells only).

- cluster_id_map:

  named vector/list or NULL; cluster ID remapping.

- cluster_method:

  character(1) or NULL; clustering method override.

- cluster_k_values:

  numeric/integer vector or NULL; k values override.

- kmeans_nstart:

  integer(1) or NULL; kmeans nstart override.

- leiden_k:

  integer(1) or NULL; Leiden k override.

- leiden_resolution:

  numeric(1) or NULL; Leiden resolution override.

- cluster_embedding:

  character(1) or NULL; embedding used for clustering.

- vdj_sparsity_correction:

  logical(1) or NULL; override for VDJ sparsity correction during rescue
  assignment.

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

- cluster_assay_label:

  character(1) or NULL; subtitle for the cluster plot.

- save_panel:

  logical(1); save a combined panel plot.

- panel_path:

  character(1) or NULL; output panel path.

- panel_width:

  numeric(1) or NULL; panel width.

- panel_height:

  numeric(1) or NULL; panel height.

- panel_dpi:

  integer(1); panel DPI.

- out_dir:

  character(1) or NULL; output directory for panel path resolution.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`sce\`, \`umap\`, \`clusters\`, \`plots\`, \`panel_path\`,
\`silhouette_before\`, and \`rescued_samples\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
cfg <- default_cell_classification_config()
feat <- build_features_and_seeds(sce, cfg)
cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
vis <- rescue_recluster_visualize(cl, cfg = cfg, min_cells = 50L,
                                  force_samples = "TAP-0000",
                                  save_panel = FALSE, verbose = FALSE)
vis$rescued_samples
#> [1] "TAP-0000"
```
