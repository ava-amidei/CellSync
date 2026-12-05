# Visualize cell types without labeling

Compute per-sample UMAPs and clusters and return plotting objects.

## Usage

``` r
visualize_cell_types(
  sce,
  cfg = NULL,
  out_dir = NULL,
  protein_assay = NULL,
  protein_normalization = NULL,
  cluster_assay = NULL,
  seed_variants = NULL,
  vis_markers = NULL,
  variant_overlay = NULL,
  include_vdj_plots = TRUE,
  marker_zscore = FALSE,
  umap_point_size = NULL,
  umap_min_dist = NULL,
  umap_n_neighbors = NULL,
  cluster_min_features = NULL,
  cluster_max_features = NULL,
  cluster_id_map = NULL,
  cluster_method = NULL,
  cluster_k_values = NULL,
  kmeans_nstart = NULL,
  leiden_k = NULL,
  leiden_resolution = NULL,
  cluster_embedding = NULL,
  cluster_assay_label = NULL,
  save_panel = TRUE,
  panel_path = NULL,
  panel_width = NULL,
  panel_height = NULL,
  panel_dpi = 300,
  vdj_chain = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain VAF (and optionally DP) assays.

- cfg:

  list or NULL; configuration overrides.

- out_dir:

  character(1) or NULL; output directory for panel plots.

- protein_assay:

  character(1) or NULL; protein assay override.

- protein_normalization:

  character(1) or NULL; \`"dsb"\` or \`"clr"\`.

- cluster_assay:

  character(1) or NULL; assay used for embedding/clustering: \`"vaf"\`
  or \`"protein"\`.

- seed_variants:

  character vector or NULL; optional variant or gene names used when
  \`cfg\$seed_method = "variant"\`. Cells with NGT \`1\` or \`2\` for
  any matched query are tumor seeds; cells with NGT \`0\` for all
  matched queries are reference seeds.

- vis_markers:

  character vector or NULL; markers to show in the UMAP expression
  panels. \`NULL\` uses the default panel.

- variant_overlay:

  character vector or NULL; optional variant or gene names to overlay on
  the UMAP using per-cell NGT values \`0\`, \`1\`, \`2\`, and \`3\`. If
  \`NULL\`, variant overlay panels are skipped.

- include_vdj_plots:

  logical(1); include clonotype/VDJ UMAP panels.

- marker_zscore:

  logical(1); z-score marker expression.

- umap_point_size:

  numeric(1) or NULL; point size for UMAP plots.

- umap_min_dist:

  numeric(1) or NULL; UMAP min_dist override.

- umap_n_neighbors:

  integer(1) or NULL; UMAP neighbors override.

- cluster_min_features:

  integer(1) or NULL; minimum number of cells with a variant present to
  keep that variant (VAF-based embeddings).

- cluster_max_features:

  integer(1) or NULL; maximum number of variants to keep
  (highest-variance) for VAF-based embeddings.

- cluster_id_map:

  named vector/list or NULL; cluster ID remapping.

- cluster_method:

  character(1) or NULL; clustering method override.

- cluster_k_values:

  integer vector or NULL; k values to evaluate.

- kmeans_nstart:

  integer(1) or NULL; kmeans nstart.

- leiden_k:

  integer(1) or NULL; Leiden k.

- leiden_resolution:

  numeric(1) or NULL; Leiden resolution.

- cluster_embedding:

  character(1) or NULL; "umap" or "pca".

- cluster_assay_label:

  character(1) or NULL; optional subtitle for the cluster plot (e.g.,
  "VAF assay clustering").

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

- vdj_chain:

  character(1) or NULL; VDJ chain mode for clonotype-based
  seeding/plots: \`"full"\`, \`"heavy"\`, or \`"light"\`. For
  visualization only, \`"all"\` adds chain-specific clonotype UMAPs to
  \`plots\` as \`umap_clonotype_full\`, \`umap_clonotype_heavy\`, and
  \`umap_clonotype_light\`.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional configuration overrides.

## Value

list with \`sce\`, \`umap\`, \`clusters\`, \`plots\`, and
\`panel_path\`.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE) &&
    requireNamespace("uwot", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE)) {
  vaf <- matrix(runif(20), nrow = 4)
  dp <- matrix(10, nrow = 4, ncol = 5)
  coldata <- S4Vectors::DataFrame(sample = rep("S1", ncol(vaf)))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
                                                    colData = coldata)
  visualize_cell_types(sce, save_panel = FALSE)
}
#> $sce
#> class: SingleCellExperiment 
#> dim: 4 5 
#> metadata(0):
#> assays(2): VAF DP
#> rownames: NULL
#> rowData names(0):
#> colnames(5): cell_1 cell_2 cell_3 cell_4 cell_5
#> colData names(1): sample
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
#> 
#> $umap
#>     cell sample        UMAP1      UMAP2
#> 1 cell_1     S1  0.671209431 -0.5845291
#> 2 cell_2     S1  1.037583923  0.2494720
#> 3 cell_3     S1 -0.647497082 -0.5655829
#> 4 cell_4     S1 -1.055150890  0.3765338
#> 5 cell_5     S1 -0.006145382  0.5241063
#> 
#> $clusters
#> cell_1 cell_2 cell_3 cell_4 cell_5 
#>      1      1      2      2      2 
#> 
#> $plots
#> $plots$umap_clusters

#> 
#> $plots$umap_seeds
#> NULL
#> 
#> $plots$marker_plots
#> $plots$marker_plots$CD38

#> 
#> $plots$marker_plots$CD138

#> 
#> $plots$marker_plots$CD3

#> 
#> $plots$marker_plots$CD7

#> 
#> 
#> $plots$variant_plots
#> list()
#> 
#> $plots$umap_marker_cell_type
#> NULL
#> 
#> $plots$umap_marker_cell_type_per_cell
#> NULL
#> 
#> $plots$umap_clonotype

#> 
#> $plots$umap_cd38

#> 
#> $plots$umap_cd138

#> 
#> $plots$umap_cd3

#> 
#> $plots$umap_cd7

#> 
#> 
#> $panel_path
#> NULL
#> 
```
