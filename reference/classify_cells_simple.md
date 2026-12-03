# Classify cells (simple workflow)

End-to-end cell classification using VAF-based embeddings and seed
labels.

## Usage

``` r
classify_cells_simple(
  sce,
  cfg = NULL,
  write_plots = TRUE,
  out_dir = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain VAF (and optionally DP) assays.

- cfg:

  list or NULL; configuration overrides.

- write_plots:

  logical(1); whether to write QC plots.

- out_dir:

  character(1) or NULL; output directory for plots.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional configuration overrides.

## Value

list with \`sce\`, \`per_cell\`, \`cluster_log\`, \`cluster_plots\`,
\`biology_qc_plot\`, and \`config\`.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("uwot", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE)) {
  vaf <- matrix(runif(20), nrow = 4)
  dp <- matrix(10, nrow = 4, ncol = 5)
  coldata <- S4Vectors::DataFrame(sample = rep("S1", ncol(vaf)))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
                                                    colData = coldata)
  classify_cells_simple(sce, write_plots = FALSE)
}
#> Building features and seeds...
#> Clustering and labeling cells...
#> Warning: check_reference_arm(): sample 'sample' -- NO_REFERENCE (tumour 0 / reference 3).
#>   Somatic and LOH calling are not possible. Use call_variants_tumor_only(). CNV needs allow_algorithmic_ref = TRUE and becomes relative to the dominant clone; infer_clones() runs unchanged.
#>   [reference arm] sample                       no_reference             tumour     0 / reference     3
#> $sce
#> class: SingleCellExperiment 
#> dim: 4 5 
#> metadata(6): cell_classification_seed_method
#>   cell_classification_cluster_method ...
#>   cell_classification_cluster_embedding reference_arm_qc
#> assays(2): VAF DP
#> rownames: NULL
#> rowData names(0):
#> colnames(5): cell_1 cell_2 cell_3 cell_4 cell_5
#> colData names(5): sample seed_label cell_classification final_label
#>   cluster_label
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
#> 
#> $per_cell
#>     cell patient sample clonotype low_ref_expr high_tumor_expr tumor_seed
#> 1 cell_1      S1     S1      <NA>           NA              NA      FALSE
#> 2 cell_2      S1     S1      <NA>           NA              NA      FALSE
#> 3 cell_3      S1     S1      <NA>           NA              NA      FALSE
#> 4 cell_4      S1     S1      <NA>           NA              NA      FALSE
#> 5 cell_5      S1     S1      <NA>           NA              NA      FALSE
#>   ref_seed init_label       UMAP1      UMAP2 seed_label cluster_id
#> 1       NA  reference -0.05666974  0.7962423       <NA>          1
#> 2     TRUE  reference -0.41037967 -0.6139654  reference          2
#> 3       NA  reference -0.94455459  0.3918720       <NA>          1
#> 4     TRUE  reference  0.84783611  0.2234617  reference          2
#> 5     TRUE  reference  0.56376789 -0.7976107  reference          2
#>   cluster_assignment final_label    cluster_label
#> 1               <NA>   ambiguous S1_k01_ambiguous
#> 2          reference   reference S1_k02_reference
#> 3               <NA>   ambiguous S1_k01_ambiguous
#> 4          reference   reference S1_k02_reference
#> 5          reference   reference S1_k02_reference
#> 
#> $cluster_log
#>   sample cluster n_cells n_seed_tumor n_seed_ref n_seed_ambiguous
#> 1     S1       1       2            0          2                0
#> 2     S1       2       3            0          3                0
#>   frac_seed_tumor frac_seed_ref frac_seed_ambiguous ambiguous_override_used
#> 1               0             1                   0                   FALSE
#> 2               0             1                   0                   FALSE
#>   sparsity_correction_used  assigned ref_threshold_used tumor_cluster_id
#> 1                    FALSE      <NA>                0.5               NA
#> 2                    FALSE reference                0.5               NA
#> 
#> $cluster_plots
#> character(0)
#> 
#> $biology_qc_plot
#> NULL
#> 
#> $config
#> $config$vaf_assay
#> [1] "VAF" "vaf"
#> 
#> $config$dp_assay
#> [1] "DP" "dp"
#> 
#> $config$ngt_assay
#> [1] "NGT" "ngt"
#> 
#> $config$vaf_threshold
#> [1] 0
#> 
#> $config$dp_threshold
#> [1] 0
#> 
#> $config$cluster_min_features
#> [1] 5
#> 
#> $config$cluster_max_features
#> [1] 200
#> 
#> $config$patient_col
#> [1] "PPID"    "Patient" "patient" "Sample" 
#> 
#> $config$sample_col
#> [1] "Sample"      "sample"      "sample_name" "Sample_ID"  
#> 
#> $config$vdj_col_candidates
#> [1] "PrimaryClonotype" "clonotype"        "clonotype_ID"     "clonotype_id"    
#> 
#> $config$vdj_chain
#> [1] "full"
#> 
#> $config$vdj_heavy_col_candidates
#> [1] "PrimaryHeavyClonotype" "IGH1"                 
#> 
#> $config$vdj_light_col_candidates
#> [1] "PrimaryLightClonotype" "IGL1"                 
#> 
#> $config$protein_altExp
#> [1] "Protein"
#> 
#> $config$protein_assay
#> [1] "dsb"       "clr"       "logcounts" "counts"    "Protein"  
#> 
#> $config$protein_max_features
#> NULL
#> 
#> $config$cluster_assay
#> [1] "vaf"
#> 
#> $config$cell_type_markers
#> NULL
#> 
#> $config$vis_markers
#> [1] "CD38"  "CD138" "CD3"   "CD7"  
#> 
#> $config$seed_variants
#> NULL
#> 
#> $config$variant_overlay
#> NULL
#> 
#> $config$low_ref_exprs
#> NULL
#> 
#> $config$high_tumor_exprs
#> NULL
#> 
#> $config$high_ref_exprs
#> NULL
#> 
#> $config$auto_add_vdj
#> [1] TRUE
#> 
#> $config$exprs_use_zscore
#> [1] FALSE
#> 
#> $config$low_ref_z_cut
#> [1] -0.1
#> 
#> $config$high_tumor_z_cut
#> [1] 0.1
#> 
#> $config$low_ref_quantile
#> [1] 0.5
#> 
#> $config$high_tumor_quantile
#> [1] 0.9
#> 
#> $config$cd138_rowname
#> [1] "CD138"
#> 
#> $config$cd138_low_quantile
#> [1] 0.5
#> 
#> $config$cd138_use_zscore
#> [1] FALSE
#> 
#> $config$cd138_z_cut
#> [1] -0.1
#> 
#> $config$kmeans_nstart
#> [1] 50
#> 
#> $config$cluster_majority_min
#> [1] 0.5
#> 
#> $config$cluster_min_seed_n
#> [1] 3
#> 
#> $config$ambiguous_max_frac
#> [1] 0.75
#> 
#> $config$vdj_sparsity_correction
#> [1] FALSE
#> 
#> $config$vdj_sparsity_tumor_seed_frac_min
#> [1] 0.3
#> 
#> $config$vdj_sparsity_non_seed_frac_min
#> [1] 0.25
#> 
#> $config$vdj_sparsity_min_seed_total
#> [1] 20
#> 
#> $config$vdj_sparsity_min_tumor_seed_n
#> [1] 10
#> 
#> $config$ref_low_expr_hi_sd
#> [1] 1
#> 
#> $config$vdj_only_reference
#> [1] FALSE
#> 
#> $config$vdj_reference_seed_mode
#> [1] "no_clonotype"
#> 
#> $config$enforce_two_clusters
#> [1] FALSE
#> 
#> $config$seed_method
#> [1] "vdj"
#> 
#> $config$cluster_method
#> [1] "hclust"
#> 
#> $config$leiden_k
#> [1] 30
#> 
#> $config$leiden_resolution
#> [1] 0.1
#> 
#> $config$cluster_embedding
#> [1] "umap"
#> 
#> $config$cluster_k_values
#> [1] 4 3 2
#> 
#> $config$cluster_score_weight
#> [1] 0.6
#> 
#> $config$cluster_max_dist_cells
#> [1] 5000
#> 
#> $config$cluster_reference_lower_if_tumor
#> [1] 0.35
#> 
#> $config$clonotype_seed_key
#> [1] "VDJ"
#> 
#> $config$reference_cluster_veto
#> [1] FALSE
#> 
#> $config$reference_veto_max_tumor_clonotype
#> [1] 0.6
#> 
#> $config$reference_veto_min_phenotype_sep
#> [1] 0.4
#> 
#> $config$seed
#> [1] 123
#> 
#> $config$qc_plot_dir
#> NULL
#> 
#> $config$qc_plot_width
#> [1] 7
#> 
#> $config$qc_plot_height
#> [1] 5
#> 
#> $config$qc_plot_format
#> [1] "png"
#> 
#> $config$qc_embedding_panel
#> [1] FALSE
#> 
#> $config$umap_point_size
#> [1] 1.1
#> 
#> $config$umap_panel_max_width
#> [1] 10
#> 
#> $config$umap_panel_max_height
#> [1] 6
#> 
#> $config$protein_umap_use_pca
#> [1] TRUE
#> 
#> $config$protein_umap_pca_components
#> [1] 30
#> 
#> $config$umap_n_neighbors
#> [1] 15
#> 
#> $config$umap_min_dist
#> [1] 0.2
#> 
#> $config$umap_metric
#> [1] "euclidean"
#> 
#> $config$assignment_mode
#> [1] "automatic"
#> 
#> 
```
