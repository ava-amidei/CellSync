# Default cell classification configuration

Build a list of default parameters for the cell classification workflow.

## Usage

``` r
default_cell_classification_config(out_dir = NULL, ...)
```

## Arguments

- out_dir:

  character(1) or NULL; output directory used for QC plot paths.

- ...:

  named values to override defaults.

## Value

list of configuration values.

## Examples

``` r
default_cell_classification_config()
#> $vaf_assay
#> [1] "VAF" "vaf"
#> 
#> $dp_assay
#> [1] "DP" "dp"
#> 
#> $ngt_assay
#> [1] "NGT" "ngt"
#> 
#> $vaf_threshold
#> [1] 0
#> 
#> $dp_threshold
#> [1] 0
#> 
#> $cluster_min_features
#> [1] 5
#> 
#> $cluster_max_features
#> [1] 200
#> 
#> $patient_col
#> [1] "PPID"    "Patient" "patient" "Sample" 
#> 
#> $sample_col
#> [1] "Sample"      "sample"      "sample_name" "Sample_ID"  
#> 
#> $vdj_col_candidates
#> [1] "PrimaryClonotype" "clonotype"        "clonotype_ID"     "clonotype_id"    
#> 
#> $vdj_chain
#> [1] "full"
#> 
#> $vdj_heavy_col_candidates
#> [1] "PrimaryHeavyClonotype" "IGH1"                 
#> 
#> $vdj_light_col_candidates
#> [1] "PrimaryLightClonotype" "IGL1"                 
#> 
#> $protein_altExp
#> [1] "Protein"
#> 
#> $protein_assay
#> [1] "dsb"       "clr"       "logcounts" "counts"    "Protein"  
#> 
#> $protein_max_features
#> NULL
#> 
#> $cluster_assay
#> [1] "vaf"
#> 
#> $cell_type_markers
#> NULL
#> 
#> $vis_markers
#> [1] "CD38"  "CD138" "CD3"   "CD7"  
#> 
#> $seed_variants
#> NULL
#> 
#> $variant_overlay
#> NULL
#> 
#> $low_ref_exprs
#> NULL
#> 
#> $high_tumor_exprs
#> NULL
#> 
#> $high_ref_exprs
#> NULL
#> 
#> $auto_add_vdj
#> [1] TRUE
#> 
#> $exprs_use_zscore
#> [1] FALSE
#> 
#> $low_ref_z_cut
#> [1] -0.1
#> 
#> $high_tumor_z_cut
#> [1] 0.1
#> 
#> $low_ref_quantile
#> [1] 0.5
#> 
#> $high_tumor_quantile
#> [1] 0.9
#> 
#> $cd138_rowname
#> [1] "CD138"
#> 
#> $cd138_low_quantile
#> [1] 0.5
#> 
#> $cd138_use_zscore
#> [1] FALSE
#> 
#> $cd138_z_cut
#> [1] -0.1
#> 
#> $kmeans_nstart
#> [1] 50
#> 
#> $cluster_majority_min
#> [1] 0.5
#> 
#> $cluster_min_seed_n
#> [1] 3
#> 
#> $ambiguous_max_frac
#> [1] 0.75
#> 
#> $vdj_sparsity_correction
#> [1] FALSE
#> 
#> $vdj_sparsity_tumor_seed_frac_min
#> [1] 0.3
#> 
#> $vdj_sparsity_non_seed_frac_min
#> [1] 0.25
#> 
#> $vdj_sparsity_min_seed_total
#> [1] 20
#> 
#> $vdj_sparsity_min_tumor_seed_n
#> [1] 10
#> 
#> $ref_low_expr_hi_sd
#> [1] 1
#> 
#> $vdj_only_reference
#> [1] FALSE
#> 
#> $vdj_reference_seed_mode
#> [1] "no_clonotype"
#> 
#> $enforce_two_clusters
#> [1] FALSE
#> 
#> $seed_method
#> [1] "vdj"
#> 
#> $cluster_method
#> [1] "hclust"
#> 
#> $leiden_k
#> [1] 30
#> 
#> $leiden_resolution
#> [1] 0.1
#> 
#> $cluster_embedding
#> [1] "umap"
#> 
#> $cluster_k_values
#> [1] 4 3 2
#> 
#> $cluster_score_weight
#> [1] 0.6
#> 
#> $cluster_max_dist_cells
#> [1] 5000
#> 
#> $cluster_reference_lower_if_tumor
#> [1] 0.35
#> 
#> $clonotype_seed_key
#> [1] "VDJ"
#> 
#> $reference_cluster_veto
#> [1] FALSE
#> 
#> $reference_veto_max_tumor_clonotype
#> [1] 0.6
#> 
#> $reference_veto_min_phenotype_sep
#> [1] 0.4
#> 
#> $seed
#> [1] 123
#> 
#> $qc_plot_dir
#> NULL
#> 
#> $qc_plot_width
#> [1] 7
#> 
#> $qc_plot_height
#> [1] 5
#> 
#> $qc_plot_format
#> [1] "png"
#> 
#> $qc_embedding_panel
#> [1] FALSE
#> 
#> $umap_point_size
#> [1] 1.1
#> 
#> $umap_panel_max_width
#> [1] 10
#> 
#> $umap_panel_max_height
#> [1] 6
#> 
#> $protein_umap_use_pca
#> [1] TRUE
#> 
#> $protein_umap_pca_components
#> [1] 30
#> 
#> $umap_n_neighbors
#> [1] 15
#> 
#> $umap_min_dist
#> [1] 0.2
#> 
#> $umap_metric
#> [1] "euclidean"
#> 
```
