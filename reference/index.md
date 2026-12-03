# Package index

## All functions

- [`add_annovar_annotations()`](https://ava-amidei.github.io/CellSync/reference/add_annovar_annotations.md)
  : Add ANNOVAR annotations to a SingleCellExperiment
- [`add_cn_subclones()`](https://ava-amidei.github.io/CellSync/reference/add_cn_subclones.md)
  : Add copy-number subclones to an \`infer_clones()\` result
- [`add_gc_content_to_cnv()`](https://ava-amidei.github.io/CellSync/reference/add_gc_content_to_cnv.md)
  : Add GC content to CNV altExp rowData
- [`add_vdj_to_coldata()`](https://ava-amidei.github.io/CellSync/reference/add_vdj_to_coldata.md)
  : Add VDJ clonotype annotations to colData
- [`alpha_class()`](https://ava-amidei.github.io/CellSync/reference/alpha_class.md)
  : Classify alpha-missense scores
- [`annotate_variants_basic()`](https://ava-amidei.github.io/CellSync/reference/annotate_variants_basic.md)
  : Basic in-R variant annotation
- [`annovar_command()`](https://ava-amidei.github.io/CellSync/reference/annovar_command.md)
  : Construct an ANNOVAR command
- [`as_matrix()`](https://ava-amidei.github.io/CellSync/reference/as_matrix.md)
  : Coerce to matrix
- [`assign_cell_types()`](https://ava-amidei.github.io/CellSync/reference/assign_cell_types.md)
  : Assign cell types using manual or automatic mode
- [`bb_tail_p()`](https://ava-amidei.github.io/CellSync/reference/bb_tail_p.md)
  : Beta-binomial upper-tail p-value
- [`bb_tail_p_vec()`](https://ava-amidei.github.io/CellSync/reference/bb_tail_p_vec.md)
  : Vectorized beta-binomial upper-tail p-values
- [`build_clone_table()`](https://ava-amidei.github.io/CellSync/reference/build_clone_table.md)
  : Build VDJ clonotype table
- [`build_features_and_seeds()`](https://ava-amidei.github.io/CellSync/reference/build_features_and_seeds.md)
  : Build per-cell features and seed labels
- [`calculate_SC_CN_PaperMethod_Centered()`](https://ava-amidei.github.io/CellSync/reference/calculate_SC_CN_PaperMethod_Centered.md)
  : Calculate single-cell CNV profiles (paper method, centered)
- [`call_deep_deletions()`](https://ava-amidei.github.io/CellSync/reference/call_deep_deletions.md)
  : Call biallelic deletions from zero-coverage amplicons
- [`call_variants_tumor_only()`](https://ava-amidei.github.io/CellSync/reference/call_variants_tumor_only.md)
  : Annotation-based variant calling without a reference arm
- [`` `%||%` ``](https://ava-amidei.github.io/CellSync/reference/cellsync-null-coalesce.md)
  : Null-coalescing helper
- [`check_annotation_sources()`](https://ava-amidei.github.io/CellSync/reference/check_annotation_sources.md)
  : Report which population-frequency annotations are available
- [`check_reference_arm()`](https://ava-amidei.github.io/CellSync/reference/check_reference_arm.md)
  : Check whether a sample's reference arm can support somatic calling
- [`classify_cells_simple()`](https://ava-amidei.github.io/CellSync/reference/classify_cells_simple.md)
  : Classify cells (simple workflow)
- [`classify_variants_and_collect()`](https://ava-amidei.github.io/CellSync/reference/classify_variants_and_collect.md)
  : Classify somatic variants and collect metrics
- [`clean_annovar_table()`](https://ava-amidei.github.io/CellSync/reference/clean_annovar_table.md)
  : Clean ANNOVAR character fields
- [`clone_feature_table()`](https://ava-amidei.github.io/CellSync/reference/clone_feature_table.md)
  : Clone-level feature table
- [`cluster_and_label()`](https://ava-amidei.github.io/CellSync/reference/cluster_and_label.md)
  : Cluster cells and assign labels
- [`cluster_from_coords()`](https://ava-amidei.github.io/CellSync/reference/cluster_from_coords.md)
  : Cluster coordinates with configured method
- [`cluster_using_leiden()`](https://ava-amidei.github.io/CellSync/reference/cluster_using_leiden.md)
  : Cluster coordinates using Leiden
- [`coerce_vec_from_meta()`](https://ava-amidei.github.io/CellSync/reference/coerce_vec_from_meta.md)
  : Extract a vector from metadata
- [`cohort_add_vdj()`](https://ava-amidei.github.io/CellSync/reference/cohort_add_vdj.md)
  : Run VDJ processing for a cohort
- [`cohort_annotate_variants()`](https://ava-amidei.github.io/CellSync/reference/cohort_annotate_variants.md)
  : Annotate variants for a cohort
- [`cohort_assign_cell_types()`](https://ava-amidei.github.io/CellSync/reference/cohort_assign_cell_types.md)
  : Run cell type assignment for a cohort
- [`cohort_clone_feature_table()`](https://ava-amidei.github.io/CellSync/reference/cohort_clone_feature_table.md)
  : Cohort clone feature table
- [`cohort_clone_report()`](https://ava-amidei.github.io/CellSync/reference/cohort_clone_report.md)
  : Cohort clone composition report
- [`cohort_clones()`](https://ava-amidei.github.io/CellSync/reference/cohort_clones.md)
  : Run clone inference for a cohort
- [`cohort_cnv()`](https://ava-amidei.github.io/CellSync/reference/cohort_cnv.md)
  : Run CNV for a cohort of QC-filtered SCE files
- [`cohort_cnv_report()`](https://ava-amidei.github.io/CellSync/reference/cohort_cnv_report.md)
  : Cohort CNV report
- [`cohort_cohort_report_all()`](https://ava-amidei.github.io/CellSync/reference/cohort_cohort_report_all.md)
  : Run all cohort reports (legacy name)
- [`cohort_genotype_protein_report()`](https://ava-amidei.github.io/CellSync/reference/cohort_genotype_protein_report.md)
  : Cohort genotype-protein association report
- [`cohort_import_h5()`](https://ava-amidei.github.io/CellSync/reference/cohort_import_h5.md)
  : Import Mission Bio H5 files for a cohort
- [`cohort_oncoprint()`](https://ava-amidei.github.io/CellSync/reference/cohort_oncoprint.md)
  : Cohort oncoprint
- [`cohort_oncoprint_autodiscover()`](https://ava-amidei.github.io/CellSync/reference/cohort_oncoprint_autodiscover.md)
  : Run cohort oncoprint with SCE auto-discovery
- [`cohort_process_protein()`](https://ava-amidei.github.io/CellSync/reference/cohort_process_protein.md)
  : Run protein processing for a cohort
- [`cohort_qc()`](https://ava-amidei.github.io/CellSync/reference/cohort_qc.md)
  : Run QC for a cohort of SCE files
- [`cohort_qc_report()`](https://ava-amidei.github.io/CellSync/reference/cohort_qc_report.md)
  : Cohort QC report
- [`cohort_report_all()`](https://ava-amidei.github.io/CellSync/reference/cohort_report_all.md)
  : Run all cohort reports
- [`cohort_rescue_recluster()`](https://ava-amidei.github.io/CellSync/reference/cohort_rescue_recluster.md)
  : Run rescue reclustering for a cohort
- [`cohort_somatic()`](https://ava-amidei.github.io/CellSync/reference/cohort_somatic.md)
  : Run somatic classification for a cohort
- [`cohort_visualize_cell_types()`](https://ava-amidei.github.io/CellSync/reference/cohort_visualize_cell_types.md)
  : Run cell type visualization for a cohort
- [`compute_umap_from_vaf()`](https://ava-amidei.github.io/CellSync/reference/compute_umap_from_vaf.md)
  : Compute UMAP coordinates from VAF
- [`comutation_plot()`](https://ava-amidei.github.io/CellSync/reference/comutation_plot.md)
  : Plot co-mutation statistics
- [`comutation_table()`](https://ava-amidei.github.io/CellSync/reference/comutation_table.md)
  : Compute co-mutation statistics
- [`comutation_table_clone()`](https://ava-amidei.github.io/CellSync/reference/comutation_table_clone.md)
  : Compute co-mutation statistics with missing-value handling
- [`create_sce_from_h5()`](https://ava-amidei.github.io/CellSync/reference/create_sce_from_h5.md)
  : Create a SingleCellExperiment from Mission Bio H5 files
- [`default_cell_classification_config()`](https://ava-amidei.github.io/CellSync/reference/default_cell_classification_config.md)
  : Default cell classification configuration
- [`.assign_cnv_bin_arms()`](https://ava-amidei.github.io/CellSync/reference/dot-assign_cnv_bin_arms.md)
  : Assign chromosome arms to CNV bins
- [`.bb_params_from_error()`](https://ava-amidei.github.io/CellSync/reference/dot-bb_params_from_error.md)
  : Derive beta-binomial parameters from an error table
- [`.build_hg38_chrom_df()`](https://ava-amidei.github.io/CellSync/reference/dot-build_hg38_chrom_df.md)
  : Build hg38 chromosome layout table
- [`.build_umap_plot_df()`](https://ava-amidei.github.io/CellSync/reference/dot-build_umap_plot_df.md)
  : Build a plotting data.frame for UMAP panels
- [`.check_unused_dots()`](https://ava-amidei.github.io/CellSync/reference/dot-check_unused_dots.md)
  : Warn about unused dots
- [`.chrom_num_to_chr()`](https://ava-amidei.github.io/CellSync/reference/dot-chrom_num_to_chr.md)
  : Convert numeric chromosome codes to labels
- [`.chrom_to_num()`](https://ava-amidei.github.io/CellSync/reference/dot-chrom_to_num.md)
  : Convert chromosome labels to numeric codes
- [`.clean_panel_genes()`](https://ava-amidei.github.io/CellSync/reference/dot-clean_panel_genes.md)
  : Clean panel gene symbols
- [`.cluster_list_from_input()`](https://ava-amidei.github.io/CellSync/reference/dot-cluster_list_from_input.md)
  : Split cluster IDs by sample
- [`.cnv_arm_boundaries_hg38()`](https://ava-amidei.github.io/CellSync/reference/dot-cnv_arm_boundaries_hg38.md)
  : hg38 chromosome arm boundaries
- [`.coerce_cluster_ids_vec()`](https://ava-amidei.github.io/CellSync/reference/dot-coerce_cluster_ids_vec.md)
  : Coerce cluster IDs to a named vector
- [`.coerce_list_arg()`](https://ava-amidei.github.io/CellSync/reference/dot-coerce_list_arg.md)
  : Coerce a list argument
- [`.coerce_umap_coords_df()`](https://ava-amidei.github.io/CellSync/reference/dot-coerce_umap_coords_df.md)
  : Coerce UMAP coordinates to a data.frame
- [`.col_scale_sparse()`](https://ava-amidei.github.io/CellSync/reference/dot-col_scale_sparse.md)
  : Scale columns of a sparse matrix
- [`.collect_prefixed_args()`](https://ava-amidei.github.io/CellSync/reference/dot-collect_prefixed_args.md)
  : Collect prefixed arguments from dots
- [`.compute_arm_level_cn()`](https://ava-amidei.github.io/CellSync/reference/dot-compute_arm_level_cn.md)
  : Compute arm-level copy number summaries
- [`.compute_empty_background_from_h5()`](https://ava-amidei.github.io/CellSync/reference/dot-compute_empty_background_from_h5.md)
  : Compute empty protein background from H5
- [`.compute_empty_barcodes_from_h5()`](https://ava-amidei.github.io/CellSync/reference/dot-compute_empty_barcodes_from_h5.md)
  : Identify empty barcodes from H5
- [`.default_loh_panel()`](https://ava-amidei.github.io/CellSync/reference/dot-default_loh_panel.md)
  : Default LOH gene panel
- [`.default_panel()`](https://ava-amidei.github.io/CellSync/reference/dot-default_panel.md)
  : Default somatic gene panel
- [`.download_chain_if_needed()`](https://ava-amidei.github.io/CellSync/reference/dot-download_chain_if_needed.md)
  : Download and/or decompress a chain file if needed
- [`.ensure_out_dir()`](https://ava-amidei.github.io/CellSync/reference/dot-ensure_out_dir.md)
  : Ensure output directory exists
- [`.extract_prefixed_args()`](https://ava-amidei.github.io/CellSync/reference/dot-extract_prefixed_args.md)
  : Extract prefixed arguments from dots
- [`.finalize_cell_classification()`](https://ava-amidei.github.io/CellSync/reference/dot-finalize_cell_classification.md)
  : Finalize cell classification labels
- [`.first_loh_gene()`](https://ava-amidei.github.io/CellSync/reference/dot-first_loh_gene.md)
  : Get first LOH panel gene in a string
- [`.first_panel_gene()`](https://ava-amidei.github.io/CellSync/reference/dot-first_panel_gene.md)
  : Get first panel gene in a string
- [`.get_umap_coords()`](https://ava-amidei.github.io/CellSync/reference/dot-get_umap_coords.md)
  : Extract UMAP coordinates from a SingleCellExperiment
- [`.get_verbose()`](https://ava-amidei.github.io/CellSync/reference/dot-get_verbose.md)
  : Resolve verbosity flag
- [`.h5_col_sums()`](https://ava-amidei.github.io/CellSync/reference/dot-h5_col_sums.md)
  : Column sums for an H5 dataset
- [`.h5_dataset_dims()`](https://ava-amidei.github.io/CellSync/reference/dot-h5_dataset_dims.md)
  : Get dataset dimensions from an H5 file
- [`.h5_read_first()`](https://ava-amidei.github.io/CellSync/reference/dot-h5_read_first.md)
  : Read the first available H5 dataset
- [`.h5_row_sums()`](https://ava-amidei.github.io/CellSync/reference/dot-h5_row_sums.md)
  : Row sums for an H5 dataset
- [`.hg38_chr_lengths()`](https://ava-amidei.github.io/CellSync/reference/dot-hg38_chr_lengths.md)
  : hg38 chromosome lengths
- [`.in_loh_panel()`](https://ava-amidei.github.io/CellSync/reference/dot-in_loh_panel.md)
  : Test LOH panel membership
- [`.in_panel()`](https://ava-amidei.github.io/CellSync/reference/dot-in_panel.md)
  : Test panel membership
- [`.is_url()`](https://ava-amidei.github.io/CellSync/reference/dot-is_url.md)
  : Test whether a string is an http(s) URL
- [`.load_panel_config()`](https://ava-amidei.github.io/CellSync/reference/dot-load_panel_config.md)
  : Load panel configuration from CSV
- [`.make_clonotype_group()`](https://ava-amidei.github.io/CellSync/reference/dot-make_clonotype_group.md)
  : Group clonotypes within samples
- [`.make_cluster_key()`](https://ava-amidei.github.io/CellSync/reference/dot-make_cluster_key.md)
  : Build sample-specific cluster keys
- [`.make_umap_plots()`](https://ava-amidei.github.io/CellSync/reference/dot-make_umap_plots.md)
  : Create UMAP plot list
- [`.merge_arg_lists()`](https://ava-amidei.github.io/CellSync/reference/dot-merge_arg_lists.md)
  : Merge argument lists
- [`.normalize_chr()`](https://ava-amidei.github.io/CellSync/reference/dot-normalize_chr.md)
  : Normalize chromosome labels
- [`.normalize_chr_name()`](https://ava-amidei.github.io/CellSync/reference/dot-normalize_chr_name.md)
  : Normalize chromosome names to UCSC style
- [`.normalize_sce_cellnames()`](https://ava-amidei.github.io/CellSync/reference/dot-normalize_sce_cellnames.md)
  : Normalize SCE cell names
- [`.pick_assay()`](https://ava-amidei.github.io/CellSync/reference/dot-pick_assay.md)
  : Pick first available assay name
- [`.remap_cluster_ids()`](https://ava-amidei.github.io/CellSync/reference/dot-remap_cluster_ids.md)
  : Remap cluster IDs with optional per-sample maps
- [`.remap_cluster_ids_simple()`](https://ava-amidei.github.io/CellSync/reference/dot-remap_cluster_ids_simple.md)
  : Remap cluster IDs using a named map
- [`.require_pkgs()`](https://ava-amidei.github.io/CellSync/reference/dot-require_pkgs.md)
  : Require packages
- [`.resolve_altExp_name()`](https://ava-amidei.github.io/CellSync/reference/dot-resolve_altExp_name.md)
  : Resolve altExp name from candidates
- [`.resolve_assay_name()`](https://ava-amidei.github.io/CellSync/reference/dot-resolve_assay_name.md)
  : Resolve assay name from candidates
- [`.resolve_chain_source()`](https://ava-amidei.github.io/CellSync/reference/dot-resolve_chain_source.md)
  : Resolve a liftover chain source
- [`.resolve_colname()`](https://ava-amidei.github.io/CellSync/reference/dot-resolve_colname.md)
  : Resolve column name from candidates
- [`.resolve_manual_assignments()`](https://ava-amidei.github.io/CellSync/reference/dot-resolve_manual_assignments.md)
  : Resolve manual cluster assignments
- [`.resolve_panels()`](https://ava-amidei.github.io/CellSync/reference/dot-resolve_panels.md)
  : Resolve panel and LOH panel definitions
- [`.row_scale_sparse()`](https://ava-amidei.github.io/CellSync/reference/dot-row_scale_sparse.md)
  : Scale rows of a sparse matrix
- [`.safe_rowdata_vec()`](https://ava-amidei.github.io/CellSync/reference/dot-safe_rowdata_vec.md)
  : Safely extract a rowData column
- [`.save_umap_panel()`](https://ava-amidei.github.io/CellSync/reference/dot-save_umap_panel.md)
  : Save UMAP panel plot
- [`.select_clusters_for_label()`](https://ava-amidei.github.io/CellSync/reference/dot-select_clusters_for_label.md)
  : Select clusters for manual labeling
- [`.slugify()`](https://ava-amidei.github.io/CellSync/reference/dot-slugify.md)
  : Slugify strings
- [`.umap_list_from_input()`](https://ava-amidei.github.io/CellSync/reference/dot-umap_list_from_input.md)
  : Split UMAP coordinates by sample
- [`.validate_character_scalar()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_character_scalar.md)
  : Validate character scalar
- [`.validate_character_vec()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_character_vec.md)
  : Validate character vector
- [`.validate_cols_exist()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_cols_exist.md)
  : Validate required columns
- [`.validate_data_frame()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_data_frame.md)
  : Validate data.frame input
- [`.validate_file_exists()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_file_exists.md)
  : Validate file existence
- [`.validate_integer_scalar()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_integer_scalar.md)
  : Validate integer-like scalar
- [`.validate_logical_scalar()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_logical_scalar.md)
  : Validate logical scalar
- [`.validate_matrixlike()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_matrixlike.md)
  : Validate matrix-like input
- [`.validate_numeric_scalar()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_numeric_scalar.md)
  : Validate numeric scalar
- [`.validate_sce()`](https://ava-amidei.github.io/CellSync/reference/dot-validate_sce.md)
  : Validate SingleCellExperiment input
- [`.variant_ids_from_rowdata()`](https://ava-amidei.github.io/CellSync/reference/dot-variant_ids_from_rowdata.md)
  : Derive variant IDs from rowData
- [`.variant_key_from_rowdata()`](https://ava-amidei.github.io/CellSync/reference/dot-variant_key_from_rowdata.md)
  : Build variant keys from rowData
- [`.vmsg()`](https://ava-amidei.github.io/CellSync/reference/dot-vmsg.md)
  : Emit a message conditionally
- [`estimate_bb_error_model()`](https://ava-amidei.github.io/CellSync/reference/estimate_bb_error_model.md)
  : Estimate a per-variant background-error model
- [`flag_recurrent_candidates()`](https://ava-amidei.github.io/CellSync/reference/flag_recurrent_candidates.md)
  : Flag tumour-only candidates that recur across unrelated patients
- [`get_marker_vector()`](https://ava-amidei.github.io/CellSync/reference/get_marker_vector.md)
  : Get marker expression vector
- [`infer_cell_types()`](https://ava-amidei.github.io/CellSync/reference/infer_cell_types.md)
  : Infer cell types using classification workflow
- [`infer_clones()`](https://ava-amidei.github.io/CellSync/reference/infer_clones.md)
  : Infer clones with ADO-aware or simple method
- [`infer_clones_simple()`](https://ava-amidei.github.io/CellSync/reference/infer_clones_simple.md)
  : Infer clones using a simple clustering heuristic
- [`infer_cn_subclones()`](https://ava-amidei.github.io/CellSync/reference/infer_cn_subclones.md)
  : Copy-number subclones (losses and LOH) within SNV clones
- [`is_missing_str()`](https://ava-amidei.github.io/CellSync/reference/is_missing_str.md)
  : Detect missing-like strings
- [`make_patient_report()`](https://ava-amidei.github.io/CellSync/reference/make_patient_report.md)
  : Run a simplified patient report pipeline
- [`make_variant_enrichment_plot()`](https://ava-amidei.github.io/CellSync/reference/make_variant_enrichment_plot.md)
  : Make a variant enrichment plot
- [`merge_ado_clones()`](https://ava-amidei.github.io/CellSync/reference/merge_ado_clones.md)
  : Merge low-fraction ADO clones
- [`normalize_variant_key()`](https://ava-amidei.github.io/CellSync/reference/normalize_variant_key.md)
  : Normalise a variant key to a minimal, convention-independent form
- [`parse_sce_variant_id()`](https://ava-amidei.github.io/CellSync/reference/parse_sce_variant_id.md)
  : Parse SCE variant IDs for ANNOVAR joins
- [`parse_variant_id()`](https://ava-amidei.github.io/CellSync/reference/parse_variant_id.md)
  : Parse variant IDs into fields
- [`plot_protein_umap_panel()`](https://ava-amidei.github.io/CellSync/reference/plot_protein_umap_panel.md)
  : Plot protein UMAP panels
- [`plot_sc_segmented_cnv_profile()`](https://ava-amidei.github.io/CellSync/reference/plot_sc_segmented_cnv_profile.md)
  : Plot segmented CNV profiles per sample
- [`process_cohort()`](https://ava-amidei.github.io/CellSync/reference/process_cohort.md)
  : Process a cohort for somatic/LOH variants
- [`process_protein()`](https://ava-amidei.github.io/CellSync/reference/process_protein.md)
  : Normalize protein counts in a Protein altExp
- [`prop_with_one_cell()`](https://ava-amidei.github.io/CellSync/reference/prop_with_one_cell.md)
  : Proportion with one-cell pseudocount
- [`qc_compute()`](https://ava-amidei.github.io/CellSync/reference/qc_compute.md)
  : Compute QC metrics for single-cell variants
- [`qc_plot()`](https://ava-amidei.github.io/CellSync/reference/qc_plot.md)
  : Save QC plots to disk
- [`qc_plots()`](https://ava-amidei.github.io/CellSync/reference/qc_plots.md)
  : Build QC plots
- [`qc_run()`](https://ava-amidei.github.io/CellSync/reference/qc_run.md)
  : Run QC compute and plots
- [`read_h5_germline_snps()`](https://ava-amidei.github.io/CellSync/reference/read_h5_germline_snps.md)
  : Read germline SNP calls from a Tapestri h5 file
- [`render_patient_report()`](https://ava-amidei.github.io/CellSync/reference/render_patient_report.md)
  : Render a patient report
- [`rescue_recluster()`](https://ava-amidei.github.io/CellSync/reference/rescue_recluster.md)
  [`rescue_recluster_no_silhouette()`](https://ava-amidei.github.io/CellSync/reference/rescue_recluster.md)
  : Rescue reclustering for samples with missing silhouette score
- [`rescue_recluster_assign()`](https://ava-amidei.github.io/CellSync/reference/rescue_recluster_assign.md)
  : Rescue assignment for samples with missing silhouette score
- [`rescue_recluster_visualize()`](https://ava-amidei.github.io/CellSync/reference/rescue_recluster_visualize.md)
  : Rescue visualization for samples with missing silhouette score
- [`run_mm_pipeline()`](https://ava-amidei.github.io/CellSync/reference/run_mm_pipeline.md)
  : Run end-to-end MM analysis pipeline
- [`score_silhouette()`](https://ava-amidei.github.io/CellSync/reference/score_silhouette.md)
  : Score silhouette metrics for UMAP embeddings
- [`score_silhouette_from_rds()`](https://ava-amidei.github.io/CellSync/reference/score_silhouette_from_rds.md)
  : Score silhouette metrics from an RDS file
- [`standardize_sce_variants_to_hg38()`](https://ava-amidei.github.io/CellSync/reference/standardize_sce_variants_to_hg38.md)
  : Liftover SCE variant coordinates to hg38
- [`to_annovar_fields()`](https://ava-amidei.github.io/CellSync/reference/to_annovar_fields.md)
  : Convert variant fields to ANNOVAR-style coordinates
- [`vaf_pca_embedding()`](https://ava-amidei.github.io/CellSync/reference/vaf_pca_embedding.md)
  : Compute PCA embedding from VAF
- [`visualize_cell_types()`](https://ava-amidei.github.io/CellSync/reference/visualize_cell_types.md)
  : Visualize cell types without labeling
- [`wilcox_p()`](https://ava-amidei.github.io/CellSync/reference/wilcox_p.md)
  : Wilcoxon p-value helper
- [`write_annovar_input()`](https://ava-amidei.github.io/CellSync/reference/write_annovar_input.md)
  : Write ANNOVAR input from a SingleCellExperiment
- [`write_tap_clone_summary()`](https://ava-amidei.github.io/CellSync/reference/write_tap_clone_summary.md)
  : Write TAP clone summary CSV
