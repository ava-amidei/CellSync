#' @title CellSync package imports
#'
#' @description
#' Internal import declarations and global variable registrations.
#'
#' @importFrom methods as is slotNames
#' @importFrom stats IQR aggregate coef dbinom loess.control mad median na.omit p.adjust setNames wilcox.test
#' @importFrom utils head modifyList read.csv write.csv write.table
#' @importFrom S4Vectors DataFrame metadata mcols `metadata<-`
#' @importFrom SummarizedExperiment SummarizedExperiment assay assayNames colData rowData `assay<-` `colData<-` `rowData<-`
#' @importFrom SingleCellExperiment SingleCellExperiment altExp altExpNames reducedDim reducedDimNames `altExp<-`
#' @importFrom graphics axis box grconvertX grconvertY layout mtext par rect segments strwidth symbols text title
#' @importFrom GenomicRanges GRanges
#' @importFrom IRanges IRanges start end `end<-`
#' @importFrom ggplot2 ggplot aes aes_string geom_point geom_abline geom_histogram geom_violin geom_boxplot
#' @importFrom ggplot2 geom_col geom_bar geom_vline facet_wrap coord_fixed theme theme_bw theme_classic theme_minimal
#' @importFrom ggplot2 element_text element_rect element_blank labs guides guide_legend guide_colorbar
#' @importFrom ggplot2 scale_color_manual scale_color_hue scale_color_viridis_c scale_color_gradient
#' @importFrom ggplot2 scale_color_gradient2 scale_color_gradientn scale_fill_manual scale_size
#' @importFrom ggplot2 scale_size_continuous scale_x_continuous scale_y_continuous scale_x_log10 ggsave vars
#' @importFrom dplyr %>% mutate select filter arrange group_by ungroup summarise count left_join slice
#' @importFrom dplyr across where desc case_when first dense_rank n
#' @importFrom tibble column_to_rownames rownames_to_column
#' @importFrom tidyr pivot_longer fill
#' @importFrom dsb DSBNormalizeProtein
#' @importFrom rhdf5 h5read H5Fopen H5Fclose H5Dopen H5Dclose H5Dget_space H5Sclose H5Sget_simple_extent_dims h5closeAll
#' @keywords internal
"_PACKAGE"

if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    ".data",
    "UMAP1", "UMAP2", "UMAP_1", "UMAP_2",
    "cluster_id", "cluster_assignment", "cluster_call", "cluster_label",
    "seed_label", "final_label",
    "clonotype", "clonotype_group", "clonotype_freq", "heavy_clonotype_freq", "light_clonotype_freq", "clonotype_frequency",
    "selected_primary_clonotype", "selected_clonotype_freq", "selected_vdj_chain",
    "clonotype_rank", "clonotype_id_val", "clonotype_freq_calc",
    "computed_frequency", "computed_rank", "final_rank",
    "cells", "n", "n_cells", "total_cells",
    "mean_silhouette", "tumor_mean_silhouette", "reference_mean_silhouette", "status",
    "cohort", "patient", "sample",
    "sample_id",
    "cd38", "marker_expr", "tumor_expr", "ref_expr1", "ref_expr2",
    "protein_total_counts", "protein_background_score",
    "pct_tumor", "pct_ref", "LFC", "neglog10p",
    "value", "label", "group", "event", "sig",
    "Sample", "Category", "Gene.refGene", "variant_id",
    "SampleID", "CellID", "Cohort", "Gene", "Mutation", "Copy", "CNV", "bin",
    "Age", "LinesOfTreatment",
    "clone_collapsed", "median_burden_tumor",
    "variant_call_rate", "variant_AF_consistency_rate", "variant_qc_quadrant",
    "low_quality", "cell_call_rate",
    "bin_center", "bin_width", "threshold",
    "seg.mean", "seg_start", "seg_end", "genome_pos", "state",
    "label_to_plot", "clono_bucket",
    "annovar_key", "n_multianno_rows",
    "Chr", "Start", "End", "Ref", "Alt", "ID",
    "cell_classification", "clone", "clone_id_final", "is_true_clone", "genotype", "Label", "marker", "expression_plot",
    "malignant_proportion", "non_malignant_proportion", "p_value", "p_adj",
    "percent", "provided_rank", "vars", "BSgenome.Hsapiens.UCSC.hg38",
    "IGH1", "IGH2", "IGL1", "IGL2", "PrimaryClonotype", "PrimaryHeavyClonotype", "PrimaryLightClonotype", "Cell",
    ".cohort_rank", ".row_lab", ".sid", ".src", "bin_center_scaled", "bin_width_scaled", "cell_id",
    "cell_median_DP", "cell_median_GQ", "cell_median_VAF", "CellCount", "ChipLabel", "count_scaled",
    "depth", "fit", "lwr", "ngt_label", "percent_scaled", "Pos", "SNVType", "threshold_scaled",
    "upr", "vaf", "variant_mutated_rate", "variant_ngt"
  ))
}
