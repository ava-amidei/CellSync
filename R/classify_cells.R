## ===========================
## Config
## ===========================
#' @title Default cell classification configuration
#'
#' @description
#'
#' Build a list of default parameters for the cell classification workflow.
#'
#' @param out_dir character(1) or NULL; output directory used for QC plot paths.
#' @param ... named values to override defaults.
#' @return list of configuration values.
#' @examples
#' default_cell_classification_config()
#' @export
default_cell_classification_config <- function(out_dir = NULL, ...) {
  if (!is.null(out_dir)) .validate_character_scalar(out_dir, "out_dir")
  cfg <- list(
  vaf_assay               = c("VAF", "vaf"),
  dp_assay                = c("DP", "dp"),
  ngt_assay               = c("NGT", "ngt"),
  # Post-QC: no additional DP/VAF gating by default.
  vaf_threshold           = 0,
  dp_threshold            = 0,
  cluster_min_features    = 5L,      # variants required to keep a row
  cluster_max_features    = 200L,    # cap by highest-variance variants
  patient_col             = c("PPID", "Patient", "patient", "Sample"),
  sample_col              = c("Sample", "sample", "sample_name", "Sample_ID"),
  vdj_col_candidates      = c("PrimaryClonotype", "clonotype", "clonotype_ID", "clonotype_id"),
  vdj_chain               = "full",  # "full", "heavy", or "light"
  vdj_heavy_col_candidates = c("PrimaryHeavyClonotype", "IGH1"),
  vdj_light_col_candidates = c("PrimaryLightClonotype", "IGL1"),
  protein_altExp          = "Protein",
  protein_assay           = c("dsb","clr","logcounts","counts","Protein"),
  protein_max_features    = NULL,    # cap protein markers by variance (NULL = all)
  cluster_assay           = "vaf",
  cell_type_markers       = NULL,
  vis_markers             = c("CD38", "CD138", "CD3", "CD7"),
  seed_variants           = NULL,
  variant_overlay         = NULL,
  # Protein marker config for seed gating
  low_ref_exprs           = NULL,    # markers where LOW expression suggests reference-like
  high_tumor_exprs        = NULL,    # markers where HIGH expression suggests tumor-like
  high_ref_exprs          = NULL,    # markers where HIGH expression suggests reference-like
  auto_add_vdj            = TRUE,    # if clonotype columns missing, derive from VDJ altExp when available
  exprs_use_zscore        = FALSE,   # deprecated (no z-score gating)
  low_ref_z_cut           = -0.10,   # deprecated
  high_tumor_z_cut        = 0.10,    # deprecated
  low_ref_quantile        = 0.50,    # deprecated
  high_tumor_quantile     = 0.90,    # deprecated
  # Backwards-compatible CD138 config (deprecated)
  cd138_rowname           = "CD138",
  cd138_low_quantile      = 0.50,
  cd138_use_zscore        = FALSE,   # deprecated
  cd138_z_cut             = -0.10,   # deprecated
  kmeans_nstart           = 50,
  cluster_majority_min    = 0.50,
  cluster_min_seed_n      = 3L,
  ambiguous_max_frac      = 0.75,
  vdj_sparsity_correction = FALSE,
  vdj_sparsity_tumor_seed_frac_min = 0.30,
  vdj_sparsity_non_seed_frac_min = 0.25,
  vdj_sparsity_min_seed_total = 20L,
  vdj_sparsity_min_tumor_seed_n = 10L,
  ref_low_expr_hi_sd      = 1.0,
  vdj_only_reference      = FALSE,  # assign non-tumor cluster as reference when 2 clusters
  vdj_reference_seed_mode = "no_clonotype", # "no_clonotype", "other_clonotype", or "other_or_no_clonotype"
  enforce_two_clusters    = FALSE,  # if only one label is assigned in 2 clusters, force the other
  seed_method             = "vdj",  # "vdj", "protein", or "variant"
  cluster_method          = "hclust", # "hclust"/"hierarchical", "kmeans", or "leiden"
  leiden_k                = 30L,    # kNN size for leiden
  leiden_resolution       = 0.1,    # leiden resolution parameter
  cluster_embedding       = "umap", # "umap" (default) or "pca" (cluster on PCA, plot on UMAP)
  cluster_k_values        = c(4L,3L,2L),
  cluster_score_weight    = 0.6,     # weight for silhouette vs WSS combo (1 = all silhouette)
  cluster_max_dist_cells  = 5000L,   # max cells for full pairwise dist (NULL = no cap)
  # 0.35 vs cluster_majority_min's 0.50 makes it EASIER for a cluster to be called
  # germline than tumour, which is backwards -- a tumour cell mislabelled reference
  # poisons the germline arm for every variant, while the reverse only dilutes one arm.
  # Set to NULL for the symmetric behaviour. NOT the default: measured A/B on four
  # samples with clean reference arms, symmetric moved 82 of TAP-0515's and 32 of
  # TAP-0488's cells from reference to ambiguous (TAP-0506 and TAP-0153 unchanged).
  # It is a per-sample switch, not a cohort-wide change.
  cluster_reference_lower_if_tumor = 0.35,
  # Seeding key for VDJ clonotypes. "VDJ" is the literal string and the default; "VJ"
  # collapses unstable D-segment calls, which fixes the TAP-0464 k01 mislabel but breaks
  # its k03 -- opt in per sample, do not set globally. See .collapse_clonotype_key.
  clonotype_seed_key      = "VDJ",
  # Automatic re-labelling of clusters from phenotype. OFF: on the three samples it was
  # built for it could not be made to help, because no within-sample signal separates
  # tumour from normal there. See .veto_impure_reference_clusters() for what was tested.
  # check_reference_arm() still FLAGS all three, which is the part that works.
  reference_cluster_veto  = FALSE,
  reference_veto_max_tumor_clonotype = 0.60,
  reference_veto_min_phenotype_sep = 0.40,
  seed                    = 123L,
  qc_plot_dir             = if (!is.null(out_dir)) file.path(out_dir, "cell_classification_qc") else NULL,
  qc_plot_width           = 7,
  qc_plot_height          = 5,
  qc_plot_format          = "png",
  qc_embedding_panel      = FALSE,
  umap_point_size         = 1.1,
  umap_panel_max_width    = 10,
  umap_panel_max_height   = 6,
  protein_umap_use_pca    = TRUE,
  protein_umap_pca_components = 30L,
  umap_n_neighbors        = 15L,
  umap_min_dist           = 0.20,
  umap_metric             = "euclidean"
  )
  cfg <- modifyList(cfg, list(...))
  cfg
}

## ===========================
## Utilities
## ===========================
#' @title Coerce to matrix
#'
#' @description
#'
#' Convert matrix-like inputs to a base matrix.
#'
#' @param x matrix-like object.
#' @return matrix.
#' @examples
#' as_matrix(data.frame(a = 1:2, b = 3:4))
#' @export
as_matrix <- function(x) {
  if (is.null(x)) stop("x must be non-null.", call. = FALSE)
  if (inherits(x, "dgCMatrix") || inherits(x, "dgRMatrix")) return(as.matrix(x))
  if (is.matrix(x)) return(x)
  as.matrix(x)
}

#' @title Detect missing-like strings
#'
#' @description
#'
#' Identify NA-like string values (e.g., "", "NA", "NULL").
#'
#' @param x character vector (any length).
#' @return logical vector indicating missing-like entries.
#' @examples
#' is_missing_str(c("NA", "value", ""))
#' @export
is_missing_str <- function(x) {
  if (is.null(x)) stop("x must be provided.", call. = FALSE)
  y <- toupper(trimws(as.character(x)))
  is.na(y) | y == "" | y %in% c("NA","N/A","NONE","NULL","NAN",".","-","0")
}

#' @title Extract a vector from metadata
#'
#' @description
#'
#' Return the first non-missing column among `candidates` as a character vector.
#'
#' @param meta data.frame or DataFrame; metadata table.
#' @param candidates character vector; candidate column names.
#' @return character vector (length = nrow(meta)).
#' @examples
#' coerce_vec_from_meta(data.frame(a = c("x", "y")), c("a", "b"))
#' @export
coerce_vec_from_meta <- function(meta, candidates) {
  if (!is.data.frame(meta) && !inherits(meta, "DataFrame")) {
    stop("meta must be a data.frame/DataFrame.", call. = FALSE)
  }
  .validate_character_vec(candidates, "candidates", allow_null = TRUE, allow_empty = TRUE)
  n <- nrow(meta)
  for (cand in candidates) {
    if (!nzchar(cand) || !(cand %in% names(meta))) next
    v <- meta[[cand]]
    if (inherits(v, "DataFrame")) v <- as.data.frame(v)
    if (is.data.frame(v)) {
      # pick first non-empty column
      for (nm in names(v)) {
        vv <- suppressWarnings(as.character(v[[nm]]))
        if (length(vv) == n && !all(is_missing_str(vv))) return(vv)
      }
    } else if (is.list(v) && !is.atomic(v)) {
      if (length(v) == n && all(vapply(v, function(z) length(z) <= 1, logical(1)))) {
        vv <- vapply(v, function(z) if (length(z)) as.character(z[[1]]) else NA_character_, character(1))
      } else {
        flat <- unlist(v, use.names = FALSE); vv <- suppressWarnings(as.character(flat))
      }
      if (length(vv) == n && !all(is_missing_str(vv))) return(vv)
    } else {
      vv <- suppressWarnings(as.character(v))
      if (length(vv) == 1L) vv <- rep(vv, n)
      if (length(vv) == n && !all(is_missing_str(vv))) return(vv)
    }
  }
  rep(NA_character_, n)
}

.resolve_vdj_chain <- function(chain) {
  if (is.null(chain) || !length(chain) || all(is.na(chain))) return("full")
  val <- tolower(gsub("[ _-]+", "", as.character(chain[[1]])))
  if (val %in% c("heavy", "heavyonly", "heavychain", "heavychains", "igh")) return("heavy")
  if (val %in% c("light", "lightonly", "lightchain", "lightchains", "igl", "kappa", "lambda")) return("light")
  if (val %in% c("full", "fullvdj", "fulllength", "vdj", "heavy+light",
                 "heavylight", "fullsequence", "fullseq", "fullchain", "fullchains")) {
    return("full")
  }
  stop("vdj_chain must be 'full', 'heavy', or 'light'.", call. = FALSE)
}

# Collapse a V|D|J clonotype string to a more stable key for SEEDING.
#
# ROOT CAUSE THIS FIXES. Tumour seeds are the cells matching the single most frequent
# clonotype string, and that string is the literal `V|D|J` from add_vdj_to_coldata()
# (PrimaryHeavyClonotype = IGH1). D-segment assignment from short amplicon reads is
# unstable, so ONE clone is split across several keys. TAP-0464's myeloma clone:
#
#   IGHV1-69|IGHD2-15|IGHJ4        79      IGHV1-69|IGHD1-14|IGHJ4         1
#   IGHV1-69|IGHD6-19|IGHJ4        38      IGHV1-69|IGHD1-26|IGHJ1         1
#   IGHV1-69|IGHD2/OR15-2b|IGHJ4    3
#
# Collapsing on V|J makes those 126 cells one clonotype. Measured on TAP-0464, the cells
# carrying the clonal KRAS Q61H that get seeded as tumour go from 69/104 to 101/104.
#
# Only the seeding key is collapsed. PrimaryHeavyClonotype in colData is left alone, so
# reporting and clone tables still carry the full V|D|J call.
.collapse_clonotype_key <- function(x, key = c("VJ", "VDJ", "V")) {
  if (is.null(x) || !length(x)) return(x)
  key <- toupper(gsub("[ _|-]+", "", as.character(key[[1]] %||% "VJ")))
  if (key %in% c("VDJ", "FULL", "NONE")) return(x)
  out <- as.character(x)
  na <- is.na(out)
  # A paired key is "<heavy>_<light>"; collapse each side independently so "full" chain
  # mode benefits too rather than silently falling through.
  collapse_one <- function(s) {
    parts <- strsplit(s, "|", fixed = TRUE)[[1]]
    if (length(parts) < 3) return(s)
    if (key == "V") return(parts[[1]])
    paste(parts[[1]], parts[[length(parts)]], sep = "|")   # V|J
  }
  out[!na] <- vapply(out[!na], function(s) {
    paste(vapply(strsplit(s, "_", fixed = TRUE)[[1]], collapse_one, character(1)),
          collapse = "_")
  }, character(1), USE.NAMES = FALSE)
  out
}

# Re-label clusters from protein phenotype. OFF BY DEFAULT (reference_cluster_veto).
#
# WHAT THIS WAS FOR. Both vdj_reference_seed_mode settings turn a TECHNICAL failure into a
# POSITIVE CLAIM of germline status: "no_clonotype" makes a cell whose VDJ capture failed
# a reference seed, "other_clonotype" makes a cell whose D-segment was miscalled one.
# TAP-0518 seeded 110 of 229 cells reference purely for having no clonotype call, and
# labelled its CD138+/CD38+ myeloma cluster reference while a CD3+/CD7+ T-cell cluster
# became tumour. The intent here was to overrule that from phenotype.
#
# WHY IT IS OFF. Four candidate discriminators were tested on TAP-0464, TAP-0518 and
# TAP-0382, and all four fail on these samples:
#
#   clonotype       ambient IGH puts the dominant V gene in ~95% of cells (TAP-0464: 130
#                   of 137 cells with any call are IGHV1-69), including the normal cluster
#   protein         TAP-0464's two myeloma clusters differ from EACH OTHER by more than
#                   either differs from the normal cluster (CD56 1.39 vs 4.01, CD47 0.44
#                   vs 2.94), so distance-to-anchor mislabels one of them
#   CNV flatness    inverts when tumour is the majority -- the global per-bin median IS
#                   the tumour, so the diploid cluster is the one that looks structured
#                   (TAP-0464: SD of chromosome medians 0.29 for the NORMAL cluster vs
#                   0.077 / 0.093 for the two myeloma clusters)
#   clonal variants the variants clonal in one cluster are germline SNPs shared by all of
#                   them at 0.82-0.97 carrier rate, including the normal cluster
#
# Collapsing the seed key to V|J fixes TAP-0464's k01 and breaks its k03 for the same
# reason the clonotype check fails: IGHV1-69 is common enough that normal B cells match.
#
# The conclusion is about the data, not the code: in a well that is nearly all tumour,
# the normal cells cannot be identified from within the sample. Those samples belong on
# the tumour-only path, and check_reference_arm() routes them there. Fixing this properly
# needs an EXTERNAL anchor -- a pooled diploid baseline built from the verified reference
# cells of the samples that pass QC, which would give absolute copy number rather than
# copy number relative to whatever dominates the well.
#
# Left in, off by default, so the tested logic and its failure modes stay on the record.
.veto_impure_reference_clusters <- function(lab, cl, sce, cells, clones,
                                            sample_id, cfg, verbose = TRUE,
                                            tumor_seed = NULL) {
  if (!isTRUE(cfg$reference_cluster_veto %||% TRUE)) return(lab)
  ks <- unique(cl)
  if (length(ks) < 2) return(lab)

  max_v   <- cfg$reference_veto_max_tumor_clonotype %||% 0.60
  min_sep <- cfg$reference_veto_min_phenotype_sep %||% 0.40

  A <- NULL
  if ("Protein" %in% SingleCellExperiment::altExpNames(sce)) {
    pr <- SingleCellExperiment::altExp(sce, "Protein")
    an <- if ("clr" %in% SummarizedExperiment::assayNames(pr)) "clr" else SummarizedExperiment::assayNames(pr)[1]
    m <- match(cells, colnames(pr))
    if (!anyNA(m)) A <- as.matrix(SummarizedExperiment::assay(pr, an))[, m, drop = FALSE]
  }
  if (is.null(A)) {
    .vmsg(verbose, sprintf("  [reference veto] %s: no protein assay; labels left as-is", sample_id))
    return(lab)
  }

  # Anchor: the cluster carrying the most tumour seeds. Fall back to the largest cluster
  # already labelled tumour if seeds were not supplied.
  anchor <- NA
  if (!is.null(tumor_seed) && length(tumor_seed) == length(cl) && any(tumor_seed, na.rm = TRUE)) {
    tally <- vapply(ks, function(k) sum(tumor_seed[cl == k], na.rm = TRUE), numeric(1))
    if (any(tally > 0)) anchor <- ks[which.max(tally)]
  }
  if (is.na(anchor) && any(lab == "tumor")) {
    tally <- vapply(ks, function(k) sum(lab[cl == k] == "tumor"), numeric(1))
    if (any(tally > 0)) anchor <- ks[which.max(tally)]
  }
  if (is.na(anchor)) return(lab)

  anchor_profile <- rowMeans(A[, cl == anchor, drop = FALSE], na.rm = TRUE)
  v_gene <- sub("\\|.*", "", clones)
  av <- v_gene[cl == anchor & !is.na(v_gene)]
  top_v <- if (length(av)) names(sort(table(av), decreasing = TRUE))[1] else NA_character_

  lab[cl == anchor] <- "tumor"
  for (k in ks) {
    if (identical(k, anchor)) next
    sel <- cl == k
    d <- abs(rowMeans(A[, sel, drop = FALSE], na.rm = TRUE) - anchor_profile)
    sep <- if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE)
    v <- if (!is.na(top_v)) mean(v_gene[sel] == top_v, na.rm = TRUE) else NA_real_

    tumour_like <- (is.finite(sep) && sep < min_sep) || (is.finite(v) && v >= max_v)
    was <- unique(lab[sel])[1]
    if (tumour_like) {
      new <- "tumor"
      why <- sprintf("phenotype sep %.2f, tumour V gene in %.0f%% of cells", sep, 100 * (v %||% NA))
    } else {
      new <- "reference"
      why <- sprintf("phenotype sep %.2f, tumour V gene in %.0f%% of cells", sep, 100 * (v %||% NA))
    }
    if (!identical(new, was)) {
      .vmsg(verbose, sprintf("  [reference veto] %s cluster %s: %d cells %s -> %s (%s)",
                             sample_id, as.character(k), sum(sel), was, new, why))
    }
    lab[sel] <- new
  }
  lab
}

.resolve_vdj_reference_seed_mode <- function(mode) {
  if (is.null(mode) || !length(mode) || all(is.na(mode))) return("no_clonotype")
  val <- tolower(gsub("[ _-]+", "", as.character(mode[[1]])))
  if (val %in% c("noclonotype", "none", "missing", "na", "empty")) {
    return("no_clonotype")
  }
  if (val %in% c("otherclonotype", "other")) {
    return("other_clonotype")
  }
  if (val %in% c("otherornoclonotype", "otherandnoclonotype", "allnonprimary", "nontop")) {
    return("other_or_no_clonotype")
  }
  stop(
    "vdj_reference_seed_mode must be 'no_clonotype', 'other_clonotype', or 'other_or_no_clonotype'.",
    call. = FALSE
  )
}

.resolve_vdj_col_candidates <- function(cfg) {
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  chain <- .resolve_vdj_chain(cfg$vdj_chain %||% "full")
  if (chain == "heavy") {
    cols <- cfg$vdj_heavy_col_candidates %||% c("PrimaryHeavyClonotype", "IGH1")
  } else if (chain == "light") {
    cols <- cfg$vdj_light_col_candidates %||% c("PrimaryLightClonotype", "IGL1")
  } else {
    cols <- cfg$vdj_col_candidates %||%
      c("PrimaryClonotype", "clonotype", "clonotype_ID", "clonotype_id")
  }
  .validate_character_vec(cols, "vdj_col_candidates", allow_null = TRUE, allow_empty = TRUE)
  cols
}

#' @title Normalize SCE cell names
#'
#' @description
#'
#' Ensure `colnames(sce)` and `rownames(colData(sce))` are set; propagate to altExps.
#'
#' @param sce SingleCellExperiment.
#' @return SingleCellExperiment with normalized cell names.
#' @keywords internal
.normalize_sce_cellnames <- function(sce) {
  .validate_sce(sce, ".normalize_sce_cellnames")
  if (is.null(colnames(sce)) || !length(colnames(sce))) {
    rn <- NULL
    if ("Barcode" %in% colnames(SummarizedExperiment::colData(sce))) rn <- as.character(SummarizedExperiment::colData(sce)$Barcode)
    if (is.null(rn) || !length(rn)) rn <- rownames(SummarizedExperiment::colData(sce))
    if (is.null(rn) || !length(rn)) rn <- paste0("cell_", seq_len(ncol(sce)))
    colnames(sce) <- rn
  }
  if (is.null(rownames(SummarizedExperiment::colData(sce))) || !length(rownames(SummarizedExperiment::colData(sce)))) {
    rownames(SummarizedExperiment::colData(sce)) <- colnames(sce)
  }
  if (length(SingleCellExperiment::altExpNames(sce))) {
    for (ae in SingleCellExperiment::altExpNames(sce)) {
      ae_obj <- SingleCellExperiment::altExp(sce, ae)
      if (is.null(colnames(ae_obj)) || !length(colnames(ae_obj))) {
        colnames(ae_obj) <- colnames(sce)
        SingleCellExperiment::altExp(sce, ae) <- ae_obj
      }
    }
  }
  sce
}

.sanitize_vis_markers <- function(markers) {
  if (is.null(markers)) return(NULL)
  markers <- as.character(markers)
  markers <- trimws(markers)
  markers <- markers[!is.na(markers) & nzchar(markers)]
  unique(markers)
}

.resolve_vis_markers <- function(cfg = NULL) {
  markers <- if (is.list(cfg)) cfg$vis_markers else cfg
  markers <- .sanitize_vis_markers(markers)
  if (is.null(markers)) {
    return(c("CD38", "CD138", "CD3", "CD7"))
  }
  markers
}

.marker_plot_name <- function(marker) {
  paste0("umap_", tolower(gsub("[^A-Za-z0-9]+", "", as.character(marker))))
}

.normalize_variant_queries <- function(variants) {
  if (is.null(variants)) return(NULL)
  variants <- as.character(variants)
  variants <- trimws(variants)
  variants <- variants[!is.na(variants) & nzchar(variants)]
  unique(variants)
}

.resolve_seed_variants <- function(cfg) {
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  .normalize_variant_queries(cfg$seed_variants %||% cfg$variant_seed_markers)
}

.resolve_variant_overlay <- function(cfg = NULL) {
  variants <- if (is.list(cfg)) cfg$variant_overlay else cfg
  .normalize_variant_queries(variants)
}

.variant_plot_name <- function(variant) {
  paste0("umap_variant_", tolower(gsub("[^A-Za-z0-9]+", "", as.character(variant))))
}

.resolve_cluster_assay <- function(cluster_assay) {
  if (is.null(cluster_assay) || !length(cluster_assay) || all(is.na(cluster_assay))) return("vaf")
  val <- tolower(gsub("[ _-]+", "", as.character(cluster_assay[[1]])))
  if (val %in% c("vaf", "dna", "genotype", "variant")) return("vaf")
  if (val %in% c("protein", "adt")) return("protein")
  stop("cluster_assay must be 'vaf' or 'protein'.", call. = FALSE)
}

.cluster_assay_label <- function(cluster_assay) {
  if (.resolve_cluster_assay(cluster_assay) == "protein") {
    "Protein assay clustering"
  } else {
    "VAF assay clustering"
  }
}

.cluster_assay_tag <- function(cluster_assay) {
  .resolve_cluster_assay(cluster_assay)
}

.normalize_cell_type_markers <- function(cell_type_markers) {
  if (is.null(cell_type_markers)) return(NULL)
  if (!is.list(cell_type_markers) || !length(cell_type_markers)) {
    stop("cell_type_markers must be a named list.", call. = FALSE)
  }
  class_names <- trimws(as.character(names(cell_type_markers)))
  if (is.null(class_names) || any(is.na(class_names)) || any(!nzchar(class_names))) {
    stop("cell_type_markers must be a named list with non-empty class names.", call. = FALSE)
  }
  if (anyDuplicated(class_names)) {
    stop("cell_type_markers class names must be unique.", call. = FALSE)
  }

  out <- vector("list", length(cell_type_markers))
  names(out) <- class_names
  for (i in seq_along(cell_type_markers)) {
    spec <- cell_type_markers[[i]]
    if (is.character(spec)) spec <- list(positive = spec)
    if (!is.list(spec)) {
      stop("Each cell_type_markers entry must be a list or character vector.", call. = FALSE)
    }
    positive <- .sanitize_vis_markers(spec$positive %||% spec$pos %||% spec$markers)
    negative <- .sanitize_vis_markers(spec$negative %||% spec$neg)
    if (is.null(positive) || !length(positive)) {
      stop("Each cell_type_markers entry must define at least one positive marker.", call. = FALSE)
    }
    out[[i]] <- list(positive = positive, negative = negative)
  }
  out
}

.normalize_marker_class_names <- function(classes) {
  if (is.null(classes)) return(NULL)
  classes <- as.character(classes)
  classes <- trimws(classes)
  classes <- classes[!is.na(classes) & nzchar(classes)]
  unique(classes)
}

.use_marker_class_protein_seeding <- function(cfg) {
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  marker_spec <- cfg$cell_type_markers
  if (is.null(marker_spec) || !length(marker_spec)) return(FALSE)
  tumor_classes <- .normalize_marker_class_names(cfg$tumor_marker_classes)
  reference_classes <- .normalize_marker_class_names(cfg$reference_marker_classes)
  (length(tumor_classes %||% character(0)) + length(reference_classes %||% character(0))) > 0
}

.resolve_protein_seed_markers <- function(cfg) {
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  list(
    low_ref_markers = .sanitize_vis_markers(cfg$low_ref_exprs),
    high_tumor_markers = .sanitize_vis_markers(cfg$high_tumor_exprs),
    high_ref_markers = .sanitize_vis_markers(cfg$high_ref_exprs)
  )
}

.resolve_variant_row_groups <- function(sce, variants) {
  .validate_sce(sce, ".resolve_variant_row_groups")
  queries <- .normalize_variant_queries(variants)
  if (is.null(queries) || !length(queries)) return(list())

  normalize_vec <- function(x) {
    x <- trimws(as.character(x))
    x[!nzchar(x)] <- NA_character_
    toupper(x)
  }

  rd <- SummarizedExperiment::rowData(sce)
  rownames_vec <- rownames(sce)
  if (is.null(rownames_vec) || length(rownames_vec) != nrow(sce)) {
    rownames_vec <- rownames(rd)
  }
  exact_fields <- list(
    rowname = rownames_vec,
    variant_id = tryCatch(.variant_ids_from_rowdata(sce), error = function(e) NULL),
    variant_key = tryCatch(.variant_key_from_rowdata(sce), error = function(e) NULL),
    id = if ("ID" %in% colnames(rd)) rd[["ID"]] else NULL
  )
  gene_cols <- intersect(
    c("Gene", "gene", "GeneName", "gene_name", "SYMBOL", "symbol", "Hugo_Symbol", "gene_symbol", "Gene_Symbol", "Gene.refGene"),
    colnames(rd)
  )
  gene_matches_query <- function(vals, query_norm) {
    vals <- normalize_vec(vals)
    out <- rep(FALSE, length(vals))
    keep <- !is.na(vals)
    if (!any(keep)) return(out)
    split_vals <- strsplit(vals[keep], "[,;|]", perl = TRUE)
    out[keep] <- vapply(split_vals, function(tokens) {
      query_norm %in% trimws(tokens)
    }, logical(1))
    out
  }

  out <- vector("list", length(queries))
  names(out) <- queries
  missing <- character(0)
  for (i in seq_along(queries)) {
    query <- queries[[i]]
    query_norm <- normalize_vec(query)
    hits <- integer(0)

    for (field in exact_fields) {
      if (is.null(field)) next
      vals <- normalize_vec(field)
      hits <- c(hits, which(!is.na(vals) & vals == query_norm))
    }
    if (!length(hits) && length(gene_cols)) {
      for (col_nm in gene_cols) {
        hits <- c(hits, which(gene_matches_query(rd[[col_nm]], query_norm)))
      }
    }
    hits <- sort(unique(hits))
    if (!length(hits)) {
      missing <- c(missing, query)
    } else {
      out[[i]] <- hits
    }
  }

  if (length(missing)) {
    stop(
      "Could not resolve variant queries: ",
      paste(unique(missing), collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  out
}

.collapse_ngt_states <- function(ngt_mat) {
  if (is.null(ngt_mat)) return(NULL)
  if (is.null(dim(ngt_mat))) ngt_mat <- matrix(ngt_mat, nrow = 1L)
  ngt_mat <- apply(ngt_mat, 2L, as.integer)
  if (is.null(dim(ngt_mat))) ngt_mat <- matrix(ngt_mat, nrow = 1L)

  out <- rep(NA_real_, ncol(ngt_mat))
  for (j in seq_len(ncol(ngt_mat))) {
    vals <- suppressWarnings(as.integer(ngt_mat[, j]))
    vals <- vals[!is.na(vals)]
    if (!length(vals)) next
    if (any(vals == 2L, na.rm = TRUE)) {
      out[[j]] <- 2
    } else if (any(vals == 1L, na.rm = TRUE)) {
      out[[j]] <- 1
    } else if (any(vals == 0L, na.rm = TRUE)) {
      out[[j]] <- 0
    } else if (any(vals == 3L, na.rm = TRUE)) {
      out[[j]] <- 3
    }
  }
  out
}

.compute_variant_ngt_vectors <- function(sce, cfg, variants) {
  .validate_sce(sce, ".compute_variant_ngt_vectors")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  queries <- .normalize_variant_queries(variants)
  if (is.null(queries) || !length(queries)) return(list())

  ngt_name <- .resolve_assay_name(sce, cfg$ngt_assay %||% c("NGT", "ngt"), error_if_missing = FALSE)
  if (is.null(ngt_name)) {
    stop("NGT assay is required for variant seeding or variant overlays.", call. = FALSE)
  }
  ngt <- as_matrix(SummarizedExperiment::assay(sce, ngt_name))
  row_groups <- .resolve_variant_row_groups(sce, queries)

  out <- vector("list", length(row_groups))
  names(out) <- names(row_groups)
  for (nm in names(row_groups)) {
    idx <- row_groups[[nm]]
    vals <- .collapse_ngt_states(ngt[idx, , drop = FALSE])
    names(vals) <- colnames(sce)
    out[[nm]] <- vals
  }
  attr(out, "matched_rows") <- lapply(row_groups, function(idx) rownames(sce)[idx])
  out
}

.zscore_by_group <- function(v, group) {
  v <- as.numeric(v)
  group <- as.character(group)
  out <- rep(NA_real_, length(v))
  if (!length(v)) return(out)
  for (grp in unique(group)) {
    idx <- which(group == grp)
    vals <- v[idx]
    finite <- is.finite(vals)
    if (!any(finite)) next
    finite_idx <- idx[finite]
    finite_vals <- vals[finite]
    if (length(finite_vals) <= 1L) {
      out[finite_idx] <- 0
      next
    }
    sd_val <- stats::sd(finite_vals, na.rm = TRUE)
    if (!is.finite(sd_val) || sd_val <= .Machine$double.eps) {
      out[finite_idx] <- 0
      next
    }
    mu <- mean(finite_vals, na.rm = TRUE)
    out[finite_idx] <- (finite_vals - mu) / sd_val
  }
  out
}

.row_mean_or_na <- function(mat) {
  if (is.null(mat)) return(NULL)
  if (is.null(dim(mat))) mat <- matrix(mat, ncol = 1)
  out <- rowMeans(mat, na.rm = TRUE)
  all_missing <- rowSums(is.finite(mat)) == 0
  out[all_missing] <- NA_real_
  out
}

.annotate_marker_cell_types <- function(sce, per_cell, cfg) {
  .validate_sce(sce, ".annotate_marker_cell_types")
  if (!is.data.frame(per_cell)) stop("per_cell must be a data.frame.", call. = FALSE)
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)

  marker_spec <- .normalize_cell_type_markers(cfg$cell_type_markers)
  if (is.null(marker_spec)) {
    return(list(sce = sce, per_cell = per_cell, marker_scores = NULL))
  }
  if (!all(c("cell", "sample") %in% colnames(per_cell))) {
    stop("per_cell must include cell and sample columns.", call. = FALSE)
  }

  cell_names <- as.character(per_cell$cell)
  ord <- match(cell_names, colnames(sce))
  if (anyNA(ord)) stop("Some per_cell cells are not present in colnames(sce).", call. = FALSE)

  class_names <- names(marker_spec)
  level_names <- c(class_names, "ambiguous")
  marker_names <- unique(unlist(lapply(marker_spec, function(x) c(x$positive, x$negative %||% character(0))), use.names = FALSE))

  marker_mat <- matrix(NA_real_, nrow = nrow(per_cell), ncol = length(marker_names),
                       dimnames = list(cell_names, marker_names))
  for (marker in marker_names) {
    marker_mat[, marker] <- .zscore_by_group(
      get_marker_vector(sce, cfg, as.character(per_cell$sample), marker),
      per_cell$sample
    )
  }

  score_mat <- matrix(NA_real_, nrow = nrow(per_cell), ncol = length(class_names),
                      dimnames = list(cell_names, class_names))
  for (cls in class_names) {
    spec <- marker_spec[[cls]]
    pos_score <- .row_mean_or_na(marker_mat[, spec$positive, drop = FALSE])
    neg_score <- if (!is.null(spec$negative) && length(spec$negative)) {
      .row_mean_or_na(marker_mat[, spec$negative, drop = FALSE])
    } else {
      rep(0, nrow(per_cell))
    }
    cls_score <- pos_score - neg_score
    cls_score[!is.finite(pos_score)] <- NA_real_
    score_mat[, cls] <- cls_score
  }

  marker_label <- rep("ambiguous", nrow(per_cell))
  for (i in seq_len(nrow(score_mat))) {
    scores <- score_mat[i, ]
    finite <- is.finite(scores)
    if (!any(finite)) next
    scores_finite <- scores[finite]
    max_score <- max(scores_finite, na.rm = TRUE)
    if (!is.finite(max_score) || max_score <= 0) next
    best <- names(scores_finite)[scores_finite == max_score]
    if (length(best) == 1L) marker_label[[i]] <- best[[1]]
  }

  cluster_label <- rep("ambiguous", nrow(per_cell))
  if ("cluster_id" %in% colnames(per_cell)) {
    majority_thr <- cfg$cluster_majority_min %||% cfg$cluster_majority %||% 0.5
    grp <- paste(as.character(per_cell$sample), as.character(per_cell$cluster_id), sep = "||")
    for (g in unique(grp)) {
      idx <- which(grp == g)
      lbl <- marker_label[idx]
      counts <- table(lbl)
      if (!length(counts)) next
      winners <- names(counts)[counts == max(counts)]
      winner <- winners[[1]]
      winner_frac <- unname(max(counts) / length(idx))
      if (length(winners) == 1L && !is.na(winner) && nzchar(winner) &&
          winner != "ambiguous" && is.finite(winner_frac) && winner_frac > majority_thr) {
        cluster_label[idx] <- winner
      }
    }
  }

  per_cell$marker_cell_type <- factor(marker_label, levels = level_names)
  per_cell$marker_cell_type_cluster <- factor(cluster_label, levels = level_names)

  SummarizedExperiment::colData(sce)$marker_cell_type <- per_cell$marker_cell_type[ord]
  SummarizedExperiment::colData(sce)$marker_cell_type_cluster <- per_cell$marker_cell_type_cluster[ord]
  S4Vectors::metadata(sce)$cell_classification_marker_cell_type_classes <- class_names
  S4Vectors::metadata(sce)$cell_classification_marker_spec <- marker_spec
  S4Vectors::metadata(sce)$cell_classification_marker_scores <- score_mat

  list(sce = sce, per_cell = per_cell, marker_scores = score_mat)
}

.apply_marker_class_final_labels <- function(sce, per_cell, cfg) {
  .validate_sce(sce, ".apply_marker_class_final_labels")
  if (!is.data.frame(per_cell)) stop("per_cell must be a data.frame.", call. = FALSE)
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)

  tumor_classes <- .normalize_marker_class_names(cfg$tumor_marker_classes)
  reference_classes <- .normalize_marker_class_names(cfg$reference_marker_classes)
  if (is.null(tumor_classes) && is.null(reference_classes)) {
    return(list(sce = sce, per_cell = per_cell))
  }
  if (!("marker_cell_type_cluster" %in% colnames(per_cell))) {
    warning("marker_cell_type_cluster not available; skipping marker-based final label mapping.", call. = FALSE)
    return(list(sce = sce, per_cell = per_cell))
  }
  overlap <- intersect(tumor_classes %||% character(0), reference_classes %||% character(0))
  if (length(overlap)) {
    stop("tumor_marker_classes and reference_marker_classes must be disjoint.", call. = FALSE)
  }

  marker_cluster <- as.character(per_cell$marker_cell_type_cluster)
  final_chr <- rep("ambiguous", nrow(per_cell))
  if (!is.null(tumor_classes) && length(tumor_classes)) {
    final_chr[marker_cluster %in% tumor_classes] <- "tumor"
  }
  if (!is.null(reference_classes) && length(reference_classes)) {
    final_chr[marker_cluster %in% reference_classes] <- "reference"
  }

  per_cell$final_label <- factor(final_chr, levels = c("tumor", "reference", "ambiguous"))
  per_cell$cluster_assignment <- factor(final_chr, levels = c("tumor", "reference", "ambiguous"))

  cluster_label <- rep(NA_character_, nrow(per_cell))
  valid_cluster <- !is.na(per_cell$cluster_id) & !is.na(final_chr) & final_chr != ""
  if (any(valid_cluster)) {
    cluster_label[valid_cluster] <- sprintf(
      "%s_k%02d_%s",
      per_cell$sample[valid_cluster],
      as.integer(per_cell$cluster_id[valid_cluster]),
      final_chr[valid_cluster]
    )
  }
  per_cell$cluster_label <- cluster_label

  ord <- match(colnames(sce), per_cell$cell)
  if (anyNA(ord)) stop("Cell ordering mismatch between SCE and per-cell table.", call. = FALSE)
  final_factor <- factor(per_cell$final_label[ord], levels = c("tumor", "reference", "ambiguous"))
  SummarizedExperiment::colData(sce)$cell_classification <- final_factor
  SummarizedExperiment::colData(sce)$final_label <- final_factor
  SummarizedExperiment::colData(sce)$cluster_label <- per_cell$cluster_label[ord]
  S4Vectors::metadata(sce)$cell_classification_marker_final_label_source <- "marker_cell_type_cluster"
  S4Vectors::metadata(sce)$cell_classification_tumor_marker_classes <- tumor_classes %||% character(0)
  S4Vectors::metadata(sce)$cell_classification_reference_marker_classes <- reference_classes %||% character(0)

  list(sce = sce, per_cell = per_cell)
}

#' @title Get marker expression vector
#'
#' @description
#'
#' Retrieve marker expression from Protein altExp assays or colData.
#'
#' @param sce SingleCellExperiment; may include Protein altExp with assays listed
#'   in `cfg$protein_assay`.
#' @param cfg list; configuration list.
#' @param sample_vec character vector (length = ncol(sce)); sample IDs per cell.
#' @param markers character vector; marker names to extract.
#' @return numeric vector of marker expression values (length = ncol(sce)).
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   prot <- matrix(1:4, nrow = 2, dimnames = list(c("CD3", "CD4"), c("c1", "c2")))
#'   prot_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = prot))
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 1, 2)))
#'   SingleCellExperiment::altExp(sce, "Protein") <- prot_sce
#'   cfg <- default_cell_classification_config()
#'   get_marker_vector(sce, cfg, sample_vec = c("S1", "S1"), markers = c("CD3"))
#' }
#' @export
get_marker_vector <- function(sce, cfg, sample_vec, markers) {
  .validate_sce(sce, "get_marker_vector")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  if (!is.null(sample_vec) && length(sample_vec) != ncol(sce)) {
    stop("sample_vec length must match number of cells.", call. = FALSE)
  }
  markers <- as.character(markers)
  markers <- markers[!is.na(markers) & nzchar(markers)]
  if (!length(markers)) return(rep(NA_real_, length(sample_vec)))

  match_markers_to_rows <- function(markers, rownames_vec) {
    if (!length(markers) || !length(rownames_vec)) return(character(0))
    rn <- as.character(rownames_vec)
    rn_upper <- toupper(rn)
    rn_norm <- toupper(gsub("\\s*\\(.*\\)$", "", rn))
    rn_norm <- gsub("[^A-Z0-9]+", "", rn_norm)
    out <- character(0)
    for (m in toupper(markers)) {
      m_norm <- gsub("[^A-Z0-9]+", "", m)
      hit <- rn[rn_upper == m]
      if (!length(hit)) hit <- rn[rn_norm == m_norm]
      if (!length(hit)) {
        pat <- paste0("(^|[^A-Za-z0-9])", m, "([^A-Za-z0-9]|$)")
        hit <- rn[grepl(pat, rn, ignore.case = TRUE, perl = TRUE)]
      }
      if (length(hit)) out <- c(out, hit)
    }
    unique(out)
  }

  # Prefer dsb-normalized protein assay if available; otherwise fall back to raw counts.
  if (!is.null(cfg$protein_altExp) && cfg$protein_altExp %in% SingleCellExperiment::altExpNames(sce)) {
    adt <- SingleCellExperiment::altExp(sce, cfg$protein_altExp)

    assays_to_try <- cfg$protein_assay
    if (is.null(assays_to_try) || !length(assays_to_try)) assays_to_try <- c("dsb", "counts")
    assays_to_try <- as.character(assays_to_try)

    assay_use <- intersect(assays_to_try, SummarizedExperiment::assayNames(adt))[1]
    if (!is.na(assay_use) && !is.null(assay_use)) {
      present <- match_markers_to_rows(markers, rownames(adt))
      if (length(present)) {
        mat <- as_matrix(SummarizedExperiment::assay(adt, assay_use))[present, , drop = FALSE]
        v <- if (nrow(mat) == 1) mat[1, ] else colMeans(mat, na.rm = TRUE)
        return(as.numeric(v))
      }
    }
  }

  # Fallback to colData column(s)
  cdn <- intersect(markers, colnames(SummarizedExperiment::colData(sce)))
  if (length(cdn)) {
    mat <- as.data.frame(SummarizedExperiment::colData(sce)[, cdn, drop = FALSE])
    mat <- as.matrix(mat)
    v <- if (ncol(mat) == 1) mat[, 1] else rowMeans(mat, na.rm = TRUE)
    return(as.numeric(v))
  }

  # If nothing, return NAs
  rep(NA_real_, length(sample_vec))
}

#' @title Compute UMAP coordinates from VAF
#'
#' @description
#'
#' Build a 2D embedding from VAF data for selected cells.
#'
#' @param sce SingleCellExperiment; must contain a VAF assay.
#' @param cells integer or character vector; columns (cells) to include.
#' @param cfg list; configuration list with UMAP settings.
#' @param sample_id character(1) or NULL; label used in warnings.
#' @param verbose logical(1); whether to emit progress messages.
#' @return numeric matrix with two columns (UMAP coordinates), or NULL.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("uwot", quietly = TRUE)) {
#'   vaf <- matrix(runif(20), nrow = 4)
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf))
#'   cfg <- default_cell_classification_config()
#'   compute_umap_from_vaf(sce, cells = seq_len(ncol(sce)), cfg = cfg)
#' }
#' @export
compute_umap_from_vaf <- function(sce, cells, cfg, sample_id = NULL, verbose = TRUE) {
  .validate_sce(sce, "compute_umap_from_vaf")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (is.null(cells) || !length(cells)) return(NULL)
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  vaf_name <- .resolve_assay_name(sce, cfg$vaf_assay %||% c("VAF", "vaf"), error_if_missing = FALSE)
  if (is.null(vaf_name)) return(NULL)

  V <- as.matrix(SummarizedExperiment::assay(sce, vaf_name)[, cells, drop = FALSE])
  if (!nrow(V) || !ncol(V)) return(NULL)
  V[!is.finite(V)] <- 0

  dp_name <- .resolve_assay_name(sce, cfg$dp_assay %||% c("DP", "dp"), error_if_missing = FALSE)
  DP <- if (!is.null(dp_name)) as.matrix(SummarizedExperiment::assay(sce, dp_name)[, cells, drop = FALSE]) else NULL

  # treat entries below thresholds as 0 (absent)
  if (!is.null(DP)) {
    V[(V < (cfg$vaf_threshold %||% 0)) | (DP < (cfg$dp_threshold %||% 0))] <- 0
  } else {
    V[V < (cfg$vaf_threshold %||% 0)] <- 0
  }

  min_feat <- suppressWarnings(as.integer(cfg$cluster_min_features %||% 1L))
  if (!is.finite(min_feat) || min_feat < 1L) min_feat <- 1L
  present <- rowSums(V > 0, na.rm = TRUE)
  keep <- which(present >= min_feat)
  if (!length(keep)) keep <- which(present > 0)
  if (!length(keep)) return(NULL)
  V <- V[keep, , drop = FALSE]

  max_feat <- suppressWarnings(as.integer(cfg$cluster_max_features %||% nrow(V)))
  if (!is.finite(max_feat) || max_feat < 1L) max_feat <- nrow(V)
  if (nrow(V) > max_feat) {
    vars <- matrixStats::rowVars(V, na.rm = TRUE)
    ord <- order(vars, decreasing = TRUE)
    V <- V[ord[seq_len(max_feat)], , drop = FALSE]
  }

  mat <- t(V)
  mat[!is.finite(mat)] <- 0
  if (!nrow(mat) || !ncol(mat)) return(NULL)

  nn_target <- suppressWarnings(as.integer(cfg$umap_n_neighbors %||% 15L))
  if (!is.finite(nn_target) || nn_target < 2L) nn_target <- 15L
  nn <- min(nn_target, max(2L, nrow(mat) - 1L))
  .local_pkg_seed(cfg$seed %||% 123L)
  coords <- tryCatch(
    uwot::umap(
      mat,
      n_neighbors = nn,
      min_dist = cfg$umap_min_dist %||% 0.3,
      metric = cfg$umap_metric %||% "euclidean",
      verbose = FALSE,
      n_threads = 1,
      init = "spectral"
    ),
    error = function(e) {
      .vmsg(verbose, sprintf("UMAP failed for %s (%s); falling back to PCA", sample_id %||% "sample", e$message))
      pc <- tryCatch(stats::prcomp(mat, center = FALSE, scale. = FALSE), error = function(e2) NULL)
      if (is.null(pc) || is.null(pc$x)) return(NULL)
      tmp <- pc$x[, seq_len(min(2, ncol(pc$x))), drop = FALSE]
      if (ncol(tmp) < 2) tmp <- cbind(tmp, 0)
      tmp
    }
  )
  if (is.null(coords)) return(NULL)
  if (!is.matrix(coords)) coords <- as.matrix(coords)
  if (ncol(coords) < 2) coords <- cbind(coords, 0)
  coords
}

#' @title Cluster coordinates using Leiden
#'
#' @description
#'
#' Run Leiden clustering on a kNN graph built from coordinates.
#'
#' @param coords numeric matrix; rows are cells, columns are dimensions.
#' @param k integer(1); number of nearest neighbors.
#' @param resolution numeric(1); Leiden resolution parameter.
#' @return integer vector of cluster assignments (length = nrow(coords)).
#' @examples
#' set.seed(1)
#' coords <- rbind(matrix(rnorm(100), ncol = 2),
#'                 matrix(rnorm(100, mean = 6), ncol = 2))
#' table(cluster_using_leiden(coords, k = 10, resolution = 0.5))
#' @export
cluster_using_leiden <- function(coords, k = 30, resolution = 0.5) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Please install 'igraph'")
  if (!requireNamespace("FNN", quietly = TRUE)) stop("Please install 'FNN'")
  coords <- as.matrix(coords)
  if (!nrow(coords)) return(integer(0))
  k <- as.integer(k)
  if (!is.finite(k) || k < 1L) k <- 1L
  k <- min(k, nrow(coords) - 1L)
  if (k < 1L) return(rep(1L, nrow(coords)))

  knn <- FNN::get.knn(coords, k = k)

  n_cells <- nrow(coords)
  edges <- vector("list", n_cells)
  for (i in seq_len(n_cells)) {
    edges[[i]] <- rbind(rep(i, k), knn$nn.index[i, ])
  }
  edge_mat <- do.call(cbind, edges)

  g <- igraph::make_graph(as.vector(edge_mat), directed = FALSE)
  g <- igraph::simplify(g)

  leiden_res <- igraph::cluster_leiden(
    g,
    objective_function = "modularity",
    resolution_parameter = resolution
  )

  as.integer(leiden_res$membership)
}

#' @title Cluster coordinates with configured method
#'
#' @description
#'
#' Choose clustering method (hclust, kmeans, or leiden) based on `cfg`.
#'
#' @param coords matrix-like; rows are cells, columns are dimensions.
#' @param cfg list; configuration list with clustering parameters.
#' @return integer vector of cluster assignments.
#' @examples
#' coords <- matrix(rnorm(40), ncol = 2)
#' cfg <- default_cell_classification_config()
#' cluster_from_coords(coords, cfg)
#' @export
cluster_from_coords <- function(coords, cfg) {
  .validate_matrixlike(coords, "coords")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  n <- nrow(coords)
  if (n <= 1) return(rep(1L, n))
  if (n == 2) return(c(1L, 2L))
  coords[!is.finite(coords)] <- 0

  method_raw <- cfg$cluster_method %||% "hclust"
  method <- tolower(gsub("[ _-]+", "", as.character(method_raw)))
  if (method %in% c("hclust","hier","hierarchical","ward","wardd2")) method <- "hclust"
  if (method %in% c("kmeans","kmean")) method <- "kmeans"
  if (method %in% c("leiden","lieden","liden")) method <- "leiden"
  if (!method %in% c("hclust","kmeans","leiden")) {
    stop("cluster_method must be 'hclust'/'hierarchical', 'kmeans', or 'leiden'.", call. = FALSE)
  }
  if (method == "leiden") {
    k <- cfg$leiden_k %||% 30L
    resolution <- cfg$leiden_resolution %||% 0.1
    return(cluster_using_leiden(coords, k = k, resolution = resolution))
  }

  k_values <- cfg$cluster_k_values %||% 2L
  k_values <- sort(unique(as.integer(k_values)))
  k_values <- k_values[k_values >= 2 & k_values <= n]
  if (!length(k_values)) k_values <- min(2L, n)

  use_dist <- TRUE
  max_dist_cells <- suppressWarnings(as.integer(cfg$cluster_max_dist_cells %||% NA_integer_))
  if (is.finite(max_dist_cells) && max_dist_cells > 0L && n > max_dist_cells) {
    use_dist <- FALSE
    if (method == "hclust") {
      warning("cluster_from_coords: n_cells=", n,
              " exceeds cluster_max_dist_cells=", max_dist_cells,
              "; switching from hclust to kmeans to avoid O(n^2) dist.", call. = FALSE)
      method <- "kmeans"
    }
  }

  d <- NULL
  if (isTRUE(use_dist)) {
    d <- tryCatch(stats::dist(coords), error = function(e) NULL)
    if (is.null(d)) return(rep(1L, n))
  }
  hc <- NULL
  if (method == "hclust") {
    if (is.null(d)) return(rep(1L, n))
    hc <- tryCatch(stats::hclust(d, method = "ward.D2"), error = function(e) NULL)
    if (is.null(hc)) return(rep(1L, n))
  }

  if (method == "kmeans") {
    nstart <- suppressWarnings(as.integer(cfg$kmeans_nstart %||% 50L))
    if (!is.finite(nstart) || nstart < 1L) nstart <- 10L
    if (!is.null(cfg$seed)) {
      .local_pkg_seed(cfg$seed)
    }
  }

  cand <- list()

  for (k in k_values) {
    labs <- NULL
    if (method == "hclust") {
      labs <- tryCatch(stats::cutree(hc, k = k), error = function(e) NULL)
    } else {
      km <- tryCatch(stats::kmeans(coords, centers = k, nstart = nstart), error = function(e) NULL)
      if (!is.null(km)) labs <- km$cluster
    }
    if (is.null(labs) || length(unique(labs)) < 2) next

    sil_score <- if (!is.null(d)) tryCatch({
      sil <- cluster::silhouette(labs, d)
      mean(sil[, "sil_width"], na.rm = TRUE)
    }, error = function(e) NA_real_) else NA_real_

    if (is.na(sil_score) && method == "hclust") {
      height_idx <- max(1L, length(hc$height) - (k - 1L))
      sil_score <- hc$height[height_idx]
    }

    wss <- 0
    labs_int <- as.integer(labs)
    for (cl in unique(labs_int)) {
      pts <- coords[labs_int == cl, , drop = FALSE]
      if (nrow(pts) <= 1) next
      ctr <- colMeans(pts)
      dif <- sweep(pts, 2, ctr, FUN = "-", check.margin = FALSE)
      wss <- wss + sum(dif * dif)
    }

    cand[[length(cand) + 1L]] <- list(k = k,
                                      labs = labs_int,
                                      sil = sil_score,
                                      wss = wss)
  }

  if (!length(cand)) {
    labs <- NULL
    if (method == "hclust") {
      labs <- tryCatch(stats::cutree(hc, k = min(k_values)), error = function(e) NULL)
    } else {
      km <- tryCatch(stats::kmeans(coords, centers = min(k_values), nstart = nstart), error = function(e) NULL)
      if (!is.null(km)) labs <- km$cluster
    }
    if (is.null(labs)) return(rep(1L, n))
    return(as.integer(labs))
  }

  sil_vec <- vapply(cand, function(x) x$sil, numeric(1))
  wss_vec <- vapply(cand, function(x) x$wss, numeric(1))

  normalize01 <- function(x) {
    finite <- is.finite(x)
    if (!any(finite)) return(rep(NA_real_, length(x)))
    rng <- range(x[finite])
    if (!is.finite(rng[1]) || !is.finite(rng[2]) || (rng[2] - rng[1]) <= .Machine$double.eps) {
      out <- rep(0.5, length(x))
      out[!finite] <- NA_real_
      return(out)
    }
    out <- (x - rng[1]) / (rng[2] - rng[1])
    out[!finite] <- NA_real_
    out
  }

  alpha <- cfg$cluster_score_weight %||% 0.5
  alpha <- min(max(alpha, 0), 1)
  sil_norm <- normalize01(sil_vec)
  wss_norm <- normalize01(-wss_vec)  # smaller WSS is better
  combo <- alpha * sil_norm + (1 - alpha) * wss_norm

  if (all(is.na(combo))) {
    combo <- sil_norm
    if (all(is.na(combo))) combo <- -wss_vec
  }

  combo[!is.finite(combo)] <- -Inf
  best_idx <- which.max(combo)
  best <- cand[[best_idx]]

  labs <- best$labs
  attr(labs, "selected_k") <- best$k
  labs
}

## ===========================
## UMAP + plotting helpers
## ===========================
#' @title Build sample-specific cluster keys
#'
#' @description
#' Build sample-specific cluster keys
#'
#' @param sample_vec character vector; sample IDs per cell.
#' @param cluster_id integer vector; cluster IDs per cell.
#' @return character vector of keys like "sample_k01".
#' @keywords internal
.make_cluster_key <- function(sample_vec, cluster_id) {
  ifelse(is.na(cluster_id), NA_character_, sprintf("%s_k%02d", sample_vec, as.integer(cluster_id)))
}

#' @title Remap cluster IDs using a named map
#'
#' @description
#' Remap cluster IDs using a named map
#'
#' @param cluster_ids integer vector; original cluster IDs.
#' @param cluster_id_map named vector; names are old IDs, values are new IDs.
#' @return integer vector of remapped cluster IDs.
#' @keywords internal
.remap_cluster_ids_simple <- function(cluster_ids, cluster_id_map) {
  if (is.null(cluster_id_map)) return(cluster_ids)
  if (is.data.frame(cluster_id_map)) {
    stop("cluster_id_map must be a named vector or list, not a data.frame.", call. = FALSE)
  }
  map <- cluster_id_map
  if (is.list(map) && !is.atomic(map)) {
    stop("cluster_id_map list must be handled by sample.", call. = FALSE)
  }
  if (is.null(names(map)) || !length(names(map))) {
    stop("cluster_id_map must be a named vector (names = old ids, values = new ids).", call. = FALSE)
  }
  old <- as.character(cluster_ids)
  out <- cluster_ids
  for (nm in names(map)) {
    out[old == nm] <- map[[nm]]
  }
  suppressWarnings(as.integer(out))
}

#' @title Remap cluster IDs with optional per-sample maps
#'
#' @description
#' Remap cluster IDs with optional per-sample maps
#'
#' @param cluster_ids integer vector; original cluster IDs.
#' @param sample_vec character vector; sample IDs per cell.
#' @param cluster_id_map named vector or named list of vectors by sample.
#' @return integer vector of remapped cluster IDs.
#' @keywords internal
.remap_cluster_ids <- function(cluster_ids, sample_vec, cluster_id_map) {
  if (is.null(cluster_id_map)) return(cluster_ids)
  if (is.list(cluster_id_map) && !is.data.frame(cluster_id_map)) {
    if (is.null(names(cluster_id_map))) {
      stop("cluster_id_map list must be named by sample.", call. = FALSE)
    }
    out <- cluster_ids
    for (smp in names(cluster_id_map)) {
      sel <- sample_vec == smp
      if (!any(sel)) next
      out[sel] <- .remap_cluster_ids_simple(out[sel], cluster_id_map[[smp]])
    }
    return(out)
  }
  .remap_cluster_ids_simple(cluster_ids, cluster_id_map)
}

#' @title Coerce UMAP coordinates to a data.frame
#'
#' @description
#' Coerce UMAP coordinates to a data.frame
#'
#' @param umap_coords matrix or data.frame; must contain UMAP1/UMAP2 or at least 2 columns.
#' @param cells character vector or NULL; cell identifiers when not provided in `umap_coords`.
#' @return data.frame with columns `cell`, `UMAP1`, `UMAP2`.
#' @keywords internal
.coerce_umap_coords_df <- function(umap_coords, cells = NULL) {
  if (is.null(umap_coords)) stop("umap_coords must be provided.", call. = FALSE)
  if (is.data.frame(umap_coords)) {
    df <- umap_coords
  } else if (is.matrix(umap_coords)) {
    df <- as.data.frame(umap_coords, stringsAsFactors = FALSE)
  } else {
    stop("umap_coords must be a data.frame or matrix.", call. = FALSE)
  }

  if (!all(c("UMAP1","UMAP2") %in% names(df))) {
    if (ncol(df) >= 2) {
      df <- df[, seq_len(2), drop = FALSE]
      names(df) <- c("UMAP1","UMAP2")
    } else {
      stop("umap_coords must have UMAP1 and UMAP2 columns.", call. = FALSE)
    }
  }

  if ("cell" %in% names(df)) {
    cell <- as.character(df$cell)
  } else if (!is.null(rownames(df)) && all(nzchar(rownames(df)))) {
    cell <- rownames(df)
  } else if (!is.null(cells) && length(cells) == nrow(df)) {
    cell <- as.character(cells)
  } else {
    stop("umap_coords must include cell identifiers.", call. = FALSE)
  }

  data.frame(
    cell = cell,
    UMAP1 = as.numeric(df$UMAP1),
    UMAP2 = as.numeric(df$UMAP2),
    stringsAsFactors = FALSE
  )
}

#' @title Coerce cluster IDs to a named vector
#'
#' @description
#' Coerce cluster IDs to a named vector
#'
#' @param clusters integer vector or data.frame with `cell` and `cluster_id`.
#' @param cells character vector or NULL; expected cell order.
#' @return named integer vector of cluster IDs.
#' @keywords internal
.coerce_cluster_ids_vec <- function(clusters, cells = NULL) {
  if (is.null(clusters)) stop("clusters must be provided.", call. = FALSE)
  if (is.data.frame(clusters)) {
    cn <- colnames(clusters)
    cell_col <- if ("cell" %in% cn) "cell" else if ("Cell" %in% cn) "Cell" else NULL
    cl_col <- if ("cluster_id" %in% cn) "cluster_id" else if ("cluster" %in% cn) "cluster" else NULL
    if (is.null(cell_col) || is.null(cl_col)) {
      stop("clusters data.frame must include 'cell' and 'cluster_id' (or 'cluster') columns.", call. = FALSE)
    }
    vec <- clusters[[cl_col]]
    names(vec) <- as.character(clusters[[cell_col]])
  } else if (is.list(clusters)) {
    stop("clusters list must be converted before calling .coerce_cluster_ids_vec().", call. = FALSE)
  } else {
    vec <- clusters
  }

  vec <- suppressWarnings(as.integer(vec))
  if (is.null(names(vec))) {
    if (!is.null(cells) && length(cells) == length(vec)) {
      names(vec) <- as.character(cells)
    }
  }

  if (!is.null(cells)) {
    cells <- as.character(cells)
    if (!all(cells %in% names(vec))) {
      missing <- cells[!cells %in% names(vec)]
      stop("clusters missing cell identifiers: ", paste(head(missing, 5), collapse = ", "), call. = FALSE)
    }
    vec <- vec[cells]
  }

  vec
}

#' @title Split UMAP coordinates by sample
#'
#' @description
#' Split UMAP coordinates by sample
#'
#' @param umap_coords list, matrix, or data.frame; UMAP coordinates.
#' @param feat data.frame; must include `cell` and `sample` columns.
#' @return list of coordinate matrices keyed by sample.
#' @keywords internal
.umap_list_from_input <- function(umap_coords, feat) {
  if (!is.list(feat) && !is.data.frame(feat)) stop("feat must be a data.frame.", call. = FALSE)
  if (!all(c("cell","sample") %in% colnames(feat))) stop("feat must include cell and sample columns.", call. = FALSE)
  samples <- unique(as.character(feat$sample))

  if (is.list(umap_coords) && !is.data.frame(umap_coords)) {
    if (is.null(names(umap_coords))) stop("umap_coords list must be named by sample.", call. = FALSE)
    out <- list()
    for (smp in samples) {
      coords <- umap_coords[[smp]]
      if (is.null(coords)) next
      if (is.data.frame(coords) || is.matrix(coords)) {
        df <- .coerce_umap_coords_df(coords, cells = NULL)
        cells <- feat$cell[feat$sample == smp]
        ord <- match(cells, df$cell)
        if (anyNA(ord)) stop("umap_coords missing cells for sample: ", smp, call. = FALSE)
        coords <- as.matrix(df[ord, c("UMAP1","UMAP2"), drop = FALSE])
      } else {
        stop("umap_coords list entries must be matrix/data.frame.", call. = FALSE)
      }
      if (all(!is.finite(coords))) {
        next
      }
      out[[smp]] <- coords
    }
    return(out)
  }

  df <- .coerce_umap_coords_df(umap_coords, feat$cell)
  ord_all <- match(feat$cell, df$cell)
  if (anyNA(ord_all)) stop("umap_coords missing cells in input.", call. = FALSE)

  split_idx <- split(seq_len(nrow(feat)), feat$sample)
  out <- lapply(names(split_idx), function(smp) {
    idx <- split_idx[[smp]]
    ord <- ord_all[idx]
    coords <- as.matrix(df[ord, c("UMAP1","UMAP2"), drop = FALSE])
    if (all(!is.finite(coords))) return(NULL)
    coords
  })
  names(out) <- names(split_idx)
  out
}

#' @title Split cluster IDs by sample
#'
#' @description
#' Split cluster IDs by sample
#'
#' @param clusters list, vector, or data.frame of cluster IDs.
#' @param feat data.frame; must include `cell` and `sample` columns.
#' @return list of integer vectors keyed by sample.
#' @keywords internal
.cluster_list_from_input <- function(clusters, feat) {
  if (!is.list(feat) && !is.data.frame(feat)) stop("feat must be a data.frame.", call. = FALSE)
  if (!all(c("cell","sample") %in% colnames(feat))) stop("feat must include cell and sample columns.", call. = FALSE)
  samples <- unique(as.character(feat$sample))

  if (is.list(clusters) && !is.data.frame(clusters)) {
    if (is.null(names(clusters))) stop("clusters list must be named by sample.", call. = FALSE)
    out <- list()
    for (smp in samples) {
      cl <- clusters[[smp]]
      if (is.null(cl)) next
      if (is.data.frame(cl)) {
        cl <- .coerce_cluster_ids_vec(cl, cells = NULL)
      }
      cl <- suppressWarnings(as.integer(cl))
      cells <- feat$cell[feat$sample == smp]
      if (!is.null(names(cl))) {
        ord <- match(cells, names(cl))
        if (anyNA(ord)) stop("clusters missing cells for sample: ", smp, call. = FALSE)
        cl <- cl[ord]
      } else if (length(cl) != length(cells)) {
        stop("clusters length mismatch for sample: ", smp, call. = FALSE)
      }
      out[[smp]] <- cl
    }
    return(out)
  }

  cl_vec <- .coerce_cluster_ids_vec(clusters, feat$cell)
  split_idx <- split(seq_len(nrow(feat)), feat$sample)
  out <- lapply(names(split_idx), function(smp) {
    idx <- split_idx[[smp]]
    cl_vec[idx]
  })
  names(out) <- names(split_idx)
  out
}

#' @title Group clonotypes within samples
#'
#' @description
#' Group clonotypes within samples
#'
#' @param clonotype character vector; clonotype IDs.
#' @param sample character vector; sample IDs.
#' @return factor with levels "Primary clonotype", "Other clonotype", "No clonotype".
#' @keywords internal
.make_clonotype_group <- function(clonotype, sample) {
  if (length(clonotype) != length(sample)) stop("clonotype/sample length mismatch.", call. = FALSE)
  out <- rep("No clonotype", length(clonotype))
  for (smp in unique(as.character(sample))) {
    idx <- which(sample == smp)
    cl <- clonotype[idx]
    cl[is_missing_str(cl)] <- NA_character_
    if (any(!is.na(cl))) {
      top <- names(sort(table(cl), decreasing = TRUE))[1]
      out[idx] <- ifelse(is.na(cl), "No clonotype",
                         ifelse(cl == top, "Primary clonotype", "Other clonotype"))
    } else {
      out[idx] <- "No clonotype"
    }
  }
  factor(out, levels = c("Primary clonotype", "Other clonotype", "No clonotype"))
}

#' @title Build a plotting data.frame for UMAP panels
#'
#' @description
#' Build a plotting data.frame for UMAP panels
#'
#' @param sce SingleCellExperiment; used to retrieve marker expression.
#' @param cfg list; configuration list.
#' @param umap_coords matrix/data.frame; UMAP coordinates.
#' @param cluster_id integer vector; cluster IDs per cell.
#' @param feat data.frame or NULL; output of `build_features_and_seeds()`.
#' @param marker_zscore logical(1); z-score marker expression per marker.
#' @return data.frame with UMAP coordinates, clusters, clonotype, and markers.
#' @keywords internal
.build_umap_plot_df <- function(sce, cfg, umap_coords, cluster_id, feat = NULL, marker_zscore = FALSE) {
  .validate_sce(sce, ".build_umap_plot_df")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  if (is.null(feat)) feat <- build_features_and_seeds(sce, cfg)
  if (!is.data.frame(feat) || !all(c("cell","sample","clonotype") %in% colnames(feat))) {
    stop("feat must include cell, sample, and clonotype columns.", call. = FALSE)
  }

  umap_df <- .coerce_umap_coords_df(umap_coords, feat$cell)
  ord_umap <- match(feat$cell, umap_df$cell)
  if (anyNA(ord_umap)) stop("umap_coords missing cells in input.", call. = FALSE)

  if (is.null(names(cluster_id)) && length(cluster_id) == nrow(feat)) {
    names(cluster_id) <- feat$cell
  }
  ord_cl <- match(feat$cell, names(cluster_id))
  if (anyNA(ord_cl)) stop("cluster_id missing cells in input.", call. = FALSE)
  cluster_vec <- suppressWarnings(as.integer(cluster_id[ord_cl]))

  df <- data.frame(
    cell = feat$cell,
    sample = as.character(feat$sample),
    UMAP1 = umap_df$UMAP1[ord_umap],
    UMAP2 = umap_df$UMAP2[ord_umap],
    cluster_id = factor(cluster_vec),
    clonotype = as.character(feat$clonotype),
    stringsAsFactors = FALSE
  )

  .validate_logical_scalar(marker_zscore, "marker_zscore")
  markers <- .resolve_vis_markers(cfg)
  for (m in markers) {
    df[[m]] <- get_marker_vector(sce, cfg, feat$sample, m)
  }
  if (isTRUE(marker_zscore)) {
    for (m in markers) {
      v <- df[[m]]
      finite <- is.finite(v)
      if (sum(finite) > 1) {
        df[[m]] <- as.numeric(scale(v))
      }
    }
  }

  variant_queries <- .resolve_variant_overlay(cfg)
  if (length(variant_queries %||% character(0))) {
    variant_vectors <- .compute_variant_ngt_vectors(sce, cfg, variant_queries)
    ord_variant <- match(df$cell, colnames(sce))
    if (anyNA(ord_variant)) stop("Variant overlay cells missing from SCE.", call. = FALSE)
    for (variant in names(variant_vectors)) {
      df[[variant]] <- as.integer(variant_vectors[[variant]][ord_variant])
    }
  }

  df$clonotype_group <- .make_clonotype_group(df$clonotype, df$sample)
  attr(df, "vis_markers") <- markers
  attr(df, "variant_overlay") <- variant_queries
  df
}

#' @title Create UMAP plot list
#'
#' @description
#' Create UMAP plot list
#'
#' @param df data.frame; output from `.build_umap_plot_df()`.
#' @param include_final logical(1); include final label plot when present.
#' @param cluster_assay_label character(1) or NULL; optional subtitle for the
#'   cluster plot (e.g., "VAF assay clustering").
#' @param point_size numeric(1); point size for UMAP plots.
#' @param clonotype_title character(1); title for the clonotype UMAP panel.
#' @return list of ggplot objects.
#' @keywords internal
.make_umap_plots <- function(
  df,
  include_final = FALSE,
  cluster_assay_label = NULL,
  point_size = 1.1,
  clonotype_title = "UMAP: Primary clonotype"
) {
  if (!is.data.frame(df) || !all(c("UMAP1","UMAP2","sample") %in% colnames(df))) {
    stop("df must include UMAP1, UMAP2, and sample columns.", call. = FALSE)
  }
  point_size <- suppressWarnings(as.numeric(point_size))
  if (!is.finite(point_size) || point_size < 0) point_size <- 1.1
  if (!is.character(clonotype_title) || length(clonotype_title) != 1L || !nzchar(clonotype_title)) {
    clonotype_title <- "UMAP: Primary clonotype"
  }
  dfp <- df[is.finite(df$UMAP1) & is.finite(df$UMAP2), , drop = FALSE]
  if (!nrow(dfp)) return(list())

  legend_theme <- ggplot2::theme(
    legend.key.height = grid::unit(2.5, "mm"),
    legend.key.width = grid::unit(4, "mm"),
    legend.spacing.y = grid::unit(1, "mm"),
    legend.spacing.x = grid::unit(1, "mm"),
    legend.margin = ggplot2::margin(1, 1, 1, 1),
    legend.box.spacing = grid::unit(1, "mm")
  )

  add_facets <- function(p) {
    if (length(unique(dfp$sample)) > 1) {
      p + ggplot2::facet_wrap(~ sample)
    } else {
      p
    }
  }

  p_clusters <- ggplot2::ggplot(dfp, ggplot2::aes(UMAP1, UMAP2, color = cluster_id)) +
    ggplot2::geom_point(alpha = 0.85, size = point_size) +
    ggplot2::scale_color_hue() +
    ggplot2::labs(title = "UMAP: Unsupervised clusters", x = "UMAP1", y = "UMAP2", color = "cluster") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
    legend_theme
  if (!is.null(cluster_assay_label) && nzchar(cluster_assay_label)) {
    p_clusters <- p_clusters +
      ggplot2::labs(subtitle = cluster_assay_label) +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(face = "bold", hjust = 0.5))
  }
  p_clusters <- add_facets(p_clusters)

  p_seed <- NULL
  if ("seed_label" %in% colnames(dfp)) {
    dfp$seed_label <- factor(dfp$seed_label, levels = c("tumor","reference","ambiguous"))
    p_seed <- ggplot2::ggplot(dfp, ggplot2::aes(UMAP1, UMAP2, color = seed_label)) +
      ggplot2::geom_point(alpha = 0.85, size = point_size) +
      ggplot2::scale_color_manual(values = c(
        "tumor" = "#b2182b",
        "reference" = "#2166ac",
        "ambiguous" = "grey70"
      ), drop = FALSE) +
      ggplot2::labs(title = "UMAP: Seeds", x = "UMAP1", y = "UMAP2", color = NULL) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      legend_theme
    p_seed <- add_facets(p_seed)
  }

  marker_plots <- list()
  markers <- .resolve_vis_markers(attr(df, "vis_markers", exact = TRUE))
  for (m in markers) {
    df_marker <- dfp
    df_marker$marker_expr <- df_marker[[m]]
    p <- ggplot2::ggplot(df_marker, ggplot2::aes(x = UMAP1, y = UMAP2, color = marker_expr)) +
      ggplot2::geom_point(alpha = 0.85, size = point_size) +
      ggplot2::scale_color_viridis_c(option = "magma") +
      ggplot2::labs(title = paste0("UMAP: ", m, " expression"), x = "UMAP1", y = "UMAP2", color = "expr") +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      legend_theme
    marker_plots[[m]] <- add_facets(p)
  }

  variant_plots <- list()
  variant_queries <- .resolve_variant_overlay(attr(df, "variant_overlay", exact = TRUE))
  for (variant in variant_queries) {
    if (!(variant %in% colnames(dfp))) next
    df_variant <- dfp
    variant_vals <- suppressWarnings(as.integer(df_variant[[variant]]))
    df_variant$variant_ngt <- factor(
      ifelse(is.na(variant_vals), NA_character_, as.character(variant_vals)),
      levels = c("0", "1", "2", "3")
    )
    p <- ggplot2::ggplot(df_variant, ggplot2::aes(x = UMAP1, y = UMAP2, color = variant_ngt)) +
      ggplot2::geom_point(alpha = 0.85, size = point_size) +
      ggplot2::scale_color_manual(
        values = c(
          "0" = "#d9d9d9",
          "1" = "#fdb863",
          "2" = "#e66101",
          "3" = "#8073ac"
        ),
        drop = FALSE,
        na.value = "grey85"
      ) +
      ggplot2::labs(title = paste0("UMAP: ", variant, " NGT"), x = "UMAP1", y = "UMAP2", color = "NGT") +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      legend_theme
    variant_plots[[variant]] <- add_facets(p)
  }

  p_clono <- ggplot2::ggplot(dfp, ggplot2::aes(UMAP1, UMAP2, color = clonotype_group)) +
    ggplot2::geom_point(alpha = 0.85, size = point_size) +
    ggplot2::scale_color_manual(values = c(
      "Primary clonotype" = "#1b9e77",
      "Other clonotype" = "#7570b3",
      "No clonotype" = "#bdbdbd"
    ), drop = FALSE) +
    ggplot2::labs(title = clonotype_title, x = "UMAP1", y = "UMAP2", color = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      legend_theme
  p_clono <- add_facets(p_clono)

  make_marker_cell_type_plot <- function(col_name, title) {
    if (!(col_name %in% colnames(dfp))) return(NULL)
    marker_levels <- unique(as.character(dfp[[col_name]]))
    marker_levels <- marker_levels[!is.na(marker_levels) & nzchar(marker_levels)]
    if (!length(marker_levels)) return(NULL)

    df_plot <- dfp
    preferred_levels <- c(setdiff(sort(marker_levels), "ambiguous"), intersect("ambiguous", marker_levels))
    df_plot[[col_name]] <- factor(as.character(df_plot[[col_name]]), levels = preferred_levels)
    p <- ggplot2::ggplot(df_plot, ggplot2::aes(UMAP1, UMAP2, color = !!rlang::sym(col_name))) +
      ggplot2::geom_point(alpha = 0.85, size = point_size) +
      ggplot2::scale_color_hue(na.value = "grey80") +
      ggplot2::labs(title = title, x = "UMAP1", y = "UMAP2", color = NULL) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
      legend_theme
    add_facets(p)
  }

  p_marker_cell_type <- make_marker_cell_type_plot(
    "marker_cell_type",
    "UMAP: Marker cell type (cluster)"
  )
  p_marker_cell_type_per_cell <- make_marker_cell_type_plot(
    "marker_cell_type_per_cell",
    "UMAP: Marker cell type (per cell)"
  )

  plots <- list(
    umap_clusters = p_clusters,
    umap_seeds = p_seed,
    marker_plots = marker_plots,
    variant_plots = variant_plots,
    umap_marker_cell_type = p_marker_cell_type,
    umap_marker_cell_type_per_cell = p_marker_cell_type_per_cell,
    umap_clonotype = p_clono
  )
  for (m in markers) {
    plots[[.marker_plot_name(m)]] <- marker_plots[[m]]
  }
  for (variant in variant_queries) {
    plots[[.variant_plot_name(variant)]] <- variant_plots[[variant]]
  }

  if (isTRUE(include_final)) {
    label_col <- NULL
    if ("cell_classification" %in% colnames(dfp)) {
      label_col <- "cell_classification"
    } else if ("final_label" %in% colnames(dfp)) {
      label_col <- "final_label"
    }
    if (!is.null(label_col)) {
      dfp$label_to_plot <- factor(dfp[[label_col]], levels = c("tumor","reference","ambiguous"))
      p_final <- ggplot2::ggplot(dfp, ggplot2::aes(UMAP1, UMAP2, color = label_to_plot)) +
        ggplot2::geom_point(alpha = 0.85, size = point_size) +
        ggplot2::scale_color_manual(values = c(
          "tumor" = "#b2182b",
          "reference" = "#2166ac",
          "ambiguous" = "grey70"
        ), drop = FALSE) +
        ggplot2::labs(title = "UMAP: Cell classification", x = "UMAP1", y = "UMAP2", color = NULL) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")) +
        legend_theme
      plots$umap_final_label <- add_facets(p_final)
    }
  }

  plots
}

#' @title Save UMAP panel plot
#'
#' @description
#' Save UMAP panel plot
#'
#' @param plots list; ggplot objects from `.make_umap_plots()`.
#' @param cfg list; configuration list (for default sizes).
#' @param path character(1); output file path.
#' @param include_final logical(1); include final label panel if present.
#' @param panel_annotation character(1) or NULL; optional annotation for the panel.
#' @param width numeric(1) or NULL; width in inches.
#' @param height numeric(1) or NULL; height in inches.
#' @param dpi integer(1); plot DPI.
#' @return character(1) path to the saved panel.
#' @keywords internal
.save_umap_panel <- function(plots, cfg, path, include_final = FALSE, panel_annotation = NULL, width = NULL, height = NULL, dpi = 300) {
  if (is.null(plots) || !length(plots)) return(NULL)
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    warning("patchwork not available; panel plot not saved.", call. = FALSE)
    return(NULL)
  }
  if (!is.character(path) || length(path) != 1L || !isTRUE(nzchar(path))) return(NULL)
  panel_plots <- list(plots$umap_clusters)
  if (!is.null(plots$umap_seeds)) {
    panel_plots <- c(panel_plots, list(plots$umap_seeds))
  }
  marker_panels <- plots$marker_plots
  if (is.null(marker_panels) || !length(marker_panels)) {
    marker_panels <- list(
      plots$umap_cd38,
      plots$umap_cd138,
      plots$umap_cd3,
      plots$umap_cd7
    )
  }
  panel_plots <- c(panel_plots, unname(marker_panels))
  variant_panels <- plots$variant_plots
  if (!is.null(variant_panels) && length(variant_panels)) {
    panel_plots <- c(panel_plots, unname(variant_panels))
  }
  if (!is.null(plots$umap_marker_cell_type)) {
    panel_plots <- c(panel_plots, list(plots$umap_marker_cell_type))
  }
  if (!is.null(plots$umap_marker_cell_type_per_cell)) {
    panel_plots <- c(panel_plots, list(plots$umap_marker_cell_type_per_cell))
  }
  if (!is.null(plots$umap_clonotype)) {
    panel_plots <- c(panel_plots, list(plots$umap_clonotype))
  }
  if (!is.null(plots$umap_clonotype_heavy)) panel_plots <- c(panel_plots, list(plots$umap_clonotype_heavy))
  if (!is.null(plots$umap_clonotype_light)) panel_plots <- c(panel_plots, list(plots$umap_clonotype_light))
  if (isTRUE(include_final) && !is.null(plots$umap_final_label)) {
    panel_plots <- c(panel_plots, list(plots$umap_final_label))
  }
  panel_plots <- lapply(panel_plots, function(p) if (is.null(p)) patchwork::plot_spacer() else p)
  ncol <- 3
  nrow <- ceiling(length(panel_plots) / ncol)
  p_panel <- patchwork::wrap_plots(panel_plots, ncol = ncol)
  if (!is.null(panel_annotation) && nzchar(panel_annotation)) {
    p_panel <- p_panel + patchwork::plot_annotation(
      subtitle = panel_annotation,
      theme = ggplot2::theme(plot.subtitle = ggplot2::element_text(face = "bold", hjust = 0.5))
    )
  }
  if (is.null(width)) width <- (cfg$qc_plot_width %||% 7) * ncol
  if (is.null(height)) height <- (cfg$qc_plot_height %||% 5) * nrow
  max_width <- cfg$umap_panel_max_width %||% 10
  max_height <- cfg$umap_panel_max_height %||% 6
  dims <- .cap_plot_dims(width, height, max_width = max_width, max_height = max_height)
  ggplot2::ggsave(path, p_panel, width = dims$width, height = dims$height, dpi = dpi)
  path
}

## ===========================
## Build features + seeds
## ===========================
#' @title Build per-cell features and seed labels
#'
#' @description
#'
#' Extract clonotype and marker features and define initial tumor/reference seeds.
#'
#' @param sce SingleCellExperiment; must include colData sample identifiers and
#'   optionally clonotype columns or a VDJ altExp. Protein markers are read from
#'   Protein altExp or colData.
#' @param cfg list; configuration list.
#' @return data.frame with per-cell features and seed labels.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = matrix(0, 1, 2)),
#'     colData = S4Vectors::DataFrame(
#'       sample = c("S1", "S1"),
#'       PPID = c("P1", "P1"),
#'       clonotype = c("cl1", NA),
#'       row.names = c("cell1", "cell2")
#'     )
#'   )
#'   cfg <- default_cell_classification_config()
#'   build_features_and_seeds(sce, cfg)
#' }
#' @export
build_features_and_seeds <- function(sce, cfg = default_cell_classification_config()) {
  .validate_sce(sce, "build_features_and_seeds")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  meta    <- as.data.frame(SummarizedExperiment::colData(sce))
  patient_col <- .resolve_colname(meta, cfg$patient_col, error_if_missing = FALSE)
  sample_col <- .resolve_colname(meta, cfg$sample_col, error_if_missing = FALSE)
  if (is.null(sample_col)) stop("Missing sample column in colData.")
  if (is.null(patient_col)) {
    patient_col <- sample_col
    warning("patient_col not found; using sample column as patient identifier.", call. = FALSE)
  }
  patient <- as.character(meta[[patient_col]])
  sample  <- as.character(meta[[sample_col]])
  if (anyNA(sample)) stop("Missing sample values in colData.")

  # VDJ clonotype strings
  vdj_cols <- .resolve_vdj_col_candidates(cfg)
  clones <- coerce_vec_from_meta(meta, vdj_cols)
  clones <- suppressWarnings(as.character(clones))
  clones[is_missing_str(clones)] <- NA_character_
  clones <- .collapse_clonotype_key(clones, cfg$clonotype_seed_key %||% "VDJ")

  seed_method_raw <- cfg$seed_method %||% "vdj"
  seed_method <- tolower(gsub("[ _-]+", "", as.character(seed_method_raw)))
  if (seed_method %in% c("vdj","clonotype","vdjonly")) seed_method <- "vdj"
  if (seed_method %in% c("protein","marker","markers","adt")) seed_method <- "protein"
  if (seed_method %in% c("variant","variants","mutation","mutations","ngt")) seed_method <- "variant"
  if (!seed_method %in% c("vdj","protein","variant")) {
    stop("seed_method must be 'vdj', 'protein', or 'variant'.", call. = FALSE)
  }

  protein_seed_markers <- .resolve_protein_seed_markers(cfg)
  seed_variants <- .resolve_seed_variants(cfg)
  low_ref_markers <- protein_seed_markers$low_ref_markers
  high_tumor_markers <- protein_seed_markers$high_tumor_markers
  high_ref_markers <- protein_seed_markers$high_ref_markers
  marker_class_seed_mode <- identical(seed_method, "protein") && .use_marker_class_protein_seeding(cfg)
  if (identical(seed_method, "protein")) {
    has_legacy_seed_markers <- any(c(
      length(low_ref_markers),
      length(high_tumor_markers),
      length(high_ref_markers)
    ) > 0)
    if (!marker_class_seed_mode && !has_legacy_seed_markers) {
      stop(
        "seed_method='protein' requires either cell_type_markers with tumor_marker_classes/reference_marker_classes, or explicit high_tumor_exprs/high_ref_exprs/low_ref_exprs. The implicit CD138 fallback is no longer used.",
        call. = FALSE
      )
    }
  } else if (identical(seed_method, "variant") && !length(seed_variants %||% character(0))) {
    stop("seed_method='variant' requires seed_variants.", call. = FALSE)
  }

  # Protein marker vectors (ADT or colData)
  low_ref_expr <- if (length(low_ref_markers)) {
    get_marker_vector(sce, cfg, sample, low_ref_markers)
  } else {
    rep(NA_real_, ncol(sce))
  }
  high_tumor_expr <- if (length(high_tumor_markers)) {
    get_marker_vector(sce, cfg, sample, high_tumor_markers)
  } else {
    rep(NA_real_, ncol(sce))
  }
  high_ref_expr <- if (length(high_ref_markers)) {
    get_marker_vector(sce, cfg, sample, high_ref_markers)
  } else {
    rep(NA_real_, ncol(sce))
  }

  tumor_seed <- logical(ncol(sce))
  ref_seed <- logical(ncol(sce))
  if (seed_method == "vdj") {
    ref_mode <- .resolve_vdj_reference_seed_mode(cfg$vdj_reference_seed_mode %||% "no_clonotype")
    # Tumor seeds = cells in single most frequent clonotype per sample
    # If multiple top ties, this picks the first after table() ordering
    for (smp in unique(sample)) {
      idx <- which(sample == smp)
      cl_raw <- clones[idx]
      cl_missing <- is_missing_str(cl_raw)
      cl_non_missing <- cl_raw[!cl_missing]
      top <- NA_character_
      if (length(cl_non_missing)) {
        top <- names(sort(table(cl_non_missing), decreasing = TRUE))[1]
        tumor_seed[idx] <- !cl_missing & (cl_raw == top)
      }

      if (identical(ref_mode, "no_clonotype")) {
        ref_seed[idx] <- cl_missing
      } else if (identical(ref_mode, "other_clonotype")) {
        ref_seed[idx] <- !cl_missing & !is.na(top) & (cl_raw != top)
      } else {
        ref_seed[idx] <- cl_missing | (!cl_missing & !is.na(top) & (cl_raw != top))
      }
    }
  } else if (seed_method == "protein") {
    if (isTRUE(marker_class_seed_mode)) {
      tumor_classes <- .normalize_marker_class_names(cfg$tumor_marker_classes)
      reference_classes <- .normalize_marker_class_names(cfg$reference_marker_classes)
      overlap <- intersect(tumor_classes %||% character(0), reference_classes %||% character(0))
      if (length(overlap)) {
        stop("tumor_marker_classes and reference_marker_classes must be disjoint.", call. = FALSE)
      }
      marker_seed_ann <- .annotate_marker_cell_types(
        sce,
        data.frame(cell = colnames(sce), sample = sample, stringsAsFactors = FALSE),
        cfg
      )
      marker_label <- as.character(marker_seed_ann$per_cell$marker_cell_type)
      tumor_seed <- marker_label %in% (tumor_classes %||% character(0))
      ref_seed <- marker_label %in% (reference_classes %||% character(0))
    } else {
      # Protein-based seeding using explicit legacy seed markers
      high_q <- cfg$high_tumor_quantile %||% 0.90
      low_q <- cfg$low_ref_quantile %||% 0.50
      high_q <- min(max(as.numeric(high_q), 0), 1)
      low_q <- min(max(as.numeric(low_q), 0), 1)

      for (smp in unique(sample)) {
        idx <- which(sample == smp)
        if (length(idx) < 1) next

        v_tumor <- high_tumor_expr[idx]
        if (any(is.finite(v_tumor))) {
          thr_t <- stats::quantile(v_tumor, probs = high_q, na.rm = TRUE, type = 7)
          tumor_seed[idx] <- is.finite(v_tumor) & (v_tumor >= thr_t)
        }

        v_ref_hi <- high_ref_expr[idx]
        if (any(is.finite(v_ref_hi))) {
          thr_r <- stats::quantile(v_ref_hi, probs = high_q, na.rm = TRUE, type = 7)
          ref_seed[idx] <- is.finite(v_ref_hi) & (v_ref_hi >= thr_r)
        } else {
          v_ref_lo <- low_ref_expr[idx]
          if (any(is.finite(v_ref_lo))) {
            thr_r <- stats::quantile(v_ref_lo, probs = low_q, na.rm = TRUE, type = 7)
            ref_seed[idx] <- is.finite(v_ref_lo) & (v_ref_lo <= thr_r)
          }
        }
      }
    }
  } else {
    variant_states <- .compute_variant_ngt_vectors(sce, cfg, seed_variants)
    variant_mat <- do.call(cbind, lapply(variant_states, as.numeric))
    if (is.null(dim(variant_mat))) {
      variant_mat <- matrix(variant_mat, ncol = length(variant_states))
    }
    if (nrow(variant_mat) != ncol(sce)) {
      variant_mat <- matrix(variant_mat, nrow = ncol(sce), byrow = FALSE)
    }
    tumor_seed <- rowSums((variant_mat == 1) | (variant_mat == 2), na.rm = TRUE) > 0
    ref_seed <- rowSums(variant_mat == 0, na.rm = TRUE) == ncol(variant_mat)
  }

  # Resolve overlaps (tumor wins)
  ref_seed[tumor_seed] <- FALSE

  # Initial per-cell label (tumor seeds only at this stage)
  init_label <- ifelse(tumor_seed, "tumor", ifelse(ref_seed, "reference", "ambiguous"))

  data.frame(
    cell     = colnames(sce),
    patient  = patient,
    sample   = sample,
    clonotype= clones,
    low_ref_expr = low_ref_expr,
    high_tumor_expr = high_tumor_expr,
    tumor_seed = tumor_seed,
    ref_seed   = ref_seed,
    init_label = init_label,
    stringsAsFactors = FALSE
  )
}

## ===========================
## VAF embedding (PCA on filtered VAF)
## ===========================
#' @title Compute PCA embedding from VAF
#'
#' @description
#'
#' Perform PCA on filtered VAF matrix for selected cells.
#'
#' @param sce SingleCellExperiment; must contain VAF assay (and optionally DP).
#' @param cells integer or character vector; cells to include.
#' @param cfg list; configuration list with thresholds.
#' @return numeric matrix of PC scores (cells x components), or NULL.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE)) {
#'   vaf <- matrix(runif(20), nrow = 4)
#'   dp <- matrix(10, nrow = 4, ncol = 5)
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp))
#'   vaf_pca_embedding(sce, cells = seq_len(ncol(sce)))
#' }
#' @export
vaf_pca_embedding <- function(sce, cells, cfg = default_cell_classification_config()) {
  .validate_sce(sce, "vaf_pca_embedding")
  if (is.null(cells) || !length(cells)) return(NULL)
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  vaf_name <- .resolve_assay_name(sce, cfg$vaf_assay %||% c("VAF", "vaf"), error_if_missing = FALSE)
  if (is.null(vaf_name)) return(NULL)
  V <- as_matrix(SummarizedExperiment::assay(sce, vaf_name))[, cells, drop = FALSE]
  dp_name <- .resolve_assay_name(sce, cfg$dp_assay %||% c("DP", "dp"), error_if_missing = FALSE)
  DP <- if (!is.null(dp_name)) as_matrix(SummarizedExperiment::assay(sce, dp_name))[, cells, drop = FALSE] else NULL

  # treat entries below thresholds as 0 (absent)
  if (!is.null(DP)) V[(V < cfg$vaf_threshold) | (DP < cfg$dp_threshold)] <- 0 else V[V < cfg$vaf_threshold] <- 0
  if (!nrow(V) || !ncol(V)) return(NULL)

  present <- rowSums(V > 0, na.rm = TRUE)
  keep    <- which(present >= cfg$cluster_min_features)
  if (!length(keep)) keep <- which(present > 0)
  if (!length(keep)) return(NULL)
  V <- V[keep, , drop = FALSE]

  if (nrow(V) > cfg$cluster_max_features) {
    vars <- matrixStats::rowVars(V, na.rm = TRUE)
    ord  <- order(vars, decreasing = TRUE)
    V <- V[ord[seq_len(cfg$cluster_max_features)], , drop = FALSE]
  }

  X <- t(V); X[!is.finite(X)] <- 0
  if (ncol(X) <= 1) return(cbind(X[,1], 0))
  pc <- tryCatch(stats::prcomp(scale(X), center = FALSE, scale. = FALSE), error = function(e) NULL)
  if (is.null(pc) || is.null(pc$x)) return(NULL)
  pc$x[, seq_len(min(10, ncol(pc$x))), drop = FALSE]
}

## ===========================
## Protein embedding (UMAP on Protein altExp)
## ===========================
#' @title Build protein feature matrix for embeddings
#'
#' @description
#' Extract a cells x markers matrix from the Protein altExp, with optional
#' variance-based feature capping and scaling.
#'
#' @param sce SingleCellExperiment.
#' @param cells integer indices for cells.
#' @param cfg list; configuration list.
#' @param assay_candidates character vector or NULL; assays to try.
#' @param scale_features logical(1); z-score markers.
#' @return numeric matrix (cells x markers).
#' @keywords internal
.protein_matrix_for_embedding <- function(
  sce,
  cells,
  cfg,
  assay_candidates = NULL,
  scale_features = TRUE
) {
  .validate_sce(sce, ".protein_matrix_for_embedding")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  if (is.null(cells) || !length(cells)) stop("cells is empty.", call. = FALSE)
  .validate_logical_scalar(scale_features, "scale_features")
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "matrixStats"), attach = FALSE)

  if (is.character(cells)) {
    idx <- match(cells, colnames(sce))
    if (anyNA(idx)) stop("cells not found in colnames(sce).", call. = FALSE)
    cells <- idx
  }
  cells <- as.integer(cells)

  prot_name <- cfg$protein_altExp %||% "Protein"
  prot <- tryCatch(SingleCellExperiment::altExp(sce, prot_name), error = function(e) NULL)
  if (is.null(prot)) stop("Protein altExp not found: ", prot_name, call. = FALSE)

  if (is.null(assay_candidates) || !length(assay_candidates)) {
    assay_candidates <- cfg$protein_assay %||% c("dsb", "clr", "logcounts", "counts", "Protein")
  }
  assay_candidates <- as.character(assay_candidates)

  assay_use <- .pick_assay(prot, candidates = assay_candidates)
  mat <- SummarizedExperiment::assay(prot, assay_use)

  # markers x cells -> cells x markers
  X <- t(as.matrix(mat[, cells, drop = FALSE]))
  X[!is.finite(X)] <- 0

  max_feat <- suppressWarnings(as.integer(cfg$protein_max_features %||% NA_integer_))
  if (is.finite(max_feat) && max_feat > 0L && ncol(X) > max_feat) {
    vars <- matrixStats::colVars(X, na.rm = TRUE)
    ord <- order(vars, decreasing = TRUE)
    X <- X[, ord[seq_len(max_feat)], drop = FALSE]
  }

  if (isTRUE(scale_features)) {
    X <- scale(X)
    X[!is.finite(X)] <- 0
  }

  X
}

#' @title Compute per-sample UMAP embedding from Protein altExp
#'
#' @description
#' Compute a 2D UMAP embedding using DSB-normalized Protein assays for a single sample.
#'
#' @param sce SingleCellExperiment.
#' @param cells integer or character vector of cell indices/IDs for one sample.
#' @param cfg list; configuration list.
#' @param assay_candidates character vector or NULL; default uses `cfg$protein_assay`.
#' @param scale_features logical(1); z-score markers before UMAP.
#' @param pca_before_umap logical(1); reduce features with PCA before UMAP.
#' @param pca_components integer(1); number of PCs used when `pca_before_umap = TRUE`.
#' @return numeric matrix (cells x 2) with columns `UMAP1` and `UMAP2`.
#' @keywords internal
.compute_umap_from_protein <- function(
  sce,
  cells,
  cfg,
  assay_candidates = NULL,
  scale_features = TRUE,
  pca_before_umap = FALSE,
  pca_components = 30L
) {
  .validate_sce(sce, ".compute_umap_from_protein")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  if (is.null(cells) || !length(cells)) stop("cells is empty.", call. = FALSE)
  .validate_logical_scalar(scale_features, "scale_features")
  .validate_logical_scalar(pca_before_umap, "pca_before_umap")
  .validate_integer_scalar(pca_components, "pca_components", min = 2L)
  .require_pkgs(c("uwot"), attach = FALSE)

  X <- .protein_matrix_for_embedding(
    sce = sce,
    cells = cells,
    cfg = cfg,
    assay_candidates = assay_candidates,
    scale_features = scale_features
  )

  if (isTRUE(pca_before_umap) && nrow(X) > 2L && ncol(X) > 1L) {
    rank <- max(2L, min(as.integer(pca_components), ncol(X), nrow(X) - 1L))
    pca_res <- tryCatch(
      stats::prcomp(X, center = FALSE, scale. = FALSE, rank. = rank),
      error = function(e) NULL
    )
    if (!is.null(pca_res) && !is.null(pca_res$x)) {
      X <- pca_res$x[, seq_len(rank), drop = FALSE]
    }
  }

  if (!is.null(cfg$seed)) .local_pkg_seed(cfg$seed)

  nn <- cfg$umap_n_neighbors %||% 15L
  min_dist <- cfg$umap_min_dist %||% 0.20
  metric <- cfg$umap_metric %||% "euclidean"

  um <- uwot::umap(
    X,
    n_neighbors = as.integer(nn),
    min_dist = as.numeric(min_dist),
    metric = as.character(metric),
    verbose = FALSE
  )
  um <- as.matrix(um)
  if (ncol(um) < 2) um <- cbind(um, 0)
  colnames(um) <- c("UMAP1", "UMAP2")
  um
}

#' @title Compute per-sample PCA embedding from Protein altExp
#'
#' @description
#' Compute a 2D PCA embedding using Protein assays for a single sample.
#'
#' @param sce SingleCellExperiment.
#' @param cells integer or character vector of cell indices/IDs for one sample.
#' @param cfg list; configuration list.
#' @param assay_candidates character vector or NULL; default uses `cfg$protein_assay`.
#' @param scale_features logical(1); z-score markers before PCA.
#' @return numeric matrix (cells x 2) with columns `UMAP1` and `UMAP2` (PC1/PC2).
#' @keywords internal
.compute_pca_from_protein <- function(
  sce,
  cells,
  cfg,
  assay_candidates = NULL,
  scale_features = TRUE
) {
  .validate_sce(sce, ".compute_pca_from_protein")
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  if (is.null(cells) || !length(cells)) stop("cells is empty.", call. = FALSE)
  .validate_logical_scalar(scale_features, "scale_features")

  X <- .protein_matrix_for_embedding(
    sce = sce,
    cells = cells,
    cfg = cfg,
    assay_candidates = assay_candidates,
    scale_features = scale_features
  )

  if (!nrow(X) || !ncol(X)) return(NULL)
  if (ncol(X) == 1) {
    out <- cbind(X[, 1], 0)
    colnames(out) <- c("UMAP1", "UMAP2")
    return(out)
  }
  pc <- tryCatch(
    stats::prcomp(X, center = FALSE, scale. = FALSE),
    error = function(e) NULL
  )
  if (is.null(pc) || is.null(pc$x)) return(NULL)
  out <- pc$x[, seq_len(min(2, ncol(pc$x))), drop = FALSE]
  if (ncol(out) < 2) out <- cbind(out, 0)
  colnames(out) <- c("UMAP1", "UMAP2")
  out
}

## ===========================
## Cluster & majority labeling
## ===========================
#' @title Cluster cells and assign labels
#'
#' @description
#'
#' Perform clustering per sample and assign tumor/reference labels using seeds.
#'
#' @param sce SingleCellExperiment; must contain VAF assay and required colData.
#' @param feat data.frame; output from `build_features_and_seeds()`.
#' @param cfg list; configuration list.
#' @param write_plots logical(1); write QC plots to `cfg$qc_plot_dir`.
#'   The per-sample embedding panel is additionally gated by
#'   `cfg$qc_embedding_panel` (default FALSE).
#' @param verbose logical(1); whether to emit progress messages.
#' @param umap_coords list or NULL; optional per-sample UMAP coordinates.
#' @param cluster_ids list or NULL; optional per-sample cluster IDs.
#' @return list with `sce`, `per_cell` data.frame, `info` data.frame, and
#'   `plot_paths` (character vector of saved plots).
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' cfg <- default_cell_classification_config()
#' feat <- build_features_and_seeds(sce, cfg)
#' cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
#' table(cl$per_cell$final_label)
#' @export
cluster_and_label <- function(
  sce,
  feat,
  cfg,
  write_plots = TRUE,
  verbose = TRUE,
  umap_coords = NULL,
  cluster_ids = NULL
) {
  .validate_sce(sce, "cluster_and_label")
  if (is.null(feat) || !is.list(feat)) stop("feat must be a list.", call. = FALSE)
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (!is.null(umap_coords) && !is.list(umap_coords)) {
    stop("umap_coords must be a list of matrices/data.frames by sample.", call. = FALSE)
  }
  if (!is.null(cluster_ids) && !is.list(cluster_ids)) {
    stop("cluster_ids must be a list of vectors by sample.", call. = FALSE)
  }
  use_precomputed_umap <- !is.null(umap_coords)
  .local_pkg_seed(cfg$seed %||% 123L)
  vaf_name <- .resolve_assay_name(sce, cfg$vaf_assay %||% c("VAF", "vaf"))

  per_cell <- feat
  per_cell$UMAP1 <- NA_real_
  per_cell$UMAP2 <- NA_real_
  per_cell$seed_label <- as.character(feat$init_label)
  seed_method_raw <- cfg$seed_method %||% "vdj"
  seed_method <- tolower(gsub("[ _-]+", "", as.character(seed_method_raw)))
  if (seed_method %in% c("vdj","clonotype","vdjonly")) seed_method <- "vdj"
  if (seed_method %in% c("protein","marker","markers","adt")) seed_method <- "protein"
  if (seed_method %in% c("variant","variants","mutation","mutations","ngt")) seed_method <- "variant"
  if (!seed_method %in% c("vdj","protein","variant")) {
    stop("seed_method must be 'vdj', 'protein', or 'variant'.", call. = FALSE)
  }
  protein_seed_markers <- .resolve_protein_seed_markers(cfg)
  low_ref_markers <- protein_seed_markers$low_ref_markers
  high_tumor_markers <- protein_seed_markers$high_tumor_markers
  high_ref_markers <- protein_seed_markers$high_ref_markers
  marker_class_seed_mode <- identical(seed_method, "protein") && .use_marker_class_protein_seeding(cfg)
  use_marker_labeling <- identical(seed_method, "protein") && !marker_class_seed_mode
  high_tumor_expr_all <- if (use_marker_labeling && length(high_tumor_markers)) {
    get_marker_vector(sce, cfg, per_cell$sample, high_tumor_markers)
  } else {
    rep(NA_real_, nrow(per_cell))
  }
  high_ref_expr_list <- list()
  if (use_marker_labeling && !is.null(high_ref_markers) && length(high_ref_markers)) {
    high_ref_expr_list <- lapply(high_ref_markers, function(m) get_marker_vector(sce, cfg, per_cell$sample, m))
  }
  high_ref_expr_all <- if (use_marker_labeling && !is.null(high_ref_markers) && length(high_ref_markers)) {
    get_marker_vector(sce, cfg, per_cell$sample, high_ref_markers)
  } else {
    rep(NA_real_, nrow(per_cell))
  }

  zscore_vec <- function(v) {
    v <- as.numeric(v)
    finite <- is.finite(v)
    if (sum(finite) > 1) {
      out <- v
      out[finite] <- as.numeric(scale(v[finite]))
      return(out)
    }
    v
  }

  info <- list()
  per_cell$cluster_id <- NA_integer_
  per_cell$cluster_assignment <- NA_character_
  majority_thr <- cfg$cluster_majority_min %||% cfg$cluster_majority %||% 0.5
  ambiguous_max_frac <- cfg$ambiguous_max_frac %||% 0.75
  .validate_numeric_scalar(ambiguous_max_frac, "ambiguous_max_frac", min = 0, max = 1)
  vdj_sparsity_correction <- isTRUE(cfg$vdj_sparsity_correction)
  vdj_sparsity_tumor_seed_frac_min <- cfg$vdj_sparsity_tumor_seed_frac_min %||% 0.30
  vdj_sparsity_non_seed_frac_min <- cfg$vdj_sparsity_non_seed_frac_min %||% 0.25
  vdj_sparsity_min_seed_total <- cfg$vdj_sparsity_min_seed_total %||% 20L
  vdj_sparsity_min_tumor_seed_n <- cfg$vdj_sparsity_min_tumor_seed_n %||% 10L
  .validate_numeric_scalar(vdj_sparsity_tumor_seed_frac_min, "vdj_sparsity_tumor_seed_frac_min", min = 0, max = 1)
  .validate_numeric_scalar(vdj_sparsity_non_seed_frac_min, "vdj_sparsity_non_seed_frac_min", min = 0, max = 1)
  .validate_integer_scalar(vdj_sparsity_min_seed_total, "vdj_sparsity_min_seed_total", min = 1)
  .validate_integer_scalar(vdj_sparsity_min_tumor_seed_n, "vdj_sparsity_min_tumor_seed_n", min = 1)
  append_cluster_info <- function(st, sample_id, assigned, ref_threshold_used, tumor_cluster_id, ambiguous_override_used, sparsity_correction_used = FALSE) {
    info[[length(info) + 1L]] <<- data.frame(
      sample = sample_id,
      cluster = st$cluster,
      n_cells = st$n_cells,
      n_seed_tumor = st$n_t,
      n_seed_ref = st$n_r,
      n_seed_ambiguous = st$n_amb,
      frac_seed_tumor = st$frac_t,
      frac_seed_ref = st$frac_r,
      frac_seed_ambiguous = st$frac_amb,
      ambiguous_override_used = isTRUE(ambiguous_override_used),
      sparsity_correction_used = isTRUE(sparsity_correction_used),
      assigned = assigned,
      ref_threshold_used = ref_threshold_used,
      tumor_cluster_id = tumor_cluster_id,
      stringsAsFactors = FALSE
    )
  }
  plot_data <- list()

  for (smp in unique(per_cell$sample)) {
    idx <- which(per_cell$sample == smp)
    cells <- per_cell$cell[idx]
    if (length(idx) < 5) next

    coords_umap <- NULL
    if (use_precomputed_umap && !is.null(umap_coords[[smp]])) {
      coords_umap <- umap_coords[[smp]]
      if (!is.matrix(coords_umap)) coords_umap <- as.matrix(coords_umap)
      if (ncol(coords_umap) < 2) coords_umap <- cbind(coords_umap, 0)
      if (nrow(coords_umap) != length(idx)) coords_umap <- NULL
    }

    # Cluster embedding can be PCA or UMAP; plotting always prefers UMAP.
    cluster_embedding <- tolower(cfg$cluster_embedding %||% "umap")
    coords_cluster <- NULL
    if (cluster_embedding == "pca") {
      coords_cluster <- vaf_pca_embedding(sce, cells, cfg)
      if (is.null(coords_cluster) || nrow(coords_cluster) != length(idx)) {
        coords_cluster <- NULL
      }
    }
    if (is.null(coords_cluster)) {
      if (is.null(coords_umap) && !use_precomputed_umap) {
        coords_umap <- compute_umap_from_vaf(sce, cells, cfg, sample_id = smp, verbose = verbose)
        if (!is.null(coords_umap) && !is.matrix(coords_umap)) coords_umap <- as.matrix(coords_umap)
        if (!is.null(coords_umap) && ncol(coords_umap) < 2) coords_umap <- cbind(coords_umap, 0)
      }
      coords_cluster <- coords_umap
    }
    if (is.null(coords_cluster) || nrow(coords_cluster) != length(idx)) next

    cl <- NULL
    if (!is.null(cluster_ids) && !is.null(cluster_ids[[smp]])) {
      cl <- cluster_ids[[smp]]
      if (length(cl) != length(idx)) cl <- NULL
    }
    if (is.null(cl)) {
      cfg_clust <- cfg
      if (isTRUE(cfg$vdj_only_reference)) {
        cfg_clust$cluster_k_values <- 2L
      }
      method_raw <- cfg_clust$cluster_method %||% "hclust"
      method <- tolower(gsub("[ _-]+", "", as.character(method_raw)))
      if (method %in% c("leiden","lieden","liden")) method <- "leiden"
      if (method == "leiden") {
        k <- cfg_clust$leiden_k %||% 30L
        resolution <- cfg_clust$leiden_resolution %||% 0.1
        cl <- cluster_using_leiden(coords_cluster, k = k, resolution = resolution)
      } else {
        cl <- cluster_from_coords(coords_cluster, cfg_clust)
      }
    }
    cl <- as.integer(cl)
    if (all(is.na(cl))) next
    per_cell$cluster_id[idx] <- cl

    clusters_k <- sort(unique(cl))
    stats_list <- vector("list", length(clusters_k))
    names(stats_list) <- clusters_k

    for (i in seq_along(clusters_k)) {
      k <- clusters_k[[i]]
      loc <- which(cl == k)
      n_t <- sum(per_cell$tumor_seed[idx[loc]], na.rm = TRUE)
      n_r <- sum(per_cell$ref_seed[idx[loc]], na.rm = TRUE)
      n_seeds <- n_t + n_r
      n_amb <- length(loc) - n_seeds
      stats_list[[i]] <- list(
        cluster = k,
        loc = loc,
        n_cells = length(loc),
        n_t = n_t,
        n_r = n_r,
        n_amb = n_amb,
        n_seeds = n_seeds,
        frac_t = if (n_seeds > 0) n_t / n_seeds else NA_real_,
        frac_r = if (n_seeds > 0) n_r / n_seeds else NA_real_,
        frac_amb = if (length(loc) > 0) n_amb / length(loc) else NA_real_
      )
    }

    min_seed <- cfg$cluster_min_seed_n %||% 0L
    tumor_cluster_id <- NA_integer_
    if (length(stats_list)) {
      tumor_counts <- vapply(stats_list, function(st) st$n_t, numeric(1))
      if (any(is.finite(tumor_counts)) && max(tumor_counts, na.rm = TRUE) >= min_seed) {
        tumor_cluster_id <- stats_list[[which.max(tumor_counts)]]$cluster
      }
    }

    lab <- rep(NA_character_, length(idx))
    ref_thr <- NA_real_
    if (isTRUE(cfg$vdj_only_reference) &&
        seed_method == "vdj" &&
        !is.na(tumor_cluster_id) &&
        length(clusters_k) == 2) {
      for (st in stats_list) {
        k <- st$cluster
        loc <- st$loc
        force_ambiguous <- is.finite(st$frac_amb) && st$frac_amb > ambiguous_max_frac
        if (force_ambiguous) {
          assign_k <- "ambiguous"
        } else {
          assign_k <- if (k == tumor_cluster_id) "tumor" else "reference"
        }
        lab[loc] <- assign_k
        append_cluster_info(
          st = st,
          sample_id = smp,
          assigned = assign_k,
          ref_threshold_used = NA_real_,
          tumor_cluster_id = tumor_cluster_id,
          ambiguous_override_used = force_ambiguous
        )
      }
    } else {
      if (use_marker_labeling) {
        hi_sd <- cfg$ref_low_expr_hi_sd %||% 1
        low_ref_vals <- per_cell$low_ref_expr[idx]
        high_tumor_vals <- high_tumor_expr_all[idx]
        high_ref_vals <- high_ref_expr_all[idx]
        low_ref_vals <- zscore_vec(low_ref_vals)
        high_tumor_vals <- zscore_vec(high_tumor_vals)
        high_ref_vals <- zscore_vec(high_ref_vals)

        use_high_ref <- any(is.finite(high_ref_vals))
        use_high_tumor <- any(is.finite(high_tumor_vals))
        use_low_ref <- any(is.finite(low_ref_vals))

        med_high_ref <- if (use_high_ref) tapply(high_ref_vals, cl, median, na.rm = TRUE) else NULL
        med_high_tumor <- if (use_high_tumor) tapply(high_tumor_vals, cl, median, na.rm = TRUE) else NULL
        med_low_ref <- if (use_low_ref) tapply(low_ref_vals, cl, median, na.rm = TRUE) else NULL

        if (is.na(tumor_cluster_id)) {
          if (!is.null(med_high_tumor) && any(is.finite(med_high_tumor))) {
            tumor_cluster_id <- suppressWarnings(as.integer(names(med_high_tumor)[which.max(med_high_tumor)]))
          } else if (!is.null(med_high_ref) && any(is.finite(med_high_ref))) {
            tumor_cluster_id <- suppressWarnings(as.integer(names(med_high_ref)[which.min(med_high_ref)]))
          }
        }

        used_marker_label <- FALSE
        if ((use_high_ref || use_high_tumor) && !is.na(tumor_cluster_id)) {
          if (use_high_ref && !is.null(med_high_ref) &&
              is.finite(med_high_ref[as.character(tumor_cluster_id)])) {
            sd_high_ref <- stats::sd(high_ref_vals, na.rm = TRUE)
            delta <- if (is.finite(sd_high_ref) && sd_high_ref > 0) hi_sd * sd_high_ref else 0
            tumor_med <- med_high_ref[as.character(tumor_cluster_id)]
            for (st in stats_list) {
              k <- st$cluster
              loc <- st$loc
              force_ambiguous <- is.finite(st$frac_amb) && st$frac_amb > ambiguous_max_frac
              if (force_ambiguous) {
                assign_k <- "ambiguous"
              } else if (k == tumor_cluster_id) {
                assign_k <- "tumor"
              } else {
                other_med <- med_high_ref[as.character(k)]
                if (is.finite(other_med) && is.finite(tumor_med) && (other_med >= (tumor_med + delta))) {
                  assign_k <- "reference"
                } else {
                  assign_k <- "ambiguous"
                }
              }
              lab[loc] <- assign_k
              append_cluster_info(
                st = st,
                sample_id = smp,
                assigned = assign_k,
                ref_threshold_used = NA_real_,
                tumor_cluster_id = tumor_cluster_id,
                ambiguous_override_used = force_ambiguous
              )
            }
            used_marker_label <- TRUE
          } else if (use_high_tumor && !is.null(med_high_tumor) &&
                     is.finite(med_high_tumor[as.character(tumor_cluster_id)])) {
            sd_high_tumor <- stats::sd(high_tumor_vals, na.rm = TRUE)
            delta <- if (is.finite(sd_high_tumor) && sd_high_tumor > 0) hi_sd * sd_high_tumor else 0
            tumor_med <- med_high_tumor[as.character(tumor_cluster_id)]
            for (st in stats_list) {
              k <- st$cluster
              loc <- st$loc
              force_ambiguous <- is.finite(st$frac_amb) && st$frac_amb > ambiguous_max_frac
              if (force_ambiguous) {
                assign_k <- "ambiguous"
              } else if (k == tumor_cluster_id) {
                assign_k <- "tumor"
              } else {
                other_med <- med_high_tumor[as.character(k)]
                if (is.finite(other_med) && is.finite(tumor_med) && (other_med <= (tumor_med - delta))) {
                  assign_k <- "reference"
                } else {
                  assign_k <- "ambiguous"
                }
              }
              lab[loc] <- assign_k
              append_cluster_info(
                st = st,
                sample_id = smp,
                assigned = assign_k,
                ref_threshold_used = NA_real_,
                tumor_cluster_id = tumor_cluster_id,
                ambiguous_override_used = force_ambiguous
              )
            }
            used_marker_label <- TRUE
          }
        }

        if (!used_marker_label && use_low_ref &&
            !is.na(tumor_cluster_id) &&
            !is.null(med_low_ref) &&
            is.finite(med_low_ref[as.character(tumor_cluster_id)])) {
          sd_low_ref <- stats::sd(low_ref_vals, na.rm = TRUE)
          delta <- if (is.finite(sd_low_ref) && sd_low_ref > 0) hi_sd * sd_low_ref else 0
          tumor_med <- med_low_ref[as.character(tumor_cluster_id)]
          for (st in stats_list) {
            k <- st$cluster
            loc <- st$loc
            force_ambiguous <- is.finite(st$frac_amb) && st$frac_amb > ambiguous_max_frac
            if (force_ambiguous) {
              assign_k <- "ambiguous"
            } else if (k == tumor_cluster_id) {
              assign_k <- "tumor"
            } else {
              other_med <- med_low_ref[as.character(k)]
              if (is.finite(other_med) && is.finite(tumor_med) && (other_med <= (tumor_med + delta))) {
                assign_k <- "reference"
              } else {
                assign_k <- "ambiguous"
              }
            }
            lab[loc] <- assign_k
            append_cluster_info(
              st = st,
              sample_id = smp,
              assigned = assign_k,
              ref_threshold_used = NA_real_,
              tumor_cluster_id = tumor_cluster_id,
              ambiguous_override_used = force_ambiguous
            )
          }
          used_marker_label <- TRUE
        }

        if (!used_marker_label) {
          # fallback to seed-majority labeling if tumor cluster can't be identified
          ref_thr <- majority_thr
          if (!is.na(tumor_cluster_id)) {
            ref_thr <- min(1, cfg$cluster_reference_lower_if_tumor %||% majority_thr)
          }

          for (st in stats_list) {
            k <- st$cluster
            loc <- st$loc
            n_seeds <- st$n_seeds
            frac_t <- st$frac_t
            frac_r <- st$frac_r

            assign_k <- NA_character_
            force_ambiguous <- is.finite(st$frac_amb) && st$frac_amb > ambiguous_max_frac
            if (force_ambiguous) {
              assign_k <- "ambiguous"
            } else if (n_seeds < min_seed) {
              assign_k <- NA_character_
            } else if (n_seeds > 0) {
              if (!is.na(frac_t) && frac_t >= majority_thr) {
                assign_k <- "tumor"
              } else if (!is.na(frac_r) && frac_r >= ref_thr) {
                assign_k <- "reference"
              } else {
                assign_k <- "ambiguous"
              }
            }

            lab[loc] <- assign_k
            append_cluster_info(
              st = st,
              sample_id = smp,
              assigned = assign_k,
              ref_threshold_used = ref_thr,
              tumor_cluster_id = tumor_cluster_id,
              ambiguous_override_used = force_ambiguous
            )
          }
        }
      } else {
        # seed-majority labeling only (no marker-based labeling)
        ref_thr <- majority_thr
        if (!is.na(tumor_cluster_id)) {
          ref_thr <- min(1, cfg$cluster_reference_lower_if_tumor %||% majority_thr)
        }

        for (st in stats_list) {
          k <- st$cluster
          loc <- st$loc
          n_seeds <- st$n_seeds
          frac_t <- st$frac_t
          frac_r <- st$frac_r

          assign_k <- NA_character_
          force_ambiguous <- is.finite(st$frac_amb) && st$frac_amb > ambiguous_max_frac
          if (force_ambiguous) {
            assign_k <- "ambiguous"
          } else if (n_seeds < min_seed) {
            assign_k <- NA_character_
          } else if (n_seeds > 0) {
            if (!is.na(frac_t) && frac_t >= majority_thr) {
              assign_k <- "tumor"
            } else if (!is.na(frac_r) && frac_r >= ref_thr) {
              assign_k <- "reference"
            } else {
              assign_k <- "ambiguous"
            }
          }

          lab[loc] <- assign_k
          append_cluster_info(
            st = st,
            sample_id = smp,
            assigned = assign_k,
            ref_threshold_used = ref_thr,
            tumor_cluster_id = tumor_cluster_id,
            ambiguous_override_used = force_ambiguous
          )
        }
      }
    }

    if (isTRUE(vdj_sparsity_correction) &&
        identical(seed_method, "vdj") &&
        length(stats_list) &&
        !any(lab == "tumor", na.rm = TRUE)) {
      for (st in stats_list) {
        meets_tumor_seed_frac <- is.finite(st$frac_t) && st$frac_t >= vdj_sparsity_tumor_seed_frac_min
        meets_non_seed_frac <- is.finite(st$frac_amb) && st$frac_amb >= vdj_sparsity_non_seed_frac_min
        meets_seed_total <- st$n_seeds >= as.integer(vdj_sparsity_min_seed_total)
        meets_tumor_seed_n <- st$n_t >= as.integer(vdj_sparsity_min_tumor_seed_n)
        if (!all(meets_tumor_seed_frac, meets_non_seed_frac, meets_seed_total, meets_tumor_seed_n)) {
          next
        }
        lab[st$loc] <- "tumor"
        append_cluster_info(
          st = st,
          sample_id = smp,
          assigned = "tumor",
          ref_threshold_used = ref_thr,
          tumor_cluster_id = tumor_cluster_id,
          ambiguous_override_used = FALSE,
          sparsity_correction_used = TRUE
        )
      }
    }


    # --- optional: enforce two labels if only one cluster got labeled ---
    if (isTRUE(cfg$enforce_two_clusters)) {
      cl_levels <- sort(unique(cl))
      labs_by_k <- tapply(lab, cl, function(v) unique(na.omit(v)))
      got <- unlist(labs_by_k)
      if (length(cl_levels) == 2 && length(got) == 1 && got %in% c("tumor","reference")) {
        other_k <- as.integer(names(labs_by_k))[lengths(labs_by_k) == 0]
        lab[cl == other_k] <- if (got == "tumor") "reference" else "tumor"
        info[[length(info)+1]] <- data.frame(
          sample = smp, cluster = other_k, n_cells = sum(cl == other_k),
          n_seed_tumor = NA, n_seed_ref = NA, n_seed_ambiguous = NA,
          frac_seed_tumor = NA, frac_seed_ref = NA, frac_seed_ambiguous = NA,
          ambiguous_override_used = FALSE,
          sparsity_correction_used = FALSE,
          assigned = lab[which(cl == other_k)[1]],
          ref_threshold_used = ref_thr,
          tumor_cluster_id = tumor_cluster_id,
          stringsAsFactors = FALSE
        )
      }
    }

    lab <- .veto_impure_reference_clusters(
      lab = lab, cl = cl, sce = sce, cells = cells, clones = as.character(per_cell$clonotype[idx]),
      sample_id = smp, cfg = cfg, verbose = verbose,
      tumor_seed = per_cell$tumor_seed[idx]
    )

    per_cell$cluster_assignment[idx] <- lab
    per_cell$ref_seed[idx] <- lab == "reference"
    per_cell$seed_label[idx] <- ifelse(per_cell$tumor_seed[idx], "tumor",
                                       ifelse(per_cell$ref_seed[idx], "reference", "ambiguous"))

    # capture embedding for plotting (prefer UMAP, fallback to PCA)
    coords_plot <- coords_umap
    if (is.null(coords_plot) && !use_precomputed_umap) {
      coords_plot <- compute_umap_from_vaf(sce, cells, cfg, sample_id = smp, verbose = verbose)
    }
    if (is.null(coords_plot) || nrow(coords_plot) != length(idx)) {
      coords_plot <- coords_cluster
    }
    if (is.null(coords_plot) || nrow(coords_plot) != length(idx)) next
    if (!is.matrix(coords_plot)) coords_plot <- as.matrix(coords_plot)
    if (ncol(coords_plot) < 2) coords_plot <- cbind(coords_plot, 0)
    dim1 <- coords_plot[, 1]
    dim2 <- coords_plot[, 2]
    plot_data[[smp]] <- data.frame(
      cell = cells,
      sample = smp,
      dim1 = dim1,
      dim2 = dim2,
      cluster_id = factor(cl),
      seed_label = as.character(per_cell$seed_label[idx]),
      tumor_seed = per_cell$tumor_seed[idx],
      ref_seed = per_cell$ref_seed[idx],
      cluster_assignment = factor(lab, levels = c("tumor","reference","ambiguous")),
      tumor_expr = high_tumor_expr_all[idx],
      ref_expr1 = if (length(high_ref_expr_list) >= 1) high_ref_expr_list[[1]][idx] else NA_real_,
      ref_expr2 = if (length(high_ref_expr_list) >= 2) high_ref_expr_list[[2]][idx] else NA_real_,
      clonotype = as.character(per_cell$clonotype[idx]),
      stringsAsFactors = FALSE
    )
    dfp_tmp <- plot_data[[smp]]
    cl_vec <- dfp_tmp$clonotype
    cl_vec[is_missing_str(cl_vec)] <- NA_character_
    top_cl <- NA_character_
    if (any(!is.na(cl_vec))) {
      top_cl <- names(sort(table(cl_vec), decreasing = TRUE))[1]
    }
    dfp_tmp$clonotype_group <- ifelse(
      is.na(cl_vec), "No clonotype",
      ifelse(!is.na(top_cl) & cl_vec == top_cl, "Primary clonotype", "Other clonotype")
    )
    dfp_tmp$clonotype_group <- factor(dfp_tmp$clonotype_group,
                                      levels = c("Primary clonotype", "Other clonotype", "No clonotype"))
    plot_data[[smp]] <- dfp_tmp

    per_cell$UMAP1[idx] <- dim1
    per_cell$UMAP2[idx] <- dim2
  }

  # --- propagate cluster labels to all cells; keep seeds as-is ----
  cluster_assignment_chr <- as.character(per_cell$cluster_assignment)
  cluster_assignment_chr[cluster_assignment_chr %in% c("", "unassigned")] <- NA_character_
  seed_chr <- as.character(per_cell$seed_label)
  seed_chr[seed_chr == ""] <- NA_character_
  final_chr <- cluster_assignment_chr
  need_seed <- is.na(final_chr) | final_chr == ""
  final_chr[need_seed & !is.na(seed_chr)] <- seed_chr[need_seed & !is.na(seed_chr)]
  final_chr[is.na(final_chr) | final_chr == ""] <- "ambiguous"

  per_cell$cluster_assignment <- factor(cluster_assignment_chr,
                                        levels = c("tumor","reference","ambiguous"))
  per_cell$final_label <- factor(final_chr, levels = c("tumor","reference","ambiguous"))

  cluster_label <- rep(NA_character_, nrow(per_cell))
  valid_cluster <- !is.na(per_cell$cluster_id) & !is.na(final_chr) & final_chr != ""
  if (any(valid_cluster)) {
    cluster_label[valid_cluster] <- sprintf("%s_k%02d_%s",
                                            per_cell$sample[valid_cluster],
                                            as.integer(per_cell$cluster_id[valid_cluster]),
                                            final_chr[valid_cluster])
  }
  per_cell$cluster_label <- cluster_label

# ===========================
# QC Output #1: Per-sample embedding panel (Seeds + Assigned labels)
# ===========================
saved_plots <- character(0)
if (isTRUE(write_plots) && length(plot_data) && isTRUE(cfg$qc_embedding_panel)) {
  qc_point_size <- cfg$umap_point_size %||% 1.1
  qc_dir <- cfg$qc_plot_dir
  if (!is.null(qc_dir) && nzchar(qc_dir)) {
    dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
    for (nm in names(plot_data)) {
      dfp <- plot_data[[nm]]
      if (!nrow(dfp)) next
      dfp$cluster_assignment <- factor(dfp$cluster_assignment, levels = c("tumor","reference","ambiguous"))
      dfp$seed_label <- factor(dfp$seed_label, levels = c("tumor","reference","ambiguous"))

      p_seed <- ggplot2::ggplot(dfp) +
        ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = seed_label), alpha = 0.75, size = qc_point_size) +
        ggplot2::labs(title = "Seeds", x = "UMAP1/PCA1", y = "UMAP2/PCA2") +
        ggplot2::coord_fixed() +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

      p_assign <- ggplot2::ggplot(dfp) +
        ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = cluster_assignment), alpha = 0.85, size = qc_point_size) +
        ggplot2::labs(title = "Assigned labels", x = "UMAP1/PCA1", y = "UMAP2/PCA2") +
        ggplot2::coord_fixed() +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

      tumor_label <- if (!is.null(high_tumor_markers) && length(high_tumor_markers)) {
        paste(high_tumor_markers, collapse = ",")
      } else {
        "Tumor marker"
      }
      ref1_label <- if (!is.null(high_ref_markers) && length(high_ref_markers) >= 1) high_ref_markers[[1]] else "Ref marker 1"
      ref2_label <- if (!is.null(high_ref_markers) && length(high_ref_markers) >= 2) high_ref_markers[[2]] else "Ref marker 2"

      p_tumor <- NULL
      if (any(is.finite(dfp$tumor_expr))) {
        p_tumor <- ggplot2::ggplot(dfp) +
          ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = tumor_expr), alpha = 0.85, size = qc_point_size) +
          ggplot2::scale_color_gradient(low = "grey90", high = "#b2182b", na.value = "grey80") +
          ggplot2::labs(title = tumor_label, x = "UMAP1/PCA1", y = "UMAP2/PCA2", color = "expr") +
          ggplot2::coord_fixed() +
          ggplot2::theme_minimal(base_size = 12) +
          ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
      }

      p_ref1 <- NULL
      if (any(is.finite(dfp$ref_expr1))) {
        p_ref1 <- ggplot2::ggplot(dfp) +
          ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = ref_expr1), alpha = 0.85, size = qc_point_size) +
          ggplot2::scale_color_gradient(low = "grey90", high = "#2166ac", na.value = "grey80") +
          ggplot2::labs(title = ref1_label, x = "UMAP1/PCA1", y = "UMAP2/PCA2", color = "expr") +
          ggplot2::coord_fixed() +
          ggplot2::theme_minimal(base_size = 12) +
          ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
      }

      p_ref2 <- NULL
      if (any(is.finite(dfp$ref_expr2))) {
        p_ref2 <- ggplot2::ggplot(dfp) +
          ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = ref_expr2), alpha = 0.85, size = qc_point_size) +
          ggplot2::scale_color_gradient(low = "grey90", high = "#2166ac", na.value = "grey80") +
          ggplot2::labs(title = ref2_label, x = "UMAP1/PCA1", y = "UMAP2/PCA2", color = "expr") +
          ggplot2::coord_fixed() +
          ggplot2::theme_minimal(base_size = 12) +
          ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
      }

      p_clono <- ggplot2::ggplot(dfp) +
        ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = clonotype_group), alpha = 0.85, size = qc_point_size) +
        ggplot2::scale_color_manual(values = c(
          "Primary clonotype" = "#1b9e77",
          "Other clonotype" = "#7570b3",
          "No clonotype" = "#bdbdbd"
        ), drop = FALSE) +
        ggplot2::labs(title = "Clonotype group", x = "UMAP1/PCA1", y = "UMAP2/PCA2", color = NULL) +
        ggplot2::coord_fixed() +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

      panel_plots <- list(p_seed, p_assign, p_tumor, p_ref1, p_ref2, p_clono)
      panel_plots <- lapply(panel_plots, function(p) if (is.null(p)) patchwork::plot_spacer() else p)

      sample_label <- .short_sample_id(nm)
      if (is.na(sample_label) || !nzchar(sample_label)) sample_label <- nm
      assay_tag <- cfg$cluster_assay_tag %||% "vaf"
      assay_tag <- tolower(gsub("[^A-Za-z0-9]+", "", as.character(assay_tag)))
      if (!nzchar(assay_tag)) assay_tag <- "vaf"
      assay_label <- cfg$cluster_assay_label
      if (is.null(assay_label) || !nzchar(assay_label)) {
        assay_label <- if (identical(assay_tag, "protein")) {
          "Protein assay clustering"
        } else if (identical(assay_tag, "vaf")) {
          "VAF assay clustering"
        } else {
          paste0(assay_tag, " assay clustering")
        }
      }

      p_panel <- patchwork::wrap_plots(panel_plots, ncol = 3) +
        patchwork::plot_annotation(
          title = sprintf("%s: Embedding QC (Seeds + Labels)", sample_label),
          subtitle = assay_label,
          theme = ggplot2::theme(plot.subtitle = ggplot2::element_text(face = "bold", hjust = 0.5))
        )

      qc_path <- file.path(
        qc_dir,
        sprintf(
          "qc_embedding_panel_%s_%s.%s",
          .slugify(assay_tag),
          .slugify(sample_label),
          cfg$qc_plot_format %||% "png"
        )
      )
      dims <- .cap_plot_dims(
        (cfg$qc_plot_width %||% 7) * 3,
        (cfg$qc_plot_height %||% 5) * 2
      )
      ggplot2::ggsave(
        qc_path, p_panel,
        width  = dims$width,
        height = dims$height,
        dpi = 300
      )
      saved_plots <- c(saved_plots, qc_path)
    }
  }
}


  list(
    sce = sce,
    per_cell = per_cell,
    info = if (length(info)) dplyr::bind_rows(info) else data.frame(),
    plot_paths = saved_plots
  )
}


## ===========================
## Finalize labels + QC output
## ===========================
#' @title Finalize cell classification labels
#'
#' @description
#'
#' Add labels to colData and generate optional QC plots.
#'
#' @param sce SingleCellExperiment; object to update.
#' @param feat data.frame; output from `build_features_and_seeds()`.
#' @param per_cell data.frame; output from `cluster_and_label()`.
#' @param cl_info data.frame or NULL; cluster diagnostics.
#' @param cl_plot_paths character vector or NULL; paths to cluster plots.
#' @param umap_df data.frame or NULL; exact UMAP coordinates used for cell
#'   classification with columns `cell`, `UMAP1`, and `UMAP2`.
#' @param cfg list; configuration list.
#' @param write_plots logical(1); whether to write QC plots.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce`, `per_cell`, `cluster_log`, `cluster_plots`,
#'   `biology_qc_plot`, and `config`.
#' @keywords internal
.finalize_cell_classification <- function(
  sce,
  feat,
  per_cell,
  cl_info = NULL,
  cl_plot_paths = NULL,
  umap_df = NULL,
  cfg,
  write_plots = TRUE,
  verbose = TRUE
) {
  .validate_sce(sce, ".finalize_cell_classification")
  if (is.null(feat) || !is.list(feat)) stop("feat must be a list.", call. = FALSE)
  if (is.null(per_cell) || !is.data.frame(per_cell)) stop("per_cell must be a data.frame.", call. = FALSE)
  if (!is.list(cfg)) stop("cfg must be a list.", call. = FALSE)
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(verbose, "verbose")

  ord <- match(colnames(sce), per_cell$cell)
  if (anyNA(ord)) stop("Cell ordering mismatch between SCE and per-cell table")

  seed_factor <- factor(per_cell$seed_label[ord], levels = c("tumor","reference","ambiguous"))
  final_factor <- factor(per_cell$final_label[ord], levels = c("tumor","reference","ambiguous"))

  SummarizedExperiment::colData(sce)$seed_label          <- seed_factor
  SummarizedExperiment::colData(sce)$cell_classification <- final_factor
  SummarizedExperiment::colData(sce)$final_label         <- final_factor
  SummarizedExperiment::colData(sce)$cluster_label       <- per_cell$cluster_label[ord]

  if (!is.null(umap_df)) {
    if (!is.data.frame(umap_df)) stop("umap_df must be a data.frame.", call. = FALSE)
    if (all(c("cell", "UMAP1", "UMAP2") %in% colnames(umap_df))) {
      ord_umap <- match(colnames(sce), umap_df$cell)
      if (!anyNA(ord_umap)) {
        umap_store <- data.frame(
          cell = colnames(sce),
          UMAP1 = as.numeric(umap_df$UMAP1[ord_umap]),
          UMAP2 = as.numeric(umap_df$UMAP2[ord_umap]),
          stringsAsFactors = FALSE
        )
        S4Vectors::metadata(sce)$cell_classification_umap <- umap_store
        umap_mat <- as.matrix(umap_store[, c("UMAP1", "UMAP2"), drop = FALSE])
        rownames(umap_mat) <- umap_store$cell
        SingleCellExperiment::reducedDim(sce, "cell_classification_umap") <- umap_mat
        SummarizedExperiment::colData(sce)$cell_classification_umap_1 <- umap_store$UMAP1
        SummarizedExperiment::colData(sce)$cell_classification_umap_2 <- umap_store$UMAP2
      }
    }
  }

  S4Vectors::metadata(sce)$cell_classification_seed_method <- cfg$seed_method %||% NA_character_
  S4Vectors::metadata(sce)$cell_classification_cluster_method <- cfg$cluster_method %||% NA_character_
  S4Vectors::metadata(sce)$cell_classification_assignment_mode <- cfg$assignment_mode %||% NA_character_
  S4Vectors::metadata(sce)$cell_classification_leiden_resolution <- cfg$leiden_resolution %||% NA_real_
  S4Vectors::metadata(sce)$cell_classification_cluster_embedding <- cfg$cluster_embedding %||% NA_character_

  # Flag samples whose reference arm cannot serve as a germline comparator. The somatic
  # caller is a tumour-vs-reference contrast throughout, so zero reference cells, an
  # unseparated embedding or a reference arm carrying the tumour clone all produce
  # silently wrong or empty calls downstream. Warn here, where the labels are made.
  if (!isFALSE(cfg$check_reference_arm)) {
    ref_qc <- tryCatch(
      check_reference_arm(
        sce,
        sample_col = "Sample",
        class_col = "cell_classification",
        umap_df = umap_df,
        warn = TRUE,
        verbose = isTRUE(verbose)
      ),
      error = function(e) {
        .vmsg(verbose, "  [reference arm] check skipped: ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(ref_qc)) S4Vectors::metadata(sce)$reference_arm_qc <- ref_qc
  }

  bio_path <- NULL
  if (isTRUE(write_plots)) {
    qc_dir <- cfg$qc_plot_dir
    if (!is.null(qc_dir) && nzchar(qc_dir)) {
      dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

      # ===========================
      # QC Output #2: Global biology sanity panel (marker + clonotype enrichment)
      # ===========================
      low_ref_markers <- .sanitize_vis_markers(cfg$low_ref_exprs)
      high_tumor_markers <- cfg$high_tumor_exprs
      use_low_ref <- length(low_ref_markers) && any(is.finite(feat$low_ref_expr))
      use_high_tumor <- length(high_tumor_markers) && any(is.finite(feat$high_tumor_expr))
      seed_method_raw <- cfg$seed_method %||% "vdj"
      seed_method_bio <- tolower(gsub("[ _-]+", "", as.character(seed_method_raw)))
      if (seed_method_bio %in% c("vdj", "clonotype", "vdjonly")) seed_method_bio <- "vdj"
      if (seed_method_bio %in% c("protein", "marker", "markers", "adt")) seed_method_bio <- "protein"
      if (seed_method_bio %in% c("variant", "variants", "mutation", "mutations", "ngt")) seed_method_bio <- "variant"
      marker_label <- if (use_low_ref) {
        paste(low_ref_markers, collapse = ",")
      } else if (use_high_tumor) {
        paste(high_tumor_markers, collapse = ",")
      } else {
        "Marker"
      }
      marker_vec <- if (use_low_ref) {
        feat$low_ref_expr[match(colnames(sce), feat$cell)]
      } else if (use_high_tumor) {
        feat$high_tumor_expr[match(colnames(sce), feat$cell)]
      } else {
        rep(NA_real_, ncol(sce))
      }

      sample_vec <- as.character(per_cell$sample[ord])
      df_marker <- data.frame(
        sample = sample_vec,
        cell_classification = as.character(SummarizedExperiment::colData(sce)$cell_classification),
        marker_expr = as.numeric(marker_vec),
        stringsAsFactors = FALSE
      )
      df_marker <- df_marker[is.finite(df_marker$marker_expr), , drop = FALSE]

      p_marker <- NULL
      if (nrow(df_marker)) {
        p_marker <- ggplot2::ggplot(df_marker, ggplot2::aes(x = cell_classification, y = marker_expr)) +
          ggplot2::geom_violin(trim = TRUE, scale = "width") +
          ggplot2::geom_boxplot(width = 0.15, outlier.size = 0.4) +
          ggplot2::facet_wrap(~ sample, scales = "free_y") +
          ggplot2::labs(title = paste(marker_label, "by cell classification"), x = NULL, y = marker_label) +
          ggplot2::theme_minimal(base_size = 12) +
          ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
      } else if (!identical(seed_method_bio, "variant")) {
        warning("No finite marker expression values found for Biology QC plot; skipping marker panel.", call. = FALSE)
      }

      p_clono <- NULL
      vdj_chain <- .resolve_vdj_chain(cfg$vdj_chain %||% "full")
      freq_col <- switch(vdj_chain,
        heavy = "heavy_clonotype_freq",
        light = "light_clonotype_freq",
        "clonotype_freq"
      )
      freq_title <- switch(vdj_chain,
        heavy = "Heavy clonotype enrichment",
        light = "Light clonotype enrichment",
        "Clonotype enrichment"
      )
      if (freq_col %in% colnames(SummarizedExperiment::colData(sce))) {
        df_clono <- data.frame(
          sample = sample_vec,
          cell_classification = as.character(SummarizedExperiment::colData(sce)$cell_classification),
          clonotype_freq = suppressWarnings(as.numeric(SummarizedExperiment::colData(sce)[[freq_col]])),
          stringsAsFactors = FALSE
        )
        df_clono$clono_bucket <- ifelse(
          is.na(df_clono$clonotype_freq), "missing",
          ifelse(df_clono$clonotype_freq == 1, "top1", "non-top")
        )

        p_clono <- ggplot2::ggplot(df_clono, ggplot2::aes(x = cell_classification, fill = clono_bucket)) +
          ggplot2::geom_bar(position = "fill") +
          ggplot2::facet_wrap(~ sample) +
          ggplot2::labs(title = freq_title, x = NULL, y = "Proportion") +
          ggplot2::theme_minimal(base_size = 12) +
          ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
      }

      p_bio <- NULL
      if (!is.null(p_marker) && !is.null(p_clono)) {
        p_bio <- p_marker / p_clono +
          patchwork::plot_annotation(title = "Biology QC (per sample)")
      } else if (!is.null(p_marker)) {
        p_bio <- p_marker + patchwork::plot_annotation(title = "Biology QC (per sample)")
      } else if (!is.null(p_clono)) {
        p_bio <- p_clono + patchwork::plot_annotation(title = "Biology QC (per sample)")
      }

      if (!is.null(p_bio)) {
        bio_path <- file.path(qc_dir, sprintf("qc_biology_panel.%s", cfg$qc_plot_format %||% "png"))
        dims <- .cap_plot_dims(
          (cfg$qc_plot_width %||% 7) * 2,
          (cfg$qc_plot_height %||% 5) * 2
        )
        ggplot2::ggsave(bio_path, p_bio,
               width = dims$width,
               height = dims$height,
               dpi = 300)
      }
    }
  }

  list(
    sce = sce,
    per_cell = per_cell,
    cluster_log = if (is.null(cl_info)) data.frame() else cl_info,
    cluster_plots = if (is.null(cl_plot_paths)) character(0) else cl_plot_paths,
    biology_qc_plot = bio_path,
    config = cfg
  )
}


## ===========================
## Main entry
## ===========================
#' @title Classify cells (simple workflow)
#'
#' @description
#'
#' End-to-end cell classification using VAF-based embeddings and seed labels.
#'
#' @param sce SingleCellExperiment; must contain VAF (and optionally DP) assays.
#' @param cfg list or NULL; configuration overrides.
#' @param write_plots logical(1); whether to write QC plots.
#' @param out_dir character(1) or NULL; output directory for plots.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional configuration overrides.
#' @return list with `sce`, `per_cell`, `cluster_log`, `cluster_plots`,
#'   `biology_qc_plot`, and `config`.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("uwot", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE)) {
#'   vaf <- matrix(runif(20), nrow = 4)
#'   dp <- matrix(10, nrow = 4, ncol = 5)
#'   coldata <- S4Vectors::DataFrame(sample = rep("S1", ncol(vaf)))
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
#'                                                     colData = coldata)
#'   classify_cells_simple(sce, write_plots = FALSE)
#' }
#' @export
classify_cells_simple <- function(sce, cfg = NULL, write_plots = TRUE, out_dir = NULL, verbose = TRUE, ...) {
  .require_pkgs(c("SingleCellExperiment", "Matrix", "dplyr", "stringr", "matrixStats", "ggplot2", "patchwork", "cluster"))
  .require_pkgs(c("uwot"), attach = FALSE)

  .validate_sce(sce, "classify_cells_simple")
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  dot_cfg <- list(...)
  if (is.null(out_dir) && !is.null(dot_cfg$out_dir)) {
    out_dir <- dot_cfg$out_dir
    dot_cfg$out_dir <- NULL
  }
  base_cfg <- default_cell_classification_config(out_dir = out_dir)
  cfg <- .merge_arg_lists(base_cfg, cfg, name = "cfg")
  cfg <- .merge_arg_lists(cfg, dot_cfg, name = "cfg_overrides")
  cfg$assignment_mode <- "automatic"

  sce <- .normalize_sce_cellnames(sce)

  if (isTRUE(cfg$auto_add_vdj)) {
    vdj_cols <- .resolve_vdj_col_candidates(cfg)
    have_vdj_cols <- length(vdj_cols) && any(vdj_cols %in% colnames(SummarizedExperiment::colData(sce)))
    if (!have_vdj_cols && ("VDJ" %in% SingleCellExperiment::altExpNames(sce)) && exists("add_vdj_to_coldata", mode = "function")) {
      .vmsg(verbose, "VDJ clonotype columns missing; deriving clonotypes from VDJ altExp.")
      res_vdj <- tryCatch(add_vdj_to_coldata(sce, verbose = verbose), error = function(e) NULL)
      if (!is.null(res_vdj) && !is.null(res_vdj$sce)) {
        sce <- res_vdj$sce
      } else {
        warning("Failed to derive VDJ clonotypes from altExp; proceeding without VDJ seeds.", call. = FALSE)
      }
    }
  }

  .vmsg(verbose, "Building features and seeds...")
  feat <- build_features_and_seeds(sce, cfg)
  .vmsg(verbose, "Clustering and labeling cells...")
  cl   <- cluster_and_label(sce, feat, cfg, write_plots = write_plots, verbose = verbose)
  per_cell <- cl$per_cell
  .finalize_cell_classification(
    sce = sce,
    feat = feat,
    per_cell = per_cell,
    cl_info = cl$info,
    cl_plot_paths = cl$plot_paths,
    umap_df = cl$umap,
    cfg = cfg,
    write_plots = write_plots,
    verbose = verbose
  )
}

## ===========================
## Visualization-only entry
## ===========================
# Build a single VAF-based UMAP per sample (same settings as inference),
# compute unsupervised clusters, and return ggplot objects without adding
# tumor/reference labels to colData.
#' @title Visualize cell types without labeling
#'
#' @description
#'
#' Compute per-sample UMAPs and clusters and return plotting objects.
#'
#' @param sce SingleCellExperiment; must contain VAF (and optionally DP) assays.
#' @param cfg list or NULL; configuration overrides.
#' @param out_dir character(1) or NULL; output directory for panel plots.
#' @param protein_assay character(1) or NULL; protein assay override.
#' @param protein_normalization character(1) or NULL; `"dsb"` or `"clr"`.
#' @param cluster_assay character(1) or NULL; assay used for embedding/clustering:
#'   `"vaf"` or `"protein"`.
#' @param seed_variants character vector or NULL; optional variant or gene names
#'   used when `cfg$seed_method = "variant"`. Cells with NGT `1` or `2` for any
#'   matched query are tumor seeds; cells with NGT `0` for all matched queries
#'   are reference seeds.
#' @param vis_markers character vector or NULL; markers to show in the UMAP
#'   expression panels. `NULL` uses the default panel.
#' @param variant_overlay character vector or NULL; optional variant or gene
#'   names to overlay on the UMAP using per-cell NGT values `0`, `1`, `2`, and
#'   `3`. If `NULL`, variant overlay panels are skipped.
#' @param include_vdj_plots logical(1); include clonotype/VDJ UMAP panels.
#' @param vdj_chain character(1) or NULL; VDJ chain mode for clonotype-based
#'   seeding/plots: `"full"`, `"heavy"`, or `"light"`. For visualization only,
#'   `"all"` adds chain-specific clonotype UMAPs to `plots` as
#'   `umap_clonotype_full`, `umap_clonotype_heavy`, and `umap_clonotype_light`.
#' @param marker_zscore logical(1); z-score marker expression.
#' @param umap_point_size numeric(1) or NULL; point size for UMAP plots.
#' @param umap_min_dist numeric(1) or NULL; UMAP min_dist override.
#' @param umap_n_neighbors integer(1) or NULL; UMAP neighbors override.
#' @param cluster_min_features integer(1) or NULL; minimum number of cells with a
#'   variant present to keep that variant (VAF-based embeddings).
#' @param cluster_max_features integer(1) or NULL; maximum number of variants to
#'   keep (highest-variance) for VAF-based embeddings.
#' @param cluster_id_map named vector/list or NULL; cluster ID remapping.
#' @param cluster_method character(1) or NULL; clustering method override.
#' @param cluster_k_values integer vector or NULL; k values to evaluate.
#' @param kmeans_nstart integer(1) or NULL; kmeans nstart.
#' @param leiden_k integer(1) or NULL; Leiden k.
#' @param leiden_resolution numeric(1) or NULL; Leiden resolution.
#' @param cluster_embedding character(1) or NULL; "umap" or "pca".
#' @param cluster_assay_label character(1) or NULL; optional subtitle for the
#'   cluster plot (e.g., "VAF assay clustering").
#' @param save_panel logical(1); save a combined panel plot.
#' @param panel_path character(1) or NULL; output panel path.
#' @param panel_width numeric(1) or NULL; panel width.
#' @param panel_height numeric(1) or NULL; panel height.
#' @param panel_dpi integer(1); panel DPI.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional configuration overrides.
#' @return list with `sce`, `umap`, `clusters`, `plots`, and `panel_path`.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE) &&
#'     requireNamespace("uwot", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE)) {
#'   vaf <- matrix(runif(20), nrow = 4)
#'   dp <- matrix(10, nrow = 4, ncol = 5)
#'   coldata <- S4Vectors::DataFrame(sample = rep("S1", ncol(vaf)))
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp),
#'                                                     colData = coldata)
#'   visualize_cell_types(sce, save_panel = FALSE)
#' }
#' @export
visualize_cell_types <- function(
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
) {
  .require_pkgs(c("SingleCellExperiment", "Matrix", "dplyr", "stringr", "matrixStats", "ggplot2", "cluster"))
  .require_pkgs(c("uwot"), attach = FALSE)

  .validate_sce(sce, "visualize_cell_types")
  if (!is.null(vdj_chain)) .validate_character_scalar(vdj_chain, "vdj_chain")
  if (!is.null(cluster_assay)) .validate_character_scalar(cluster_assay, "cluster_assay")
  if (!is.null(seed_variants)) .validate_character_vec(seed_variants, "seed_variants", allow_empty = TRUE, allow_null = TRUE)
  if (!is.null(vis_markers)) .validate_character_vec(vis_markers, "vis_markers", allow_empty = TRUE, allow_null = TRUE)
  if (!is.null(variant_overlay)) .validate_character_vec(variant_overlay, "variant_overlay", allow_empty = TRUE, allow_null = TRUE)
  .validate_logical_scalar(include_vdj_plots, "include_vdj_plots")
  .validate_logical_scalar(marker_zscore, "marker_zscore")
  if (!is.null(umap_point_size)) .validate_numeric_scalar(umap_point_size, "umap_point_size", min = 0)
  .validate_logical_scalar(save_panel, "save_panel")
  if (!is.null(umap_min_dist)) .validate_numeric_scalar(umap_min_dist, "umap_min_dist", min = 0)
  if (!is.null(umap_n_neighbors)) .validate_integer_scalar(umap_n_neighbors, "umap_n_neighbors", min = 2)
  if (!is.null(cluster_min_features)) .validate_integer_scalar(cluster_min_features, "cluster_min_features", min = 1)
  if (!is.null(cluster_max_features)) .validate_integer_scalar(cluster_max_features, "cluster_max_features", min = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  dot_cfg <- list(...)
  if (is.null(out_dir) && !is.null(dot_cfg$out_dir)) {
    out_dir <- dot_cfg$out_dir
    dot_cfg$out_dir <- NULL
  }
  base_cfg <- default_cell_classification_config(out_dir = out_dir)
  cfg <- .merge_arg_lists(base_cfg, cfg, name = "cfg")
  cfg <- .merge_arg_lists(cfg, dot_cfg, name = "cfg_overrides")
  cfg$assignment_mode <- cfg$assignment_mode %||% "automatic"
  vdj_chain_all <- FALSE

  if (is.null(protein_normalization) && !is.null(cfg$protein_normalization)) {
    protein_normalization <- cfg$protein_normalization
  }
  if (!is.null(protein_normalization)) {
    protein_normalization <- match.arg(as.character(protein_normalization), c("dsb", "clr"))
    cfg$protein_assay <- unique(c(protein_normalization, cfg$protein_assay %||% character(0)))
  }
  if (!is.null(protein_assay)) {
    cfg$protein_assay <- as.character(protein_assay)
  }
  cfg$cluster_assay <- .resolve_cluster_assay(cluster_assay %||% cfg$cluster_assay)
  if (!is.null(seed_variants)) {
    cfg$seed_variants <- .resolve_seed_variants(list(seed_variants = seed_variants))
  }
  if (!is.null(vis_markers)) {
    cfg$vis_markers <- .sanitize_vis_markers(vis_markers)
  }
  if (!is.null(variant_overlay)) {
    cfg$variant_overlay <- .resolve_variant_overlay(variant_overlay)
  }
  vdj_chain_effective <- vdj_chain %||% cfg$vdj_chain
  if (!is.null(vdj_chain_effective)) {
    vdj_chain_norm <- tolower(gsub("[ _-]+", "", as.character(vdj_chain_effective[[1]])))
    if (identical(vdj_chain_norm, "all")) {
      vdj_chain_all <- TRUE
      cfg$vdj_chain <- "full"
    } else {
      cfg$vdj_chain <- .resolve_vdj_chain(vdj_chain_effective)
    }
  }
  if (!is.null(umap_point_size)) {
    cfg$umap_point_size <- umap_point_size
  }
  if (!is.null(umap_min_dist)) cfg$umap_min_dist <- umap_min_dist
  if (!is.null(umap_n_neighbors)) cfg$umap_n_neighbors <- umap_n_neighbors
  if (!is.null(cluster_min_features)) cfg$cluster_min_features <- as.integer(cluster_min_features)
  if (!is.null(cluster_max_features)) cfg$cluster_max_features <- as.integer(cluster_max_features)
  if (!is.null(cluster_method)) cfg$cluster_method <- as.character(cluster_method)
  if (!is.null(cluster_k_values)) cfg$cluster_k_values <- cluster_k_values
  if (!is.null(kmeans_nstart)) cfg$kmeans_nstart <- kmeans_nstart
  if (!is.null(leiden_k)) cfg$leiden_k <- leiden_k
  if (!is.null(leiden_resolution)) cfg$leiden_resolution <- leiden_resolution
  if (!is.null(cluster_embedding)) cfg$cluster_embedding <- as.character(cluster_embedding)
  if (is.null(cluster_assay_label) || !nzchar(cluster_assay_label)) {
    cluster_assay_label <- .cluster_assay_label(cfg$cluster_assay)
  }
  cfg$cluster_assay_tag <- .cluster_assay_tag(cfg$cluster_assay)
  cfg$cluster_assay_label <- cluster_assay_label

  sce <- .normalize_sce_cellnames(sce)

  if (isTRUE(cfg$auto_add_vdj)) {
    vdj_cols <- .resolve_vdj_col_candidates(cfg)
    have_vdj_cols <- length(vdj_cols) && any(vdj_cols %in% colnames(SummarizedExperiment::colData(sce)))
    if (!have_vdj_cols && ("VDJ" %in% SingleCellExperiment::altExpNames(sce)) && exists("add_vdj_to_coldata", mode = "function")) {
      .vmsg(verbose, "VDJ clonotype columns missing; deriving clonotypes from VDJ altExp.")
      res_vdj <- tryCatch(add_vdj_to_coldata(sce, verbose = verbose), error = function(e) NULL)
      if (!is.null(res_vdj) && !is.null(res_vdj$sce)) {
        sce <- res_vdj$sce
      } else {
        warning("Failed to derive VDJ clonotypes from altExp; proceeding without VDJ seeds.", call. = FALSE)
      }
    }
  }

  feat <- build_features_and_seeds(sce, cfg)
  .local_pkg_seed(cfg$seed %||% 123L)

  umap_df <- data.frame(
    cell = feat$cell,
    sample = feat$sample,
    UMAP1 = NA_real_,
    UMAP2 = NA_real_,
    stringsAsFactors = FALSE
  )
  clusters <- rep(NA_integer_, nrow(feat))
  names(clusters) <- feat$cell

  for (smp in unique(feat$sample)) {
    idx <- which(feat$sample == smp)
    cells <- feat$cell[idx]
    if (length(idx) < 5) next

    coords_umap <- NULL
    coords_cluster <- NULL
    cluster_embedding <- tolower(cfg$cluster_embedding %||% "umap")
    if (cfg$cluster_assay == "protein") {
      use_pca_before_umap <- isTRUE(cfg$protein_umap_use_pca)
      pca_components <- suppressWarnings(as.integer(cfg$protein_umap_pca_components %||% 30L))
      if (!is.finite(pca_components) || pca_components < 2L) pca_components <- 30L
      coords_umap <- .compute_umap_from_protein(
        sce,
        cells = cells,
        cfg = cfg,
        assay_candidates = cfg$protein_assay,
        scale_features = TRUE,
        pca_before_umap = use_pca_before_umap,
        pca_components = pca_components
      )
      if (is.null(coords_umap) || nrow(coords_umap) != length(idx)) next
      if (!is.matrix(coords_umap)) coords_umap <- as.matrix(coords_umap)
      if (ncol(coords_umap) < 2) coords_umap <- cbind(coords_umap, 0)
      if (cluster_embedding == "pca") {
        coords_cluster <- .compute_pca_from_protein(
          sce,
          cells = cells,
          cfg = cfg,
          assay_candidates = cfg$protein_assay,
          scale_features = TRUE
        )
        if (is.null(coords_cluster) || nrow(coords_cluster) != length(idx)) {
          coords_cluster <- NULL
        }
      }
    } else {
      coords_umap <- compute_umap_from_vaf(sce, cells, cfg, sample_id = smp, verbose = verbose)
      if (is.null(coords_umap) || nrow(coords_umap) != length(idx)) next
      if (!is.matrix(coords_umap)) coords_umap <- as.matrix(coords_umap)
      if (ncol(coords_umap) < 2) coords_umap <- cbind(coords_umap, 0)
      if (cluster_embedding == "pca") {
        coords_cluster <- vaf_pca_embedding(sce, cells, cfg)
        if (is.null(coords_cluster) || nrow(coords_cluster) != length(idx)) {
          coords_cluster <- NULL
        }
      }
    }

    umap_df$UMAP1[idx] <- coords_umap[, 1]
    umap_df$UMAP2[idx] <- coords_umap[, 2]

    if (is.null(coords_cluster)) {
      coords_cluster <- coords_umap
    }
    if (is.null(coords_cluster) || nrow(coords_cluster) != length(idx)) next

    cfg_clust <- cfg
    if (isTRUE(cfg$vdj_only_reference)) {
      cfg_clust$cluster_k_values <- 2L
    }
    method_raw <- cfg_clust$cluster_method %||% "hclust"
    method <- tolower(gsub("[ _-]+", "", as.character(method_raw)))
    if (method %in% c("leiden","lieden","liden")) method <- "leiden"
    if (method == "leiden") {
      k <- cfg_clust$leiden_k %||% 30L
      resolution <- cfg_clust$leiden_resolution %||% 0.1
      cl <- cluster_using_leiden(coords_cluster, k = k, resolution = resolution)
    } else {
      cl <- cluster_from_coords(coords_cluster, cfg_clust)
    }
    clusters[idx] <- as.integer(cl)
  }

  if (!is.null(cluster_id_map)) {
    clusters <- .remap_cluster_ids(clusters, feat$sample, cluster_id_map)
  }

  plot_df <- .build_umap_plot_df(
    sce, cfg,
    umap_coords = umap_df,
    cluster_id = clusters,
    feat = feat,
    marker_zscore = marker_zscore
  )
  point_size <- cfg$umap_point_size %||% 1.1
  plots <- .make_umap_plots(
    plot_df,
    include_final = FALSE,
    cluster_assay_label = cluster_assay_label,
    point_size = point_size
  )
  if (!isTRUE(include_vdj_plots)) {
    plots$umap_clonotype <- NULL
    plots$umap_clonotype_full <- NULL
    plots$umap_clonotype_heavy <- NULL
    plots$umap_clonotype_light <- NULL
  }
  if (isTRUE(vdj_chain_all) && isTRUE(include_vdj_plots)) {
    plots$umap_clonotype_full <- plots$umap_clonotype + ggplot2::labs(title = "UMAP: Primary clonotype (full)")
    plots$umap_clonotype <- plots$umap_clonotype_full

    for (chain_mode in c("heavy", "light")) {
      cfg_chain <- cfg
      cfg_chain$vdj_chain <- chain_mode
      feat_chain <- build_features_and_seeds(sce, cfg_chain)
      plot_df_chain <- .build_umap_plot_df(
        sce, cfg_chain,
        umap_coords = umap_df,
        cluster_id = clusters,
        feat = feat_chain,
        marker_zscore = marker_zscore
      )
      chain_plots <- .make_umap_plots(
        plot_df_chain,
        include_final = FALSE,
        cluster_assay_label = cluster_assay_label,
        point_size = point_size,
        clonotype_title = paste0("UMAP: Primary clonotype (", chain_mode, ")")
      )
      plots[[paste0("umap_clonotype_", chain_mode)]] <- chain_plots$umap_clonotype
    }
  }

  panel_saved <- NULL
  if (isTRUE(save_panel)) {
    if (is.null(panel_path) || !nzchar(panel_path)) {
      panel_path <- paste0("cell_type_vis_umap_", cfg$cluster_assay_tag %||% "vaf", ".png")
    }
    if (!is.null(out_dir) && nzchar(out_dir) && !grepl("[/\\\\]", panel_path)) {
      out_dir <- .ensure_out_dir(out_dir)
      panel_path <- file.path(out_dir, panel_path)
    }
    panel_saved <- .save_umap_panel(
      plots,
      cfg = cfg,
      path = panel_path,
      include_final = FALSE,
      width = panel_width,
      height = panel_height,
      dpi = panel_dpi
    )
  }

  list(
    sce = sce,
    umap = umap_df,
    clusters = clusters,
    plots = plots,
    panel_path = panel_saved
  )
}

## ===========================
## Assignment entry (manual / automatic)
## ===========================
# Apply cluster-level labels (manual) or the existing automatic logic.
# Requires precomputed UMAP coordinates and clusters; does not recompute UMAP.
#' @title Select clusters for manual labeling
#'
#' @description
#' Select clusters for manual labeling
#'
#' @param sel list, character, or numeric; selector for clusters.
#' @param cluster_id integer vector; cluster IDs per cell.
#' @param sample_vec character vector; sample IDs per cell.
#' @param cluster_key character vector or NULL; precomputed keys.
#' @return logical vector indicating selected cells.
#' @keywords internal
.select_clusters_for_label <- function(sel, cluster_id, sample_vec, cluster_key = NULL) {
  if (is.null(sel)) return(rep(FALSE, length(cluster_id)))
  if (is.list(sel) && !is.data.frame(sel)) {
    if (is.null(names(sel))) {
      stop("assignment_spec list entries must be named by sample.", call. = FALSE)
    }
    out <- rep(FALSE, length(cluster_id))
    for (nm in names(sel)) {
      ids <- suppressWarnings(as.integer(sel[[nm]]))
      out <- out | (sample_vec == nm & cluster_id %in% ids)
    }
    return(out)
  }
  if (is.character(sel)) {
    if (is.null(cluster_key)) cluster_key <- .make_cluster_key(sample_vec, cluster_id)
    return(cluster_key %in% sel)
  }
  if (is.numeric(sel) || is.integer(sel)) {
    return(cluster_id %in% suppressWarnings(as.integer(sel)))
  }
  stop("Unsupported cluster selector in assignment_spec.", call. = FALSE)
}

#' @title Resolve manual cluster assignments
#'
#' @description
#' Resolve manual cluster assignments
#'
#' @param assignment_spec list; manual assignment specification.
#' @param cluster_id integer vector; cluster IDs per cell.
#' @param sample_vec character vector; sample IDs per cell.
#' @return character vector of labels ("tumor", "reference", "ambiguous", or NA).
#' @keywords internal
.resolve_manual_assignments <- function(assignment_spec, cluster_id, sample_vec) {
  if (is.null(assignment_spec) || !is.list(assignment_spec)) {
    stop("assignment_spec must be provided as a list for manual assignment.", call. = FALSE)
  }
  cluster_key <- .make_cluster_key(sample_vec, cluster_id)
  tumor_sel <- .select_clusters_for_label(
    assignment_spec$tumor_clusters %||% assignment_spec$tumor,
    cluster_id, sample_vec, cluster_key
  )
  ref_sel <- .select_clusters_for_label(
    assignment_spec$reference_clusters %||% assignment_spec$reference,
    cluster_id, sample_vec, cluster_key
  )
  amb_sel <- .select_clusters_for_label(
    assignment_spec$ambiguous_clusters %||% assignment_spec$ambiguous,
    cluster_id, sample_vec, cluster_key
  )

  if (any(tumor_sel & ref_sel)) stop("Overlapping tumor/reference clusters in assignment_spec.", call. = FALSE)
  if (any(tumor_sel & amb_sel)) stop("Overlapping tumor/ambiguous clusters in assignment_spec.", call. = FALSE)
  if (any(ref_sel & amb_sel)) stop("Overlapping reference/ambiguous clusters in assignment_spec.", call. = FALSE)

  labels <- rep(NA_character_, length(cluster_id))
  labels[tumor_sel] <- "tumor"
  labels[ref_sel] <- "reference"
  labels[amb_sel] <- "ambiguous"
  labels
}

# Assign tumor/reference labels using manual or automatic mode.
# Returns updated sce plus plots (and automatic-mode diagnostics).
#' @title Assign cell types using manual or automatic mode
#'
#' @description
#'
#' Apply cluster-level labels using manual assignment or automatic logic.
#'
#' @param sce SingleCellExperiment; object to label.
#' @param umap_coords matrix/data.frame or list; precomputed UMAP coordinates.
#' @param clusters vector/data.frame or list; precomputed cluster IDs.
#' @param assignment_mode character(1); `"manual"` or `"automatic"`.
#' @param assignment_spec list or NULL; manual assignment specification.
#' @param cfg list or NULL; configuration overrides.
#' @param write_plots logical(1); whether to write QC plots.
#' @param out_dir character(1) or NULL; output directory.
#' @param protein_assay character(1) or NULL; protein assay override.
#' @param protein_normalization character(1) or NULL; `"dsb"` or `"clr"`.
#' @param cluster_assay character(1) or NULL; assay used to derive the supplied
#'   embedding/clusters: `"vaf"` or `"protein"`.
#' @param seed_variants character vector or NULL; optional variant or gene names
#'   used when `cfg$seed_method = "variant"`. Cells with NGT `1` or `2` for any
#'   matched query are tumor seeds; cells with NGT `0` for all matched queries
#'   are reference seeds.
#' @param cell_type_markers named list or NULL; optional marker definitions for
#'   per-cell marker-based typing. Each entry name becomes an output label and
#'   each entry should define `positive` and optional `negative` markers. When
#'   `cfg$seed_method = "protein"` and marker-class mappings are supplied below,
#'   these marker classes are also used for protein seeding.
#' @param tumor_marker_classes character vector or NULL; optional marker-based
#'   cluster classes that should be converted to `final_label = "tumor"`. With
#'   `cfg$seed_method = "protein"`, these classes also define tumor seeds from
#'   the per-cell marker calls.
#' @param reference_marker_classes character vector or NULL; optional
#'   marker-based cluster classes that should be converted to
#'   `final_label = "reference"`. With `cfg$seed_method = "protein"`, these
#'   classes also define reference seeds from the per-cell marker calls.
#' @param vdj_chain character(1) or NULL; VDJ chain mode for clonotype-based
#'   seeding/plots: `"full"`, `"heavy"`, or `"light"`.
#' @param marker_zscore logical(1); z-score marker expression.
#' @param umap_point_size numeric(1) or NULL; point size for UMAP plots.
#' @param cluster_id_map named vector/list or NULL; cluster ID remapping.
#' @param save_panel logical(1); save a combined panel plot.
#' @param panel_path character(1) or NULL; output panel path.
#' @param panel_width numeric(1) or NULL; panel width.
#' @param panel_height numeric(1) or NULL; panel height.
#' @param panel_dpi integer(1); panel DPI.
#' @param cluster_assay_label character(1) or NULL; optional subtitle for the
#'   cluster plot (e.g., "VAF assay clustering").
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional configuration overrides.
#' @return list with `sce`, `per_cell`, `cluster_log`, `cluster_plots`,
#'   `biology_qc_plot`, and `config`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' vis <- visualize_cell_types(sce, write_plots = FALSE, verbose = FALSE)
#' res <- assign_cell_types(sce, vis$umap, vis$clusters,
#'                          assignment_mode = "automatic", write_plots = FALSE,
#'                          save_panel = FALSE, verbose = FALSE)
#' table(res$sce$cell_classification)
#' @export
assign_cell_types <- function(
  sce,
  umap_coords,
  clusters,
  assignment_mode = c("manual", "automatic"),
  assignment_spec = NULL,
  cfg = NULL,
  write_plots = TRUE,
  out_dir = NULL,
  protein_assay = NULL,
  protein_normalization = NULL,
  cluster_assay = NULL,
  seed_variants = NULL,
  cell_type_markers = NULL,
  tumor_marker_classes = NULL,
  reference_marker_classes = NULL,
  marker_zscore = FALSE,
  umap_point_size = NULL,
  cluster_id_map = NULL,
  save_panel = TRUE,
  panel_path = NULL,
  panel_width = NULL,
  panel_height = NULL,
  panel_dpi = 300,
  cluster_assay_label = NULL,
  vdj_chain = NULL,
  verbose = TRUE,
  ...
) {
  .require_pkgs(c("SingleCellExperiment", "Matrix", "dplyr", "stringr", "matrixStats", "ggplot2", "patchwork", "cluster"))
  .require_pkgs(c("uwot"), attach = FALSE)

  .validate_sce(sce, "assign_cell_types")
  if (!is.null(vdj_chain)) .validate_character_scalar(vdj_chain, "vdj_chain")
  if (!is.null(cluster_assay)) .validate_character_scalar(cluster_assay, "cluster_assay")
  if (!is.null(seed_variants)) .validate_character_vec(seed_variants, "seed_variants", allow_empty = TRUE, allow_null = TRUE)
  if (!is.null(tumor_marker_classes)) .validate_character_vec(tumor_marker_classes, "tumor_marker_classes", allow_empty = TRUE, allow_null = TRUE)
  if (!is.null(reference_marker_classes)) .validate_character_vec(reference_marker_classes, "reference_marker_classes", allow_empty = TRUE, allow_null = TRUE)
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(marker_zscore, "marker_zscore")
  if (!is.null(umap_point_size)) .validate_numeric_scalar(umap_point_size, "umap_point_size", min = 0)
  .validate_logical_scalar(save_panel, "save_panel")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  assignment_mode <- match.arg(assignment_mode)
  if (assignment_mode == "manual" && is.null(assignment_spec)) {
    .vmsg(verbose, "Manual rescue assignment requires assignment_spec; falling back to automatic.")
    assignment_mode <- "automatic"
  }

  dot_cfg <- list(...)
  if (is.null(out_dir) && !is.null(dot_cfg$out_dir)) {
    out_dir <- dot_cfg$out_dir
    dot_cfg$out_dir <- NULL
  }
  base_cfg <- default_cell_classification_config(out_dir = out_dir)
  cfg <- .merge_arg_lists(base_cfg, cfg, name = "cfg")
  cfg <- .merge_arg_lists(cfg, dot_cfg, name = "cfg_overrides")

  if (is.null(protein_normalization) && !is.null(cfg$protein_normalization)) {
    protein_normalization <- cfg$protein_normalization
  }
  if (!is.null(protein_normalization)) {
    protein_normalization <- match.arg(as.character(protein_normalization), c("dsb", "clr"))
    cfg$protein_assay <- unique(c(protein_normalization, cfg$protein_assay %||% character(0)))
  }
  if (!is.null(protein_assay)) {
    cfg$protein_assay <- as.character(protein_assay)
  }
  cfg$cluster_assay <- .resolve_cluster_assay(cluster_assay %||% cfg$cluster_assay)
  if (!is.null(seed_variants)) {
    cfg$seed_variants <- .resolve_seed_variants(list(seed_variants = seed_variants))
  }
  if (!is.null(cell_type_markers)) {
    cfg$cell_type_markers <- .normalize_cell_type_markers(cell_type_markers)
  } else if (!is.null(cfg$cell_type_markers)) {
    cfg$cell_type_markers <- .normalize_cell_type_markers(cfg$cell_type_markers)
  }
  if (!is.null(tumor_marker_classes)) {
    cfg$tumor_marker_classes <- .normalize_marker_class_names(tumor_marker_classes)
  } else if (!is.null(cfg$tumor_marker_classes)) {
    cfg$tumor_marker_classes <- .normalize_marker_class_names(cfg$tumor_marker_classes)
  }
  if (!is.null(reference_marker_classes)) {
    cfg$reference_marker_classes <- .normalize_marker_class_names(reference_marker_classes)
  } else if (!is.null(cfg$reference_marker_classes)) {
    cfg$reference_marker_classes <- .normalize_marker_class_names(cfg$reference_marker_classes)
  }
  if (!is.null(vdj_chain)) {
    cfg$vdj_chain <- .resolve_vdj_chain(vdj_chain)
  }
  if (!is.null(umap_point_size)) {
    cfg$umap_point_size <- umap_point_size
  }
  if (is.null(cluster_assay_label) || !nzchar(cluster_assay_label)) {
    cluster_assay_label <- .cluster_assay_label(cfg$cluster_assay)
  }
  cfg$cluster_assay_label <- cluster_assay_label
  cfg$cluster_assay_tag <- .cluster_assay_tag(cfg$cluster_assay)

  sce <- .normalize_sce_cellnames(sce)

  if (isTRUE(cfg$auto_add_vdj)) {
    vdj_cols <- .resolve_vdj_col_candidates(cfg)
    have_vdj_cols <- length(vdj_cols) && any(vdj_cols %in% colnames(SummarizedExperiment::colData(sce)))
    if (!have_vdj_cols && ("VDJ" %in% SingleCellExperiment::altExpNames(sce)) && exists("add_vdj_to_coldata", mode = "function")) {
      .vmsg(verbose, "VDJ clonotype columns missing; deriving clonotypes from VDJ altExp.")
      res_vdj <- tryCatch(add_vdj_to_coldata(sce, verbose = verbose), error = function(e) NULL)
      if (!is.null(res_vdj) && !is.null(res_vdj$sce)) {
        sce <- res_vdj$sce
      } else {
        warning("Failed to derive VDJ clonotypes from altExp; proceeding without VDJ seeds.", call. = FALSE)
      }
    }
  }

  if (is.null(umap_coords)) stop("umap_coords must be provided.", call. = FALSE)
  if (is.null(clusters)) stop("clusters must be provided.", call. = FALSE)

  feat <- build_features_and_seeds(sce, cfg)
  umap_df <- .coerce_umap_coords_df(umap_coords, feat$cell)
  cluster_vec <- .coerce_cluster_ids_vec(clusters, feat$cell)
  if (!is.null(cluster_id_map)) {
    cluster_vec <- .remap_cluster_ids(cluster_vec, feat$sample, cluster_id_map)
  }

  if (assignment_mode == "automatic") {
    umap_list <- .umap_list_from_input(umap_df, feat)
    cluster_list <- .cluster_list_from_input(cluster_vec, feat)
    cl <- cluster_and_label(
      sce, feat, cfg,
      write_plots = write_plots,
      verbose = verbose,
      umap_coords = umap_list,
      cluster_ids = cluster_list
    )
    per_cell <- cl$per_cell
    res <- .finalize_cell_classification(
      sce = sce,
      feat = feat,
      per_cell = per_cell,
      cl_info = cl$info,
      cl_plot_paths = cl$plot_paths,
      umap_df = cl$umap,
      cfg = cfg,
      write_plots = write_plots,
      verbose = verbose
    )
  } else {
    cluster_id <- suppressWarnings(as.integer(cluster_vec[match(feat$cell, names(cluster_vec))]))
    labels <- .resolve_manual_assignments(assignment_spec, cluster_id, feat$sample)

    per_cell <- feat
    per_cell$cluster_id <- cluster_id
    per_cell$seed_label <- ifelse(per_cell$tumor_seed, "tumor",
                                  ifelse(per_cell$ref_seed, "reference", "ambiguous"))
    per_cell$seed_label <- factor(per_cell$seed_label, levels = c("tumor","reference","ambiguous"))

    per_cell$cluster_assignment <- factor(labels, levels = c("tumor","reference","ambiguous"))
    final_label <- labels
    final_label[is.na(final_label) | final_label == ""] <- "ambiguous"
    per_cell$final_label <- factor(final_label, levels = c("tumor","reference","ambiguous"))

    cluster_label <- rep(NA_character_, nrow(per_cell))
    valid_cluster <- !is.na(per_cell$cluster_id) & !is.na(final_label) & final_label != ""
    if (any(valid_cluster)) {
      cluster_label[valid_cluster] <- sprintf("%s_k%02d_%s",
                                              per_cell$sample[valid_cluster],
                                              as.integer(per_cell$cluster_id[valid_cluster]),
                                              final_label[valid_cluster])
    }
    per_cell$cluster_label <- cluster_label

    res <- .finalize_cell_classification(
      sce = sce,
      feat = feat,
      per_cell = per_cell,
      cl_info = data.frame(),
      cl_plot_paths = character(0),
      umap_df = umap_df,
      cfg = cfg,
      write_plots = write_plots,
      verbose = verbose
    )
  }

  marker_ann <- .annotate_marker_cell_types(res$sce, res$per_cell, cfg)
  res$sce <- marker_ann$sce
  res$per_cell <- marker_ann$per_cell
  marker_final <- .apply_marker_class_final_labels(res$sce, res$per_cell, cfg)
  res$sce <- marker_final$sce
  res$per_cell <- marker_final$per_cell

  plot_df <- .build_umap_plot_df(
    sce, cfg,
    umap_coords = umap_df,
    cluster_id = res$per_cell$cluster_id,
    feat = feat,
    marker_zscore = marker_zscore
  )
  plot_df$seed_label <- as.character(res$per_cell$seed_label[match(plot_df$cell, res$per_cell$cell)])
  plot_df$final_label <- as.character(res$per_cell$final_label[match(plot_df$cell, res$per_cell$cell)])
  plot_df$cell_classification <- plot_df$final_label
  if ("marker_cell_type" %in% colnames(res$per_cell)) {
    plot_df$marker_cell_type_per_cell <- as.character(res$per_cell$marker_cell_type[match(plot_df$cell, res$per_cell$cell)])
  }
  if ("marker_cell_type_cluster" %in% colnames(res$per_cell)) {
    plot_df$marker_cell_type <- as.character(res$per_cell$marker_cell_type_cluster[match(plot_df$cell, res$per_cell$cell)])
  } else if ("marker_cell_type" %in% colnames(res$per_cell)) {
    plot_df$marker_cell_type <- as.character(res$per_cell$marker_cell_type[match(plot_df$cell, res$per_cell$cell)])
  }
  res$plots <- .make_umap_plots(
    plot_df,
    include_final = TRUE,
    cluster_assay_label = cluster_assay_label,
    point_size = cfg$umap_point_size %||% 1.1
  )

  if (isTRUE(save_panel)) {
    if (is.null(panel_path) || !nzchar(panel_path)) {
      panel_path <- paste0("cell_type_assign_umap_", cfg$cluster_assay_tag %||% "vaf", ".png")
    }
    if (!is.null(out_dir) && nzchar(out_dir) && !grepl("[/\\\\]", panel_path)) {
      out_dir <- .ensure_out_dir(out_dir)
      panel_path <- file.path(out_dir, panel_path)
    }
    res$panel_path <- .save_umap_panel(
      res$plots,
      cfg = cfg,
      path = panel_path,
      include_final = TRUE,
      width = panel_width,
      height = panel_height,
      dpi = panel_dpi
    )
  }
  res
}

.rescue_build_umap_df <- function(per_cell, umap_coords = NULL) {
  if (!is.data.frame(per_cell) || !all(c("cell", "sample") %in% colnames(per_cell))) {
    stop("per_cell must include cell and sample columns.", call. = FALSE)
  }
  if (all(c("UMAP1", "UMAP2") %in% colnames(per_cell)) &&
      any(is.finite(per_cell$UMAP1) & is.finite(per_cell$UMAP2))) {
    return(data.frame(
      cell = per_cell$cell,
      UMAP1 = per_cell$UMAP1,
      UMAP2 = per_cell$UMAP2,
      stringsAsFactors = FALSE
    ))
  }
  if (is.null(umap_coords)) {
    stop("UMAP1/UMAP2 not found in per_cell; supply umap_coords.", call. = FALSE)
  }
  if (is.list(umap_coords) && !is.data.frame(umap_coords)) {
    out <- data.frame(
      cell = character(0),
      UMAP1 = numeric(0),
      UMAP2 = numeric(0),
      stringsAsFactors = FALSE
    )
    for (smp in unique(as.character(per_cell$sample))) {
      idx <- which(per_cell$sample == smp)
      cells <- per_cell$cell[idx]
      coords <- umap_coords[[smp]]
      if (is.null(coords)) next
      if (is.data.frame(coords)) {
        if ("cell" %in% colnames(coords)) {
          ord <- match(cells, coords$cell)
          if (anyNA(ord)) stop("umap_coords missing cells for sample: ", smp, call. = FALSE)
          coords <- as.matrix(coords[ord, c("UMAP1", "UMAP2"), drop = FALSE])
        } else if (all(c("UMAP1", "UMAP2") %in% colnames(coords)) && nrow(coords) == length(cells)) {
          coords <- as.matrix(coords[, c("UMAP1", "UMAP2"), drop = FALSE])
        } else {
          stop("umap_coords data.frame must include cell/UMAP1/UMAP2.", call. = FALSE)
        }
      } else if (is.matrix(coords)) {
        if (nrow(coords) != length(cells)) {
          stop("umap_coords length mismatch for sample: ", smp, call. = FALSE)
        }
      } else {
        stop("umap_coords list entries must be matrix/data.frame.", call. = FALSE)
      }
      tmp <- data.frame(cell = cells, UMAP1 = coords[, 1], UMAP2 = coords[, 2], stringsAsFactors = FALSE)
      out <- rbind(out, tmp)
    }
    return(out)
  }
  df <- .coerce_umap_coords_df(umap_coords, per_cell$cell)
  data.frame(
    cell = df$cell,
    UMAP1 = df$UMAP1,
    UMAP2 = df$UMAP2,
    stringsAsFactors = FALSE
  )
}

.rescue_score_silhouette_summary <- function(per_cell_df, umap_df) {
  label_vec <- as.character(per_cell_df$final_label)
  names(label_vec) <- per_cell_df$cell
  samples <- unique(as.character(per_cell_df$sample))
  scores <- lapply(samples, function(smp) {
    idx <- which(per_cell_df$sample == smp)
    cells <- per_cell_df$cell[idx]
    ord <- match(cells, umap_df$cell)
    if (anyNA(ord)) {
      stop("UMAP coordinates missing cells for sample: ", smp, call. = FALSE)
    }
    umap_s <- umap_df[ord, , drop = FALSE]
    sil_summary <- .cohort_silhouette_summary(umap_s, label_vec)
    data.frame(
      sample = smp,
      n_cells_total = length(idx),
      n_cells = sil_summary$n_cells,
      n_tumor = sil_summary$n_tumor,
      n_reference = sil_summary$n_reference,
      mean_silhouette = sil_summary$mean_silhouette,
      status = sil_summary$status,
      stringsAsFactors = FALSE
    )
  })
  scores <- do.call(rbind, scores)
  list(scores = scores, umap_df = umap_df)
}

#' @title Rescue visualization for samples with missing silhouette score
#'
#' @description
#' If a sample has NA silhouette and at least `min_cells` total cells, re-embed
#' that sample using DSB-normalized Protein and compute new clusters for
#' visualization. This mirrors `visualize_cell_types()` output but only runs
#' on rescue-eligible samples.
#'
#' @param clustered list; output from `cluster_and_label()` or `assign_cell_types()`
#'   (must include `sce` and `per_cell`).
#' @param cfg list or NULL; classification configuration (same one used originally).
#' @param min_cells integer(1); minimum total cells required to attempt rescue.
#' @param max_cells integer(1) or NULL; maximum total cells allowed for rescue
#'   per sample (samples above this are skipped).
#' @param force_samples character vector or NULL; sample IDs to force into rescue
#'   eligibility even when silhouette is finite. `min_cells`/`max_cells` gates
#'   still apply.
#' @param protein_assay character vector or NULL; Protein assays to try (default
#'   `"dsb"`).
#' @param rescue_use_pca logical(1); apply PCA before UMAP for rescue embedding.
#' @param protein_max_features integer(1) or NULL; maximum number of protein
#'   markers (highest-variance) to keep for protein UMAP.
#' @param umap_n_neighbors integer(1) or NULL; UMAP neighbors override.
#' @param umap_min_dist numeric(1) or NULL; UMAP min_dist override.
#' @param umap_point_size numeric(1) or NULL; point size for UMAP plots.
#' @param filter_low_quality logical(1); drop `low_quality` cells before rescue
#'   embedding/clustering (QC-pass cells only).
#' @param umap_coords list/matrix/data.frame or NULL; existing UMAP coordinates
#'   to score silhouettes when `per_cell` lacks `UMAP1/UMAP2`.
#' @param marker_zscore logical(1); z-score marker expression.
#' @param cluster_id_map named vector/list or NULL; cluster ID remapping.
#' @param cluster_method character(1) or NULL; clustering method override.
#' @param cluster_k_values numeric/integer vector or NULL; k values override.
#' @param kmeans_nstart integer(1) or NULL; kmeans nstart override.
#' @param leiden_k integer(1) or NULL; Leiden k override.
#' @param leiden_resolution numeric(1) or NULL; Leiden resolution override.
#' @param cluster_embedding character(1) or NULL; embedding used for clustering.
#' @param vdj_sparsity_correction logical(1) or NULL; override for VDJ sparsity
#'   correction during rescue assignment.
#' @param vdj_sparsity_tumor_seed_frac_min numeric(1) or NULL; override for
#'   minimum tumor-seed fraction used by VDJ sparsity correction.
#' @param vdj_sparsity_non_seed_frac_min numeric(1) or NULL; override for minimum
#'   non-seed fraction used by VDJ sparsity correction.
#' @param vdj_sparsity_min_seed_total integer(1) or NULL; override for minimum
#'   seeded cells required by VDJ sparsity correction.
#' @param vdj_sparsity_min_tumor_seed_n integer(1) or NULL; override for minimum
#'   tumor-seed count required by VDJ sparsity correction.
#' @param cluster_assay_label character(1) or NULL; subtitle for the cluster plot.
#' @param save_panel logical(1); save a combined panel plot.
#' @param panel_path character(1) or NULL; output panel path.
#' @param panel_width numeric(1) or NULL; panel width.
#' @param panel_height numeric(1) or NULL; panel height.
#' @param panel_dpi integer(1); panel DPI.
#' @param out_dir character(1) or NULL; output directory for panel path resolution.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce`, `umap`, `clusters`, `plots`, `panel_path`,
#'   `silhouette_before`, and `rescued_samples`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' cfg <- default_cell_classification_config()
#' feat <- build_features_and_seeds(sce, cfg)
#' cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
#' vis <- rescue_recluster_visualize(cl, cfg = cfg, min_cells = 50L,
#'                                   force_samples = "TAP-0000",
#'                                   save_panel = FALSE, verbose = FALSE)
#' vis$rescued_samples
#' @export
rescue_recluster_visualize <- function(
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
) {
  if (!is.list(clustered) || is.null(clustered$sce) || is.null(clustered$per_cell)) {
    stop("clustered must include $sce and $per_cell.", call. = FALSE)
  }
  .validate_integer_scalar(min_cells, "min_cells", min = 1)
  if (!is.null(max_cells)) .validate_integer_scalar(max_cells, "max_cells", min = 1)
  if (!is.null(force_samples)) .validate_character_vec(force_samples, "force_samples", allow_empty = TRUE, allow_null = TRUE)
  .validate_logical_scalar(rescue_use_pca, "rescue_use_pca")
  .validate_logical_scalar(marker_zscore, "marker_zscore")
  if (!is.null(umap_point_size)) .validate_numeric_scalar(umap_point_size, "umap_point_size", min = 0)
  if (!is.null(protein_max_features)) .validate_integer_scalar(protein_max_features, "protein_max_features", min = 1)
  if (!is.null(umap_n_neighbors)) .validate_integer_scalar(umap_n_neighbors, "umap_n_neighbors", min = 2)
  if (!is.null(umap_min_dist)) .validate_numeric_scalar(umap_min_dist, "umap_min_dist", min = 0)
  .validate_logical_scalar(filter_low_quality, "filter_low_quality")
  if (!is.null(vdj_sparsity_correction)) .validate_logical_scalar(vdj_sparsity_correction, "vdj_sparsity_correction")
  if (!is.null(vdj_sparsity_tumor_seed_frac_min)) .validate_numeric_scalar(vdj_sparsity_tumor_seed_frac_min, "vdj_sparsity_tumor_seed_frac_min", min = 0, max = 1)
  if (!is.null(vdj_sparsity_non_seed_frac_min)) .validate_numeric_scalar(vdj_sparsity_non_seed_frac_min, "vdj_sparsity_non_seed_frac_min", min = 0, max = 1)
  if (!is.null(vdj_sparsity_min_seed_total)) .validate_integer_scalar(vdj_sparsity_min_seed_total, "vdj_sparsity_min_seed_total", min = 1)
  if (!is.null(vdj_sparsity_min_tumor_seed_n)) .validate_integer_scalar(vdj_sparsity_min_tumor_seed_n, "vdj_sparsity_min_tumor_seed_n", min = 1)
  .validate_logical_scalar(save_panel, "save_panel")
  .validate_logical_scalar(verbose, "verbose")
  if (!is.null(protein_assay)) {
    .validate_character_vec(protein_assay, "protein_assay", allow_empty = TRUE, allow_null = TRUE)
  }
  verbose <- .get_verbose(verbose)

  sce <- clustered$sce
  per_cell <- clustered$per_cell
  if (!is.data.frame(per_cell) || !all(c("cell", "sample", "final_label") %in% colnames(per_cell))) {
    stop("per_cell must include cell, sample, and final_label columns.", call. = FALSE)
  }

  base_cfg <- default_cell_classification_config(out_dir = out_dir)
  cfg_use <- base_cfg
  if (is.list(clustered$config)) cfg_use <- .merge_arg_lists(cfg_use, clustered$config, name = "cfg")
  if (is.list(cfg)) cfg_use <- .merge_arg_lists(cfg_use, cfg, name = "cfg_overrides")
  if (!is.null(umap_point_size)) cfg_use$umap_point_size <- umap_point_size
  if (!is.null(protein_max_features)) cfg_use$protein_max_features <- as.integer(protein_max_features)
  if (!is.null(umap_n_neighbors)) cfg_use$umap_n_neighbors <- as.integer(umap_n_neighbors)
  if (!is.null(umap_min_dist)) cfg_use$umap_min_dist <- as.numeric(umap_min_dist)

  if (!is.null(cluster_method)) cfg_use$cluster_method <- as.character(cluster_method)
  if (!is.null(cluster_k_values)) cfg_use$cluster_k_values <- cluster_k_values
  if (!is.null(kmeans_nstart)) cfg_use$kmeans_nstart <- kmeans_nstart
  if (!is.null(leiden_k)) cfg_use$leiden_k <- leiden_k
  if (!is.null(leiden_resolution)) cfg_use$leiden_resolution <- leiden_resolution
  if (!is.null(cluster_embedding)) cfg_use$cluster_embedding <- as.character(cluster_embedding)
  if (!is.null(vdj_sparsity_correction)) cfg_use$vdj_sparsity_correction <- isTRUE(vdj_sparsity_correction)
  if (!is.null(vdj_sparsity_tumor_seed_frac_min)) cfg_use$vdj_sparsity_tumor_seed_frac_min <- as.numeric(vdj_sparsity_tumor_seed_frac_min)
  if (!is.null(vdj_sparsity_non_seed_frac_min)) cfg_use$vdj_sparsity_non_seed_frac_min <- as.numeric(vdj_sparsity_non_seed_frac_min)
  if (!is.null(vdj_sparsity_min_seed_total)) cfg_use$vdj_sparsity_min_seed_total <- as.integer(vdj_sparsity_min_seed_total)
  if (!is.null(vdj_sparsity_min_tumor_seed_n)) cfg_use$vdj_sparsity_min_tumor_seed_n <- as.integer(vdj_sparsity_min_tumor_seed_n)

  if (!is.null(protein_assay) && length(protein_assay)) {
    cfg_use$protein_assay <- as.character(protein_assay)
  }

  if (is.null(cluster_assay_label) || !nzchar(cluster_assay_label)) {
    cluster_assay_label <- "Protein assay clustering"
  }
  if (is.null(cfg_use$cluster_assay_tag) || !nzchar(cfg_use$cluster_assay_tag) ||
      tolower(cfg_use$cluster_assay_tag) == "vaf") {
    cfg_use$cluster_assay_tag <- "protein"
  }
  if (is.null(cfg_use$cluster_assay_label) || !nzchar(cfg_use$cluster_assay_label) ||
      grepl("vaf", tolower(cfg_use$cluster_assay_label))) {
    cfg_use$cluster_assay_label <- cluster_assay_label
  }

  umap_df_before <- .rescue_build_umap_df(per_cell, umap_coords)
  sil_before <- .rescue_score_silhouette_summary(per_cell, umap_df_before)
  scores <- sil_before$scores

  rescue_samples_auto <- scores$sample[
    is.na(scores$mean_silhouette) & scores$n_cells_total >= as.integer(min_cells)
  ]
  rescue_samples_forced <- character(0)
  if (!is.null(force_samples) && length(force_samples)) {
    force_samples <- unique(as.character(force_samples))
    sample_ids <- as.character(scores$sample)
    missing_forced <- setdiff(force_samples, sample_ids)
    if (length(missing_forced)) {
      warning("force_samples not found in current assignment: ",
              paste(missing_forced, collapse = ", "), call. = FALSE)
    }
    force_samples <- intersect(force_samples, sample_ids)
    if (length(force_samples)) {
      idx_force <- match(force_samples, sample_ids)
      n_force <- scores$n_cells_total[idx_force]
      keep_force <- is.finite(n_force) & n_force >= as.integer(min_cells)
      rescue_samples_forced <- force_samples[keep_force]
      dropped_force <- force_samples[!keep_force]
      if (length(dropped_force)) {
        .vmsg(verbose, "Skipping forced rescue samples below min_cells (", min_cells, "): ",
              paste(dropped_force, collapse = ", "))
      }
    }
  }

  rescue_samples <- unique(c(as.character(rescue_samples_auto), as.character(rescue_samples_forced)))
  if (!is.null(max_cells) && length(rescue_samples)) {
    idx_rescue <- match(rescue_samples, as.character(scores$sample))
    n_rescue <- scores$n_cells_total[idx_rescue]
    too_large <- rescue_samples[is.finite(n_rescue) & n_rescue > as.integer(max_cells)]
    if (length(too_large)) {
      .vmsg(verbose, "Skipping rescue for samples exceeding max_cells (", max_cells, "): ",
            paste(unique(as.character(too_large)), collapse = ", "))
    }
    rescue_samples <- setdiff(rescue_samples, as.character(too_large))
  }
  rescue_samples <- unique(as.character(rescue_samples))

  if (!length(rescue_samples)) {
    .vmsg(verbose, "No samples eligible for rescue reclustering.")
    return(list(
      sce = NULL,
      umap = NULL,
      clusters = NULL,
      plots = list(),
      panel_path = NULL,
      silhouette_before = sil_before,
      rescued_samples = character(0),
      config = cfg_use
    ))
  }

  cells_keep <- per_cell$cell[per_cell$sample %in% rescue_samples]
  cells_keep <- unique(as.character(cells_keep))
  sce_cells <- colnames(sce)
  if (is.null(sce_cells)) stop("sce must have colnames (cell IDs).", call. = FALSE)
  if (isTRUE(filter_low_quality)) {
    cd <- SummarizedExperiment::colData(sce)
    if ("low_quality" %in% colnames(cd)) {
      low_quality <- cd$low_quality
      keep_mask <- is.na(low_quality) | !as.logical(low_quality)
      cells_keep <- intersect(cells_keep, sce_cells[keep_mask])
    } else {
      warning("filter_low_quality=TRUE but low_quality not found in colData; using all cells.", call. = FALSE)
    }
  }
  per_cell_keep <- per_cell[per_cell$cell %in% cells_keep, , drop = FALSE]
  if (!nrow(per_cell_keep)) {
    .vmsg(verbose, "No QC-pass cells available for rescue reclustering.")
    return(list(
      sce = NULL,
      umap = NULL,
      clusters = NULL,
      plots = list(),
      panel_path = NULL,
      silhouette_before = sil_before,
      rescued_samples = character(0),
      config = cfg_use
    ))
  }
  counts <- table(per_cell_keep$sample)
  keep_samples <- names(counts)[counts >= as.integer(min_cells)]
  if (!is.null(max_cells)) {
    keep_samples <- keep_samples[counts[keep_samples] <= as.integer(max_cells)]
  }
  rescue_samples <- intersect(rescue_samples, keep_samples)
  if (!length(rescue_samples)) {
    .vmsg(verbose, "No samples eligible for rescue reclustering after QC filtering.")
    return(list(
      sce = NULL,
      umap = NULL,
      clusters = NULL,
      plots = list(),
      panel_path = NULL,
      silhouette_before = sil_before,
      rescued_samples = character(0),
      config = cfg_use
    ))
  }
  cells_keep <- per_cell_keep$cell[per_cell_keep$sample %in% rescue_samples]
  cells_keep <- unique(as.character(cells_keep))
  if (!length(cells_keep)) {
    .vmsg(verbose, "No QC-pass cells available for rescue reclustering.")
    return(list(
      sce = NULL,
      umap = NULL,
      clusters = NULL,
      plots = list(),
      panel_path = NULL,
      silhouette_before = sil_before,
      rescued_samples = character(0),
      config = cfg_use
    ))
  }
  cell_idx <- match(cells_keep, sce_cells)
  if (anyNA(cell_idx)) {
    stop("Some per_cell cells are not present in colnames(sce).", call. = FALSE)
  }
  sce_sub <- sce[, cell_idx]

  feat <- build_features_and_seeds(sce_sub, cfg_use)
  rescue_samples <- unique(as.character(feat$sample))
  .vmsg(verbose, "Rescue reclustering visualization for samples: ", paste(rescue_samples, collapse = ", "))
  umap_df <- data.frame(
    cell = feat$cell,
    sample = feat$sample,
    UMAP1 = NA_real_,
    UMAP2 = NA_real_,
    stringsAsFactors = FALSE
  )
  clusters <- rep(NA_integer_, nrow(feat))
  names(clusters) <- feat$cell

  for (smp in unique(feat$sample)) {
    idx <- which(feat$sample == smp)
    cells <- feat$cell[idx]
    if (length(idx) < 5) next
    cells_idx <- match(cells, colnames(sce_sub))
    if (anyNA(cells_idx)) next

    use_pca_before_umap <- isTRUE(cfg_use$protein_umap_use_pca) || isTRUE(rescue_use_pca)
    pca_components <- suppressWarnings(as.integer(cfg_use$protein_umap_pca_components %||% 30L))
    if (!is.finite(pca_components) || pca_components < 2L) pca_components <- 30L
    coords_umap <- .compute_umap_from_protein(
      sce_sub,
      cells = cells_idx,
      cfg = cfg_use,
      assay_candidates = cfg_use$protein_assay,
      scale_features = TRUE,
      pca_before_umap = use_pca_before_umap,
      pca_components = pca_components
    )
    if (is.null(coords_umap) || nrow(coords_umap) != length(idx)) next
    if (!is.matrix(coords_umap)) coords_umap <- as.matrix(coords_umap)
    if (ncol(coords_umap) < 2) coords_umap <- cbind(coords_umap, 0)

    umap_df$UMAP1[idx] <- coords_umap[, 1]
    umap_df$UMAP2[idx] <- coords_umap[, 2]

    coords_cluster <- coords_umap
    cfg_clust <- cfg_use
    if (isTRUE(cfg_use$vdj_only_reference)) {
      cfg_clust$cluster_k_values <- 2L
    }
    method_raw <- cfg_clust$cluster_method %||% "hclust"
    method <- tolower(gsub("[ _-]+", "", as.character(method_raw)))
    if (method %in% c("leiden", "lieden", "liden")) method <- "leiden"
    if (method == "leiden") {
      k <- cfg_clust$leiden_k %||% 30L
      resolution <- cfg_clust$leiden_resolution %||% 0.1
      cl <- cluster_using_leiden(coords_cluster, k = k, resolution = resolution)
    } else {
      cl <- cluster_from_coords(coords_cluster, cfg_clust)
    }
    clusters[idx] <- as.integer(cl)
  }

  if (!is.null(cluster_id_map)) {
    clusters <- .remap_cluster_ids(clusters, feat$sample, cluster_id_map)
  }

  plot_df <- .build_umap_plot_df(
    sce_sub,
    cfg_use,
    umap_coords = umap_df,
    cluster_id = clusters,
    feat = feat,
    marker_zscore = marker_zscore
  )
  plots <- .make_umap_plots(
    plot_df,
    include_final = FALSE,
    cluster_assay_label = cluster_assay_label,
    point_size = cfg_use$umap_point_size %||% 1.1
  )

  panel_saved <- NULL
  if (isTRUE(save_panel)) {
    if (is.null(panel_path) || !nzchar(panel_path)) {
      panel_path <- paste0("cell_type_assign_umap_", cfg_use$cluster_assay_tag %||% "protein", ".png")
    }
    if (!is.null(out_dir) && nzchar(out_dir) && !grepl("[/\\\\]", panel_path)) {
      out_dir <- .ensure_out_dir(out_dir)
      panel_path <- file.path(out_dir, panel_path)
    }
    panel_saved <- .save_umap_panel(
      plots,
      cfg = cfg_use,
      path = panel_path,
      include_final = FALSE,
      width = panel_width,
      height = panel_height,
      dpi = panel_dpi
    )
  }

  list(
    sce = sce_sub,
    umap = umap_df,
    clusters = clusters,
    plots = plots,
    panel_path = panel_saved,
    silhouette_before = sil_before,
    rescued_samples = rescue_samples,
    config = cfg_use
  )
}

#' @title Rescue assignment for samples with missing silhouette score
#'
#' @description
#' Assign tumor/reference labels using the rescue Protein UMAP/clusters from
#' `rescue_recluster_visualize()`. This recalculates silhouette metrics based on
#' the rescue clusters.
#'
#' @param clustered list; output from `cluster_and_label()` or `assign_cell_types()`.
#' @param rescue_vis list; output from `rescue_recluster_visualize()`.
#' @param assignment_mode character(1); `"manual"` or `"automatic"`.
#' @param assignment_spec list or NULL; manual assignment specification.
#' @param cfg list or NULL; configuration overrides.
#' @param write_plots logical(1); whether to write QC plots.
#' @param out_dir character(1) or NULL; output directory.
#' @param protein_assay character(1) or NULL; protein assay override.
#' @param protein_normalization character(1) or NULL; `"dsb"` or `"clr"`.
#' @param marker_zscore logical(1); z-score marker expression.
#' @param cluster_id_map named vector/list or NULL; cluster ID remapping.
#' @param save_panel logical(1); save a combined panel plot.
#' @param panel_path character(1) or NULL; output panel path.
#' @param panel_width numeric(1) or NULL; panel width.
#' @param panel_height numeric(1) or NULL; panel height.
#' @param panel_dpi integer(1); panel DPI.
#' @param cluster_assay_label character(1) or NULL; subtitle for the cluster plot.
#' @param vdj_sparsity_correction logical(1) or NULL; override for VDJ sparsity
#'   correction during rescue assignment.
#' @param vdj_sparsity_tumor_seed_frac_min numeric(1) or NULL; override for
#'   minimum tumor-seed fraction used by VDJ sparsity correction.
#' @param vdj_sparsity_non_seed_frac_min numeric(1) or NULL; override for minimum
#'   non-seed fraction used by VDJ sparsity correction.
#' @param vdj_sparsity_min_seed_total integer(1) or NULL; override for minimum
#'   seeded cells required by VDJ sparsity correction.
#' @param vdj_sparsity_min_tumor_seed_n integer(1) or NULL; override for minimum
#'   tumor-seed count required by VDJ sparsity correction.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional configuration overrides.
#' @return list like `assign_cell_types()` plus `silhouette_before`,
#'   `silhouette_after`, and `rescued_samples`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' cfg <- default_cell_classification_config()
#' feat <- build_features_and_seeds(sce, cfg)
#' cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
#' vis <- rescue_recluster_visualize(cl, cfg = cfg, min_cells = 50L,
#'                                   force_samples = "TAP-0000",
#'                                   save_panel = FALSE, verbose = FALSE)
#' res <- rescue_recluster_assign(cl, vis, cfg = cfg, write_plots = FALSE,
#'                                save_panel = FALSE, verbose = FALSE)
#' table(res$sce$cell_classification)
#' @export
rescue_recluster_assign <- function(
  clustered,
  rescue_vis,
  assignment_mode = c("automatic", "manual"),
  assignment_spec = NULL,
  cfg = NULL,
  write_plots = TRUE,
  out_dir = NULL,
  protein_assay = NULL,
  protein_normalization = NULL,
  marker_zscore = FALSE,
  cluster_id_map = NULL,
  save_panel = TRUE,
  panel_path = NULL,
  panel_width = NULL,
  panel_height = NULL,
  panel_dpi = 300,
  cluster_assay_label = NULL,
  vdj_sparsity_correction = NULL,
  vdj_sparsity_tumor_seed_frac_min = NULL,
  vdj_sparsity_non_seed_frac_min = NULL,
  vdj_sparsity_min_seed_total = NULL,
  vdj_sparsity_min_tumor_seed_n = NULL,
  verbose = TRUE,
  ...
) {
  if (!is.list(clustered) || is.null(clustered$per_cell)) {
    stop("clustered must include per_cell.", call. = FALSE)
  }
  if (!is.list(rescue_vis)) {
    stop("rescue_vis must be the output of rescue_recluster_visualize().", call. = FALSE)
  }
  .validate_logical_scalar(write_plots, "write_plots")
  .validate_logical_scalar(marker_zscore, "marker_zscore")
  .validate_logical_scalar(save_panel, "save_panel")
  if (!is.null(vdj_sparsity_correction)) .validate_logical_scalar(vdj_sparsity_correction, "vdj_sparsity_correction")
  if (!is.null(vdj_sparsity_tumor_seed_frac_min)) .validate_numeric_scalar(vdj_sparsity_tumor_seed_frac_min, "vdj_sparsity_tumor_seed_frac_min", min = 0, max = 1)
  if (!is.null(vdj_sparsity_non_seed_frac_min)) .validate_numeric_scalar(vdj_sparsity_non_seed_frac_min, "vdj_sparsity_non_seed_frac_min", min = 0, max = 1)
  if (!is.null(vdj_sparsity_min_seed_total)) .validate_integer_scalar(vdj_sparsity_min_seed_total, "vdj_sparsity_min_seed_total", min = 1)
  if (!is.null(vdj_sparsity_min_tumor_seed_n)) .validate_integer_scalar(vdj_sparsity_min_tumor_seed_n, "vdj_sparsity_min_tumor_seed_n", min = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  rescue_samples <- rescue_vis$rescued_samples %||% character(0)
  if (!length(rescue_samples)) {
    .vmsg(verbose, "No samples eligible for rescue assignment.")
    clustered$silhouette_before <- rescue_vis$silhouette_before %||% NULL
    clustered$silhouette_after <- rescue_vis$silhouette_before %||% NULL
    clustered$rescued_samples <- character(0)
    return(clustered)
  }

  if (is.null(rescue_vis$umap) || is.null(rescue_vis$clusters)) {
    stop("rescue_vis must include umap and clusters.", call. = FALSE)
  }
  sce_use <- rescue_vis$sce
  if (is.null(sce_use) || !inherits(sce_use, "SingleCellExperiment")) {
    stop("rescue_vis must include sce for rescued samples.", call. = FALSE)
  }

  assignment_mode <- match.arg(assignment_mode)

  base_cfg <- default_cell_classification_config(out_dir = out_dir)
  cfg_use <- base_cfg
  if (is.list(clustered$config)) cfg_use <- .merge_arg_lists(cfg_use, clustered$config, name = "cfg")
  if (is.list(rescue_vis$config)) cfg_use <- .merge_arg_lists(cfg_use, rescue_vis$config, name = "cfg")
  if (is.list(cfg)) cfg_use <- .merge_arg_lists(cfg_use, cfg, name = "cfg_overrides")
  if (!is.null(vdj_sparsity_correction)) cfg_use$vdj_sparsity_correction <- isTRUE(vdj_sparsity_correction)
  if (!is.null(vdj_sparsity_tumor_seed_frac_min)) cfg_use$vdj_sparsity_tumor_seed_frac_min <- as.numeric(vdj_sparsity_tumor_seed_frac_min)
  if (!is.null(vdj_sparsity_non_seed_frac_min)) cfg_use$vdj_sparsity_non_seed_frac_min <- as.numeric(vdj_sparsity_non_seed_frac_min)
  if (!is.null(vdj_sparsity_min_seed_total)) cfg_use$vdj_sparsity_min_seed_total <- as.integer(vdj_sparsity_min_seed_total)
  if (!is.null(vdj_sparsity_min_tumor_seed_n)) cfg_use$vdj_sparsity_min_tumor_seed_n <- as.integer(vdj_sparsity_min_tumor_seed_n)

  seed_method_raw <- cfg_use$seed_method %||% "vdj"
  seed_method <- tolower(gsub("[ _-]+", "", as.character(seed_method_raw)))
  if (seed_method %in% c("vdj", "clonotype", "vdjonly")) seed_method <- "vdj"
  if (!identical(seed_method, "vdj")) {
    .vmsg(verbose, "Rescue assignment supports VDJ seeding; overriding seed_method to 'vdj'.")
  }
  cfg_use$seed_method <- "vdj"

  if (is.null(cluster_assay_label) || !nzchar(cluster_assay_label)) {
    cluster_assay_label <- "Protein assay clustering"
  }
  if (is.null(cfg_use$cluster_assay_tag) || !nzchar(cfg_use$cluster_assay_tag) ||
      tolower(cfg_use$cluster_assay_tag) == "vaf") {
    cfg_use$cluster_assay_tag <- "protein"
  }
  if (is.null(cfg_use$cluster_assay_label) || !nzchar(cfg_use$cluster_assay_label) ||
      grepl("vaf", tolower(cfg_use$cluster_assay_label))) {
    cfg_use$cluster_assay_label <- cluster_assay_label
  }
  if (is.null(protein_assay) && !is.null(cfg_use$protein_assay)) {
    protein_assay <- cfg_use$protein_assay
  }

  res <- assign_cell_types(
    sce = sce_use,
    umap_coords = rescue_vis$umap,
    clusters = rescue_vis$clusters,
    assignment_mode = assignment_mode,
    assignment_spec = assignment_spec,
    cfg = cfg_use,
    write_plots = write_plots,
    out_dir = out_dir,
    protein_assay = protein_assay,
    protein_normalization = protein_normalization,
    marker_zscore = marker_zscore,
    cluster_id_map = cluster_id_map,
    save_panel = save_panel,
    panel_path = panel_path,
    panel_width = panel_width,
    panel_height = panel_height,
    panel_dpi = panel_dpi,
    cluster_assay_label = cluster_assay_label,
    verbose = verbose,
    ...
  )
  res$info <- res$cluster_log
  res$plot_paths <- res$cluster_plots

  sil_before <- rescue_vis$silhouette_before
  umap_df <- .coerce_umap_coords_df(rescue_vis$umap, res$per_cell$cell)
  umap_df <- data.frame(
    cell = umap_df$cell,
    UMAP1 = umap_df$UMAP1,
    UMAP2 = umap_df$UMAP2,
    stringsAsFactors = FALSE
  )
  sil_after <- .rescue_score_silhouette_summary(res$per_cell, umap_df)

  res$silhouette_before <- sil_before
  res$silhouette_after <- sil_after
  res$rescued_samples <- rescue_samples
  res
}

#' @title Rescue reclustering for samples with missing silhouette score
#'
#' @description
#' Wrapper that runs `rescue_recluster_visualize()` and `rescue_recluster_assign()`
#' to recompute labels for rescue-eligible samples.
#'
#' @param clustered list; output from `cluster_and_label()` or `assign_cell_types()`.
#' @param cfg list; classification configuration (same one used originally).
#' @param min_cells integer(1); minimum total cells required to attempt rescue.
#' @param max_cells integer(1) or NULL; maximum total cells allowed for rescue
#'   per sample (samples above this are skipped).
#' @param force_samples character vector or NULL; sample IDs to force into rescue
#'   eligibility even when silhouette is finite. `min_cells`/`max_cells` gates
#'   still apply.
#' @param protein_assay character vector or NULL; Protein assays to try (default
#'   `"dsb"`).
#' @param rescue_use_pca logical(1); apply PCA before UMAP for rescue embedding.
#' @param protein_max_features integer(1) or NULL; maximum number of protein
#'   markers (highest-variance) to keep for protein UMAP.
#' @param umap_point_size numeric(1) or NULL; point size for UMAP plots.
#' @param umap_n_neighbors integer(1) or NULL; UMAP neighbors override.
#' @param umap_min_dist numeric(1) or NULL; UMAP min_dist override.
#' @param filter_low_quality logical(1); drop `low_quality` cells before rescue
#'   embedding/clustering (QC-pass cells only).
#' @param umap_coords list/matrix/data.frame or NULL; existing UMAP coordinates
#'   to score silhouettes when `per_cell` lacks `UMAP1/UMAP2`.
#' @param vdj_sparsity_correction logical(1) or NULL; override for VDJ sparsity
#'   correction used during rescue assignment.
#' @param vdj_sparsity_tumor_seed_frac_min numeric(1) or NULL; override for
#'   minimum tumor-seed fraction used by VDJ sparsity correction.
#' @param vdj_sparsity_non_seed_frac_min numeric(1) or NULL; override for minimum
#'   non-seed fraction used by VDJ sparsity correction.
#' @param vdj_sparsity_min_seed_total integer(1) or NULL; override for minimum
#'   seeded cells required by VDJ sparsity correction.
#' @param vdj_sparsity_min_tumor_seed_n integer(1) or NULL; override for minimum
#'   tumor-seed count required by VDJ sparsity correction.
#' @param write_plots logical(1); whether to write QC plots.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list like `assign_cell_types()` plus `silhouette_before`,
#'   `silhouette_after`, and `rescued_samples`.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' cfg <- default_cell_classification_config()
#' feat <- build_features_and_seeds(sce, cfg)
#' cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
#' rr <- rescue_recluster(cl, cfg = cfg, min_cells = 50L, write_plots = FALSE,
#'                        verbose = FALSE)
#' rr$rescued_samples
#' @export
rescue_recluster <- function(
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
) {
  rescue_vis <- rescue_recluster_visualize(
    clustered = clustered,
    cfg = cfg,
    min_cells = min_cells,
    max_cells = max_cells,
    force_samples = force_samples,
    protein_assay = protein_assay,
    rescue_use_pca = rescue_use_pca,
    protein_max_features = protein_max_features,
    umap_point_size = umap_point_size,
    umap_n_neighbors = umap_n_neighbors,
    umap_min_dist = umap_min_dist,
    filter_low_quality = filter_low_quality,
    umap_coords = umap_coords,
    vdj_sparsity_correction = vdj_sparsity_correction,
    vdj_sparsity_tumor_seed_frac_min = vdj_sparsity_tumor_seed_frac_min,
    vdj_sparsity_non_seed_frac_min = vdj_sparsity_non_seed_frac_min,
    vdj_sparsity_min_seed_total = vdj_sparsity_min_seed_total,
    vdj_sparsity_min_tumor_seed_n = vdj_sparsity_min_tumor_seed_n,
    save_panel = FALSE,
    verbose = verbose
  )

  if (!length(rescue_vis$rescued_samples %||% character(0))) {
    clustered$silhouette_before <- rescue_vis$silhouette_before
    clustered$silhouette_after <- rescue_vis$silhouette_before
    clustered$rescued_samples <- character(0)
    return(clustered)
  }

  rescue_recluster_assign(
    clustered = clustered,
    rescue_vis = rescue_vis,
    cfg = cfg,
    vdj_sparsity_correction = vdj_sparsity_correction,
    vdj_sparsity_tumor_seed_frac_min = vdj_sparsity_tumor_seed_frac_min,
    vdj_sparsity_non_seed_frac_min = vdj_sparsity_non_seed_frac_min,
    vdj_sparsity_min_seed_total = vdj_sparsity_min_seed_total,
    vdj_sparsity_min_tumor_seed_n = vdj_sparsity_min_tumor_seed_n,
    write_plots = write_plots,
    verbose = verbose
  )
}
