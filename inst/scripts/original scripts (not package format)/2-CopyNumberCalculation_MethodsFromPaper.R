# =========================
# CNV: GC-aware pipeline (sparse-safe)
# =========================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(matrixStats)
  library(BSgenome.Hsapiens.UCSC.hg38)  # change if you use a different genome
  library(GenomicRanges)
  library(Biostrings)
  library(IRanges)
  library(GenomeInfoDb)
})

# -------------------------
# Helpers (sparse-safe)
# -------------------------

# Column scaling on dgCMatrix: divide each column by 'denom', then multiply by 'multiply'
.col_scale_sparse <- function(M, denom, multiply = 1) {
  stopifnot(inherits(M, "dgCMatrix"), length(denom) == ncol(M))
  rep_denom <- rep(denom, diff(M@p))
  M2 <- M
  M2@x <- (M@x / rep_denom) * multiply
  M2
}

# Row scaling on dgCMatrix: left-multiply by diag(1 / denom)
.row_scale_sparse <- function(M, denom) {
  stopifnot(inherits(M, "dgCMatrix"), length(denom) == nrow(M))
  inv <- 1 / denom
  inv[!is.finite(inv) | inv <= 0] <- 1
  Dinv <- Matrix::Diagonal(x = inv)
  Dinv %*% M
}

# -------------------------
# Add GC content to altExp("CNV") rowData
# -------------------------
add_gc_content_to_cnv <- function(sce,
                                  bsgenome = BSgenome.Hsapiens.UCSC.hg38,
                                  cnv_altExp_name = "CNV",
                                  rowData_chr_col = "CHROM",
                                  rowData_start_col = "START",
                                  rowData_end_col = "END",
                                  new_gc_col_name = "gc_content") {

  if (!inherits(sce, "SingleCellExperiment")) stop("Input 'sce' must be a SingleCellExperiment.")
  if (!cnv_altExp_name %in% SingleCellExperiment::altExpNames(sce)) stop(sprintf("altExp '%s' not found.", cnv_altExp_name))
  if (!inherits(bsgenome, "BSgenome")) stop("'bsgenome' must be a BSgenome object.")

  cnv_sce <- SingleCellExperiment::altExp(sce, cnv_altExp_name)
  cnv_rd  <- SummarizedExperiment::rowData(cnv_sce)
  req <- c(rowData_chr_col, rowData_start_col, rowData_end_col)
  miss <- setdiff(req, colnames(cnv_rd))
  if (length(miss) > 0) stop(sprintf("Missing rowData columns in altExp '%s': %s", cnv_altExp_name, paste(miss, collapse=", ")))

  if (new_gc_col_name %in% colnames(cnv_rd)) {
    warning(sprintf("GC column '%s' already exists; overwriting.", new_gc_col_name))
  }

  message(sprintf("Calculating GC content for altExp '%s'...", cnv_altExp_name))

  # Build GRanges
  bin_ids <- if (!is.null(rownames(cnv_rd)) && !anyDuplicated(rownames(cnv_rd))) rownames(cnv_rd) else paste0("cnvbin_", seq_len(nrow(cnv_rd)))
  gr <- GenomicRanges::GRanges(
    seqnames = as.character(cnv_rd[[rowData_chr_col]]),
    ranges   = IRanges::IRanges(start = as.numeric(cnv_rd[[rowData_start_col]]),
                       end   = as.numeric(cnv_rd[[rowData_end_col]])),
    bin_id   = bin_ids
  )

  invalid <- is.na(IRanges::start(gr)) | is.na(IRanges::end(gr)) | IRanges::start(gr) <= 0 | IRanges::end(gr) < IRanges::start(gr)
  if (any(invalid)) {
    warning(sprintf("Removing %d invalid ranges (NA/non-positive/start>end).", sum(invalid)), call. = FALSE)
    gr <- gr[!invalid]
  }
  if (length(gr) == 0) stop("No valid genomic ranges after filtering.")

  # Standardize seqlevels to UCSC and trim
  valid_bs <- GenomeInfoDb::seqnames(bsgenome)
  orig_lvls <- GenomeInfoDb::seqlevels(gr)
  map <- tryCatch(GenomeInfoDb::mapSeqlevels(orig_lvls, style = "UCSC"), error = function(e) NULL)
  if (is.null(map)) {
    warning("Could not map seqlevels to UCSC style. Proceeding with original names; ensure they match BSgenome.")
    map <- setNames(orig_lvls, orig_lvls)
  } else {
    names(map) <- orig_lvls
  }
  map <- map[map %in% valid_bs]
  if (length(map) == 0) stop("No chromosome names mapped to valid BSgenome seqnames.")
  keep <- names(map)
  gr <- GenomeInfoDb::keepSeqlevels(gr, keep, pruning.mode = "tidy")
  GenomeInfoDb::seqlevels(gr) <- map[GenomeInfoDb::seqlevels(gr)]
  common <- intersect(GenomeInfoDb::seqlevels(gr), GenomeInfoDb::seqlevels(bsgenome))
  if (length(common) < length(GenomeInfoDb::seqlevels(gr))) {
    warning("Some seqlevels not in BSgenome; dropping.", call. = FALSE)
    gr <- GenomeInfoDb::keepSeqlevels(gr, common, pruning.mode = "tidy")
  }
  GenomeInfoDb::seqinfo(gr) <- GenomeInfoDb::seqinfo(bsgenome)[common]
  gr <- GenomicRanges::trim(gr)

  # Compute GC
  seqs <- BSgenome::getSeq(bsgenome, gr)
  freq <- Biostrings::alphabetFrequency(seqs, baseOnly = TRUE, as.prob = FALSE)
  if (!all(c("A","C","G","T") %in% colnames(freq))) stop("alphabetFrequency missing A/C/G/T columns.")
  total <- freq[, "A"] + freq[, "C"] + freq[, "G"] + freq[, "T"]
  gc    <- freq[, "C"] + freq[, "G"]
  gc_prop <- ifelse(total == 0, NA_real_, gc / total)

  # Map back to full order
  gc_map <- setNames(gc_prop, S4Vectors::mcols(gr)$bin_id)
  gc_full <- gc_map[bin_ids]

  cnv_rd[[new_gc_col_name]] <- gc_full
  SummarizedExperiment::rowData(cnv_sce) <- cnv_rd
  SingleCellExperiment::altExp(sce, cnv_altExp_name) <- cnv_sce

  message(sprintf("Assigned GC for %d/%d bins (may include NAs where sequence invalid).",
                  sum(!is.na(gc_full)), length(gc_full)))
  sce
}

# -------------------------
# CNV calculation with optional GC correction (sparse-safe)
# -------------------------
calculate_SC_CN_PaperMethod_Centered <- function(sce,
                                                 cnv_altExp_name = "CNV",
                                                 sample_col = "sample",
                                                 ref_col_norm = "cell_classification2",
                                                 ref_val_norm = "reference",
                                                 cell_type_col = "cell_classification2",
                                                 excluded_cell_type = "excluded",
                                                 min_ref_cells = 3,
                                                 allow_algorithmic_ref = TRUE,
                                                 min_algo_ref_cells = 10,
                                                 algo_fraction_quiet = 0.10,
                                                 min_lib_size_for_norm = 100,
                                                 perform_gc_correction = TRUE,
                                                 gc_col = "gc_content",
                                                 loess_span = 0.4,
                                                 min_bins_for_loess = 50,
                                                 cn_cap = 7,
                                                 cn_floor = 0,
                                                 na_cn_value = NA_real_,
                                                 center_log2ratio = TRUE) {
  if (!inherits(sce, "SingleCellExperiment")) stop("Input 'sce' must be a SingleCellExperiment.")
  if (!cnv_altExp_name %in% SingleCellExperiment::altExpNames(sce)) stop(sprintf("AltExp '%s' not found.", cnv_altExp_name))
  cd <- SummarizedExperiment::colData(sce)
  if (!sample_col %in% colnames(cd)) stop(sprintf("Sample column '%s' not found.", sample_col))
  if (!ref_col_norm %in% colnames(cd)) stop(sprintf("Reference column '%s' not found.", ref_col_norm))
  if (!cell_type_col %in% colnames(cd)) stop(sprintf("Cell type column '%s' not found.", cell_type_col))

  cnv_sce_all <- SingleCellExperiment::altExp(sce, cnv_altExp_name)
  if (!"counts" %in% SummarizedExperiment::assayNames(cnv_sce_all)) stop(sprintf("'counts' assay not found in altExp '%s'.", cnv_altExp_name))
  if (nrow(cnv_sce_all) == 0 || ncol(cnv_sce_all) == 0) stop("CNV altExp has zero rows or columns.")

  rd_cnv <- SummarizedExperiment::rowData(cnv_sce_all)

  # GC vector (shared across samples)
  if (perform_gc_correction) {
    if (!gc_col %in% colnames(rd_cnv)) stop(sprintf("GC column '%s' not found but perform_gc_correction=TRUE.", gc_col))
    gc_vector_all <- rd_cnv[[gc_col]]
    if (!is.numeric(gc_vector_all)) stop("GC column must be numeric.")
    if (length(gc_vector_all) != nrow(cnv_sce_all)) stop("GC vector length mismatch.")
  } else {
    gc_vector_all <- NULL
  }

  samples <- unique(as.character(cd[[sample_col]]))
  if (length(samples) == 0) { warning("No samples found."); return(sce) }

  doubly_norm_list   <- list()
  relative_ploidy_list <- list()
  copy_number_list   <- list()
  log2ratio_list     <- list()
  ref_info <- list()
  gc_correction_status <- list()
  reference_profiles_list <- list()
  gc_message_emitted <- FALSE

  message(sprintf("Starting CNV calculation (Centered=%s) for %d samples...", center_log2ratio, length(samples)))

  for (samp in samples) {
    message(sprintf("\nProcessing sample: %s", samp))
    idx_cols <- which(cd[[sample_col]] == samp & !is.na(cd[[sample_col]]))
    if (length(idx_cols) == 0) { ref_info[[samp]] <- "Skipped (No Cells)"; gc_correction_status[[samp]] <- "Skipped"; next }

    sce_s    <- sce[, idx_cols, drop = FALSE]
    cnv_sce  <- SingleCellExperiment::altExp(sce_s, cnv_altExp_name)
    if (!"counts" %in% SummarizedExperiment::assayNames(cnv_sce)) { ref_info[[samp]] <- "Skipped (No Counts)"; gc_correction_status[[samp]] <- "Skipped"; next }

    cnv_counts_raw <- SummarizedExperiment::assay(cnv_sce, "counts")
    if (ncol(cnv_counts_raw) == 0) { ref_info[[samp]] <- "Skipped (0 CNV Cells)"; gc_correction_status[[samp]] <- "Skipped"; next }

    # Ensure sparse
    cnv_counts <- if (inherits(cnv_counts_raw, "dgCMatrix")) cnv_counts_raw else as(cnv_counts_raw, "dgCMatrix")
    current_gc_status <- "Disabled"

    # ------------------------
    # GC correction (IN the loop)
    # ------------------------
    if (perform_gc_correction) {
      if (!gc_message_emitted) {
        message("GC correction is running")
        message("It may significantly increase analysis time; disable with perform_gc_correction = FALSE.")
        gc_message_emitted <- TRUE
      }
      lsize_gc <- Matrix::colSums(cnv_counts, na.rm = TRUE)
      if (all(lsize_gc > 0)) {
        med_ls <- stats::median(lsize_gc)
        if (is.finite(med_ls) && med_ls > 0) {
          # 1) column normalize (sparse)
          cnv_norm <- .col_scale_sparse(cnv_counts, denom = lsize_gc, multiply = med_ls)

          # 2) average per-bin log counts (vector)
          logcounts_for_gc <- cnv_norm
          logcounts_for_gc@x <- log2(logcounts_for_gc@x + 1)
          avg_logcounts_gc <- Matrix::rowMeans(logcounts_for_gc)

          # 3) fit loess on valid rows
          loess_df <- data.frame(gc = gc_vector_all, avg = as.numeric(avg_logcounts_gc))
          loess_df <- loess_df[is.finite(loess_df$gc) & is.finite(loess_df$avg), , drop = FALSE]

          if (nrow(loess_df) >= min_bins_for_loess && length(unique(loess_df$gc)) >= 3) {
            gc_model <- tryCatch(
              stats::loess(avg ~ gc, data = loess_df, span = loess_span,
                           control = loess.control(surface = "direct")),
              error = function(e) NULL
            )

            if (!is.null(gc_model)) {
              valid_idx <- which(is.finite(gc_vector_all))
              pred <- tryCatch(
                stats::predict(gc_model, newdata = data.frame(gc = gc_vector_all[valid_idx])),
                error = function(e) NULL
              )

              if (!is.null(pred) && length(pred) == length(valid_idx)) {
                # Fill -> center -> exponentiate
                predicted_bias <- rep(NA_real_, length(gc_vector_all))
                predicted_bias[valid_idx] <- pred
                mean_bias <- mean(pred, na.rm = TRUE)
                centered <- predicted_bias
                centered[valid_idx] <- predicted_bias[valid_idx] - mean_bias

                bias_factor <- rep(1, length(gc_vector_all))
                tmp <- 2^centered[valid_idx]
                tmp[!is.finite(tmp) | tmp <= 1e-6] <- 1
                bias_factor[valid_idx] <- tmp

                # 4) row-scale (sparse)
                cnv_counts <- .row_scale_sparse(cnv_counts, denom = bias_factor)
                current_gc_status <- "Applied"
              } else {
                current_gc_status <- "Skipped (Prediction Failed)"
              }
            } else {
              current_gc_status <- "Skipped (Loess Fit Failed)"
            }
          } else {
            current_gc_status <- "Skipped (Low GC data for Loess)"
          }
        } else {
          current_gc_status <- "Skipped (Median Libsize 0/NA)"
        }
      } else {
        current_gc_status <- "Skipped (Some cols zero libsize)"
      }
    }
    gc_correction_status[[samp]] <- current_gc_status

    # ------------------------
    # Filter by library size (post-GC)
    # ------------------------
    lsize <- Matrix::colSums(cnv_counts, na.rm = TRUE)
    keep_cols <- which(lsize >= min_lib_size_for_norm)
    idx_cols_kept <- idx_cols
    if (length(keep_cols) < ncol(cnv_counts)) {
      if (length(keep_cols) == 0) { ref_info[[samp]] <- sprintf("Skipped (0 cells >= %d libsize)", min_lib_size_for_norm); next }
      cnv_counts <- cnv_counts[, keep_cols, drop = FALSE]
      sce_s <- sce_s[, keep_cols, drop = FALSE]
      idx_cols_kept <- idx_cols[keep_cols]
    }
    if (ncol(cnv_counts) == 0) { ref_info[[samp]] <- "Skipped (0 cells post filter)"; next }

    # ------------------------
    # Paper-style normalization (mean per cell, then median per amplicon)
    # (dense intermediates; acceptable for moderate sizes)
    # ------------------------
    cell_means <- Matrix::colMeans(cnv_counts, na.rm = TRUE)
    valid_means <- which(is.finite(cell_means) & cell_means > 1e-6)
    mean_norm <- matrix(NA_real_, nrow = nrow(cnv_counts), ncol = ncol(cnv_counts),
                        dimnames = dimnames(cnv_counts))
    if (length(valid_means) > 0) {
      sub_dense <- as.matrix(cnv_counts[, valid_means, drop = FALSE])
      mean_norm[, valid_means] <- sweep(sub_dense, 2, cell_means[valid_means], FUN = "/")
    }
    amplicon_meds <- matrixStats::rowMedians(mean_norm, na.rm = TRUE)
    valid_amp <- which(is.finite(amplicon_meds) & amplicon_meds > 1e-6)
    doubly_norm <- matrix(NA_real_, nrow = nrow(mean_norm), ncol = ncol(mean_norm),
                          dimnames = dimnames(mean_norm))
    if (length(valid_amp) > 0) {
      doubly_norm[valid_amp, ] <- sweep(mean_norm[valid_amp, , drop = FALSE], 1, amplicon_meds[valid_amp], FUN = "/")
    }
    doubly_norm_list[[samp]] <- list(idx = idx_cols_kept, mat = doubly_norm)

    # ------------------------
    # Identify reference cells
    # ------------------------
    cd_s <- SummarizedExperiment::colData(sce_s)
    ref_idx <- NULL
    ref_type <- "None (Initial)"
    is_ann <- cd_s[[ref_col_norm]] == ref_val_norm & !is.na(cd_s[[ref_col_norm]])
    if (sum(is_ann) >= min_ref_cells) {
      ref_idx <- which(is_ann)
      ref_type <- sprintf("Annotated '%s'", ref_val_norm)
    }
    if (is.null(ref_idx) && allow_algorithmic_ref) {
      elig <- which(cd_s[[cell_type_col]] != excluded_cell_type & !is.na(cd_s[[cell_type_col]]))
      if (length(elig) >= min_algo_ref_cells) {
        A <- doubly_norm[, elig, drop = FALSE]
        if (nrow(A) > 0 && ncol(A) > 0) {
          cell_mad <- apply(A, 2, mad, na.rm = TRUE, constant = 1.4826)
          v <- which(is.finite(cell_mad) & cell_mad > 1e-6)
          if (length(v) >= min_algo_ref_cells) {
            thr <- stats::quantile(cell_mad[v], probs = algo_fraction_quiet, na.rm = TRUE, type = 8)
            pick_rel <- v[cell_mad[v] <= thr]
            if (length(pick_rel) < min_algo_ref_cells) {
              ord <- v[order(cell_mad[v])]
              pick_rel <- ord[1:min(min_algo_ref_cells, length(ord))]
            }
            if (length(pick_rel) > 0) {
              ref_idx <- elig[pick_rel]
              ref_type <- sprintf("Algorithmic (MAD <= %.3f)", max(cell_mad[ref_idx], na.rm = TRUE))
            } else {
              ref_type <- "Algorithmic Failed (No cells post MAD)"
            }
          } else ref_type <- "Algorithmic Failed (low N valid MAD)"
        } else ref_type <- "Algorithmic Failed (empty matrix)"
      } else ref_type <- "Algorithmic Failed (low N eligible)"
    }
    if (is.null(ref_idx)) ref_type <- "Skipped (No Ref Found/Allowed)"
    ref_info[[samp]] <- paste0(ref_type, " (", length(ref_idx), " cells)")

    # ------------------------
    # Relative ploidy, log2ratio, centering, CN
    # ------------------------
    if (!is.null(ref_idx) && length(ref_idx) > 0) {
      ref_mat <- doubly_norm[, ref_idx, drop = FALSE]
      ref_profile <- apply(ref_mat, 1, median, na.rm = TRUE)
      reference_profiles_list[[samp]] <- ref_profile

      valid_ref_bins <- which(is.finite(ref_profile) & ref_profile > 1e-6)
      rel_ploidy <- matrix(NA_real_, nrow = nrow(doubly_norm), ncol = ncol(doubly_norm),
                           dimnames = dimnames(doubly_norm))
      if (length(valid_ref_bins) > 0 &&
          nrow(doubly_norm[valid_ref_bins, , drop = FALSE]) == length(ref_profile[valid_ref_bins])) {
        rel_ploidy[valid_ref_bins, ] <- sweep(doubly_norm[valid_ref_bins, , drop = FALSE],
                                              1, ref_profile[valid_ref_bins], FUN = "/")
      }
      relative_ploidy_list[[samp]] <- list(idx = idx_cols_kept, mat = rel_ploidy)

      log2ratio <- log2(rel_ploidy)
      log2ratio[!is.finite(log2ratio)] <- NA_real_

      log2ratio_final <- log2ratio
      if (center_log2ratio) {
        shift <- stats::median(log2ratio[, ref_idx, drop = FALSE], na.rm = TRUE)
        if (is.finite(shift)) log2ratio_final <- log2ratio - shift
      }
      log2ratio_list[[samp]] <- list(idx = idx_cols_kept, mat = log2ratio_final)

      cn <- 2^(log2ratio_final + 1)
      cn[cn > cn_cap]  <- cn_cap
      cn[cn < cn_floor] <- cn_floor
      cn[is.na(cn)]    <- na_cn_value
      copy_number_list[[samp]] <- list(idx = idx_cols_kept, mat = cn)
    } else {
      # no reference
      nr <- nrow(doubly_norm); nc <- ncol(doubly_norm)
      na_mat <- matrix(na_cn_value, nrow = nr, ncol = nc, dimnames = dimnames(doubly_norm))
      relative_ploidy_list[[samp]] <- list(idx = idx_cols_kept, mat = na_mat)
      log2ratio_list[[samp]]       <- list(idx = idx_cols_kept, mat = na_mat)
      copy_number_list[[samp]]     <- list(idx = idx_cols_kept, mat = na_mat)
    }
  } # end sample loop

  # ------------------------
  # Combine results back into main SCE
  # ------------------------
  message("\nCombining results into main SCE object...")
  n_cells_total <- ncol(sce)
  n_features_total <- nrow(cnv_sce_all)
  feature_rownames <- rownames(cnv_sce_all)
  original_colnames <- colnames(sce)

  mk_full <- function() matrix(NA_real_, nrow = n_features_total, ncol = n_cells_total,
                               dimnames = list(feature_rownames, original_colnames))
  doubly_norm_full   <- mk_full()
  relative_ploidy_full <- mk_full()
  copy_number_full   <- mk_full()
  log2ratio_full     <- mk_full()

  processed_cols <- list(
    doubly_norm = logical(n_cells_total),
    relative_ploidy = logical(n_cells_total),
    copy_number = logical(n_cells_total),
    log2ratio = logical(n_cells_total)
  )

  error_count <- 0
  combine_assay <- function(full_matrix, data_list, assay_name, tracker) {
    tr <- tracker[[assay_name]]
    for (nm in names(data_list)) {
      x <- data_list[[nm]]
      if (!is.null(x) && !is.null(x$idx) && length(x$idx) > 0 && !is.null(x$mat)) {
        tgt <- x$idx; src <- x$mat
        if (nrow(src) == n_features_total && ncol(src) == length(tgt)) {
          valid <- tgt >= 1 & tgt <= n_cells_total
          if (!all(valid)) { if (error_count < 5) warning(sprintf("%s: Invalid indices for sample %s", assay_name, nm), call. = FALSE); error_count <<- error_count + 1; next }
          if (any(tr[tgt])) { if (error_count < 5) warning(sprintf("%s: Overlap indices for sample %s", assay_name, nm), call. = FALSE); error_count <<- error_count + 1 }
          full_matrix[, tgt] <- src
          tr[tgt] <- TRUE
        } else {
          if (error_count < 5) warning(sprintf("%s: Dim mismatch for sample %s (%dx%d vs %dx%d)", assay_name, nm, nrow(src), ncol(src), n_features_total, length(tgt)), call. = FALSE)
          error_count <<- error_count + 1
        }
      } else {
        if (error_count < 5 && !is.null(x)) { warning(sprintf("%s: Invalid structure for sample %s", assay_name, nm), call. = FALSE); error_count <<- error_count + 1 }
      }
    }
    list(matrix = full_matrix, tracker = { tracker[[assay_name]] <- tr; tracker })
  }

  res <- combine_assay(doubly_norm_full,   doubly_norm_list,   "doubly_norm",   processed_cols); doubly_norm_full   <- res$matrix; processed_cols <- res$tracker
  res <- combine_assay(relative_ploidy_full, relative_ploidy_list, "relative_ploidy", processed_cols); relative_ploidy_full <- res$matrix; processed_cols <- res$tracker
  res <- combine_assay(copy_number_full,   copy_number_list,   "copy_number",   processed_cols); copy_number_full   <- res$matrix; processed_cols <- res$tracker
  res <- combine_assay(log2ratio_full,     log2ratio_list,     "log2ratio",     processed_cols); log2ratio_full     <- res$matrix; processed_cols <- res$tracker
  if (error_count > 5) warning("More than 5 combination warnings occurred.", call. = FALSE)

  cnv_final <- SingleCellExperiment::altExp(sce, cnv_altExp_name)
  SummarizedExperiment::assay(cnv_final, "doubly_normalized", withDimnames = FALSE) <- doubly_norm_full
  SummarizedExperiment::assay(cnv_final, "relative_ploidy",   withDimnames = FALSE) <- relative_ploidy_full
  SummarizedExperiment::assay(cnv_final, "copy_number",       withDimnames = FALSE) <- copy_number_full
  SummarizedExperiment::assay(cnv_final, "log2ratio",         withDimnames = FALSE) <- log2ratio_full
  SingleCellExperiment::altExp(sce, cnv_altExp_name) <- cnv_final

  if (!"CNV_processing" %in% names(S4Vectors::metadata(sce))) S4Vectors::metadata(sce)$CNV_processing <- list()
  S4Vectors::metadata(sce)$CNV_processing$reference_info <- ref_info
  S4Vectors::metadata(sce)$CNV_processing$gc_correction_status <- gc_correction_status
  S4Vectors::metadata(sce)$CNV_processing$reference_profiles_median <- reference_profiles_list
  S4Vectors::metadata(sce)$CNV_processing$params <- list(
    calculation_method = paste0("PaperMethod_Centered=", center_log2ratio),
    cnv_altExp_name = cnv_altExp_name,
    sample_col = sample_col,
    ref_col_norm = ref_col_norm,
    ref_val_norm = ref_val_norm,
    cell_type_col = cell_type_col,
    excluded_cell_type = excluded_cell_type,
    min_ref_cells = min_ref_cells,
    allow_algorithmic_ref = allow_algorithmic_ref,
    min_algo_ref_cells = min_algo_ref_cells,
    algo_fraction_quiet = algo_fraction_quiet,
    min_lib_size_for_norm = min_lib_size_for_norm,
    perform_gc_correction = perform_gc_correction,
    gc_col = if (perform_gc_correction) gc_col else NA,
    loess_span = if (perform_gc_correction) loess_span else NA,
    min_bins_for_loess = if (perform_gc_correction) min_bins_for_loess else NA,
    cn_cap = cn_cap,
    cn_floor = cn_floor,
    na_cn_value = na_cn_value,
    center_log2ratio = center_log2ratio
  )

  message("\nFinal assays in altExp '", cnv_altExp_name, "': ",
          paste(SummarizedExperiment::assayNames(SingleCellExperiment::altExp(sce, cnv_altExp_name)), collapse = ", "))
  sce
}

# -------------------------
# Example usage
# -------------------------
load("HQ_II.rda")
sce <- add_gc_content_to_cnv(sce)  # run once if gc_content not present

sce <- calculate_SC_CN_PaperMethod_Centered(
   sce,
   sample_col = "sample",
   ref_col_norm = "cell_classification2",
   ref_val_norm = "reference",
   cell_type_col = "cell_classification2",
   excluded_cell_type = "excluded",
   allow_algorithmic_ref = TRUE,
   min_ref_cells = 3,
   min_algo_ref_cells = 10,
   perform_gc_correction = TRUE,   # enable GC correction
   gc_col = "gc_content",
   cn_cap = 7
 )

save(sce, file = "HQ_II.rda")
