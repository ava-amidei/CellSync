# =========================
# CNV: GC-aware pipeline (sparse-safe)
# =========================

 

# -------------------------
# Helpers (sparse-safe)
# -------------------------

#' @title Scale columns of a sparse matrix
#'
#' @description
#'
#' Divide each column of a `dgCMatrix` by `denom`, then multiply by `multiply`.
#'
#' @param M dgCMatrix; sparse matrix to scale.
#' @param denom numeric vector (length = ncol(M)); per-column denominators.
#' @param multiply numeric(1); multiplier applied after division.
#' @return dgCMatrix with scaled non-zero entries.
#' @examples
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   M <- Matrix::Matrix(matrix(1, 4, 3), sparse = TRUE)
#'   .col_scale_sparse(M, denom = rep(2, ncol(M)))
#' }
#' @export
.col_scale_sparse <- function(M, denom, multiply = 1) {
  stopifnot(inherits(M, "dgCMatrix"), length(denom) == ncol(M))
  rep_denom <- rep(denom, diff(M@p))
  M2 <- M
  M2@x <- (M@x / rep_denom) * multiply
  M2
}

#' @title Scale rows of a sparse matrix
#'
#' @description
#'
#' Left-multiply by `diag(1/denom)` for a `dgCMatrix`.
#'
#' @param M dgCMatrix; sparse matrix to scale.
#' @param denom numeric vector (length = nrow(M)); per-row denominators.
#' @return dgCMatrix with scaled rows.
#' @examples
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   M <- Matrix::Matrix(matrix(1, 4, 3), sparse = TRUE)
#'   .row_scale_sparse(M, denom = rep(2, nrow(M)))
#' }
#' @export
.row_scale_sparse <- function(M, denom) {
  stopifnot(inherits(M, "dgCMatrix"), length(denom) == nrow(M))
  inv <- 1 / denom
  inv[!is.finite(inv) | inv <= 0] <- 1
  Dinv <- Matrix::Diagonal(x = inv)
  Dinv %*% M
}

#' @title Normalize chromosome names to UCSC style
#'
#' @description
#'
#' Ensure chromosome names start with "chr".
#'
#' @param x character vector (any length).
#' @return character vector with "chr" prefix.
#' @examples
#' .normalize_chr_name(c("1", "chr2", "X"))
#' @export
.normalize_chr_name <- function(x) {
  if (is.null(x)) stop("x must be provided.", call. = FALSE)
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  x[!is.na(x) & nzchar(x)] <- paste0("chr", x[!is.na(x) & nzchar(x)])
  x
}

#' @title hg38 chromosome arm boundaries
#'
#' @description
#' hg38 chromosome arm boundaries
#'
#' @return data.frame with columns `chrom`, `arm`, `start`, and `end`.
#' @examples
#' .cnv_arm_boundaries_hg38()
#' @export
.cnv_arm_boundaries_hg38 <- function() {
  data.frame(
    chrom = c(
      "chr1", "chr1", "chr2", "chr2", "chr3", "chr3", "chr4", "chr4",
      "chr5", "chr5", "chr6", "chr6", "chr7", "chr7", "chr8", "chr8",
      "chr9", "chr9", "chr10", "chr10", "chr11", "chr11", "chr12", "chr12",
      "chr13", "chr13", "chr14", "chr14", "chr15", "chr15", "chr16", "chr16",
      "chr17", "chr17", "chr18", "chr18", "chr19", "chr19", "chr20", "chr20",
      "chr21", "chr21", "chr22", "chr22", "chrX", "chrX", "chrY", "chrY"
    ),
    arm = rep(c("p", "q"), 24),
    start = c(
      1, 124600000, 1, 93700000, 1, 91000000, 1, 50000000,
      1, 48800000, 1, 60000000, 1, 60100000, 1, 45300000,
      1, 48500000, 1, 40000000, 1, 53700000, 1, 36900000,
      1, 17700000, 1, 17200000, 1, 19100000, 1, 37900000,
      1, 26700000, 1, 17500000, 1, 26300000, 1, 27900000,
      1, 12100000, 1, 15000000, 1, 60000000, 1, 12600000
    ),
    end = c(
      121600000, 248956422, 92700000, 242193529, 90000000, 198295559, 49000000, 190214555,
      47800000, 181538259, 59000000, 170805979, 59100000, 159345973, 44300000, 145138636,
      47500000, 138394717, 39000000, 133797422, 52700000, 135086622, 35900000, 133275309,
      16700000, 114364328, 16200000, 107043718, 18100000, 101991189, 36900000, 90338345,
      25700000, 83257441, 16500000, 80373285, 25300000, 58617616, 26900000, 64444167,
      11100000, 46709983, 14000000, 50818468, 59000000, 156040895, 11600000, 57227415
    ),
    stringsAsFactors = FALSE
  )
}

#' @title Assign chromosome arms to CNV bins
#'
#' @description
#'
#' Map CNV bin midpoints to p/q arms using boundary definitions.
#'
#' @param chrom character vector; chromosome labels.
#' @param pos numeric vector; positions (e.g., bin midpoints).
#' @param arm_boundaries data.frame; must contain `chrom`, `arm`, `start`, `end`.
#' @return character vector of arm labels ("p"/"q") or NA.
#' @examples
#' bounds <- data.frame(chrom = c("chr1", "chr1"), arm = c("p", "q"),
#'                      start = c(1, 125e6), end = c(124e6, 249e6))
#' .assign_cnv_bin_arms(c("chr1", "chr1"), c(1e6, 200e6), bounds)
#' @export
.assign_cnv_bin_arms <- function(chrom, pos, arm_boundaries) {
  .validate_character_vec(as.character(chrom), "chrom", allow_empty = TRUE)
  if (!is.numeric(pos)) stop("pos must be numeric.", call. = FALSE)
  if (!is.null(arm_boundaries) && !is.data.frame(arm_boundaries)) {
    stop("arm_boundaries must be a data.frame.", call. = FALSE)
  }
  arm_label <- rep(NA_character_, length(pos))
  if (is.null(arm_boundaries) || !nrow(arm_boundaries)) return(arm_label)

  chrom_norm <- .normalize_chr_name(chrom)
  arm_boundaries$chrom <- .normalize_chr_name(arm_boundaries$chrom)

  keep_pos <- is.finite(pos)
  for (chr in unique(chrom_norm[!is.na(chrom_norm) & keep_pos])) {
    idx_chr <- which(chrom_norm == chr & keep_pos)
    if (!length(idx_chr)) next
    sub <- arm_boundaries[arm_boundaries$chrom == chr, , drop = FALSE]
    if (!nrow(sub)) next
    for (k in seq_len(nrow(sub))) {
      hit <- idx_chr[pos[idx_chr] >= sub$start[k] & pos[idx_chr] <= sub$end[k]]
      if (length(hit)) arm_label[hit] <- sub$arm[k]
    }
  }
  arm_label
}

#' @title Compute arm-level copy number summaries
#'
#' @description
#'
#' Aggregate per-bin copy number to chromosome arms using median per arm.
#'
#' @param copy_number_full matrix-like; bin-by-cell copy number matrix.
#' @param rd_cnv data.frame or DataFrame; CNV rowData with CHROM/START/END.
#' @param col_data data.frame or DataFrame; colData for the resulting object.
#' @param arm_boundaries data.frame or NULL; custom arm boundaries.
#' @return SummarizedExperiment with a `copy_number` assay per chromosome arm, or
#'   NULL if required columns are missing.
#' @examples
#' cn <- matrix(2, nrow = 2, ncol = 2)
#' rd <- data.frame(CHROM = c("chr1", "chr1"), START = c(1, 100), END = c(50, 150))
#' cd <- data.frame(row.names = c("cell1", "cell2"))
#' .compute_arm_level_cn(cn, rd, cd)
#' @export
.compute_arm_level_cn <- function(copy_number_full, rd_cnv, col_data, arm_boundaries = NULL) {
  .validate_matrixlike(copy_number_full, "copy_number_full")
  if (!is.data.frame(rd_cnv) && !inherits(rd_cnv, "DataFrame")) {
    stop("rd_cnv must be a data.frame/DataFrame.", call. = FALSE)
  }
  if (!is.data.frame(col_data) && !inherits(col_data, "DataFrame")) {
    stop("col_data must be a data.frame/DataFrame.", call. = FALSE)
  }
  chr_col <- .resolve_colname(rd_cnv, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
  start_col <- .resolve_colname(rd_cnv, c("START", "startPos", "start", "start_pos"), error_if_missing = FALSE)
  end_col <- .resolve_colname(rd_cnv, c("END", "endPos", "end", "end_pos"), error_if_missing = FALSE)
  if (is.null(chr_col) || is.null(start_col) || is.null(end_col)) {
    warning("CNV rowData missing CHROM/start/end columns; skipping arm-level CN storage.", call. = FALSE)
    return(NULL)
  }

  chrom <- rd_cnv[[chr_col]]
  start <- as.numeric(gsub(",", "", as.character(rd_cnv[[start_col]])))
  end <- as.numeric(gsub(",", "", as.character(rd_cnv[[end_col]])))
  pos <- (start + end) / 2

  if (is.null(arm_boundaries)) {
    arm_boundaries <- .cnv_arm_boundaries_hg38()
  } else if (!is.data.frame(arm_boundaries) || !all(c("chrom", "arm", "start", "end") %in% colnames(arm_boundaries))) {
    warning("arm_boundaries must have columns chrom, arm, start, end; skipping arm-level CN storage.", call. = FALSE)
    return(NULL)
  }
  arm_boundaries$chrom <- .normalize_chr_name(arm_boundaries$chrom)
  chrom_norm <- .normalize_chr_name(chrom)

  arm_label <- .assign_cnv_bin_arms(chrom_norm, pos, arm_boundaries)
  arm_ids <- ifelse(is.na(arm_label), NA_character_, paste0(chrom_norm, arm_label))

  arm_order <- paste0(arm_boundaries$chrom, arm_boundaries$arm)
  arm_ids_keep <- arm_order[arm_order %in% arm_ids]
  if (!length(arm_ids_keep)) {
    warning("No CNV bins mapped to chromosome arms; skipping arm-level CN storage.", call. = FALSE)
    return(NULL)
  }

  if (any(is.na(arm_ids))) {
    warning("Some CNV bins could not be assigned to an arm; they will be excluded from arm-level CN.", call. = FALSE)
  }

  arm_cn <- matrix(NA_real_, nrow = length(arm_ids_keep), ncol = ncol(copy_number_full),
                   dimnames = list(arm_ids_keep, colnames(copy_number_full)))
  for (i in seq_along(arm_ids_keep)) {
    idx <- which(arm_ids == arm_ids_keep[i])
    if (length(idx)) {
      arm_cn[i, ] <- matrixStats::colMedians(copy_number_full[idx, , drop = FALSE], na.rm = TRUE)
    }
  }

  arm_meta <- arm_boundaries[match(arm_ids_keep, arm_order), , drop = FALSE]
  rownames(arm_meta) <- arm_ids_keep

  SummarizedExperiment::SummarizedExperiment(
    assays = list(copy_number = arm_cn),
    rowData = S4Vectors::DataFrame(arm_meta),
    colData = col_data
  )
}

# -------------------------
# Add GC content to altExp("CNV") rowData
# -------------------------
#' @title Add GC content to CNV altExp rowData
#'
#' @description
#'
#' Compute GC content for CNV bins and store it in `rowData` of a CNV altExp.
#'
#' @param sce SingleCellExperiment; must contain CNV altExp with CHROM/START/END
#'   columns in its rowData.
#' @param bsgenome BSgenome; genome used to compute GC content.
#' @param cnv_altExp_name character(1); altExp name (default "CNV").
#' @param rowData_chr_col character vector; chromosome column candidates.
#' @param rowData_start_col character vector; start column candidates.
#' @param rowData_end_col character vector; end column candidates.
#' @param new_gc_col_name character(1); name for GC content column.
#' @param verbose logical(1); whether to emit progress messages.
#' @return SingleCellExperiment with updated CNV rowData.
#' @details Adds/overwrites `new_gc_col_name` in `rowData(altExp(sce, cnv_altExp_name))`.
#' @examples
#' \dontrun{
#' # Requires BSgenome and a SCE with CNV altExp rowData CHROM/START/END.
#' sce <- add_gc_content_to_cnv(sce)
#' }
#' @export
add_gc_content_to_cnv <- function(sce,
                                  bsgenome = BSgenome.Hsapiens.UCSC.hg38,
                                  cnv_altExp_name = "CNV",
                                  rowData_chr_col = c("CHROM", "chr", "chrom"),
                                  rowData_start_col = c("START", "startPos", "start_pos"),
                                  rowData_end_col = c("END", "endPos", "end_pos"),
                                  new_gc_col_name = "gc_content",
                                  verbose = TRUE) {

  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "BSgenome.Hsapiens.UCSC.hg38",
                  "GenomeInfoDb", "GenomicRanges", "Biostrings", "IRanges"), attach = TRUE)

  .validate_sce(sce, "add_gc_content_to_cnv")
  .validate_character_scalar(cnv_altExp_name, "cnv_altExp_name")
  .validate_character_vec(rowData_chr_col, "rowData_chr_col")
  .validate_character_vec(rowData_start_col, "rowData_start_col")
  .validate_character_vec(rowData_end_col, "rowData_end_col")
  .validate_character_scalar(new_gc_col_name, "new_gc_col_name")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (!cnv_altExp_name %in% SingleCellExperiment::altExpNames(sce)) stop(sprintf("altExp '%s' not found.", cnv_altExp_name))
  if (!inherits(bsgenome, "BSgenome")) stop("'bsgenome' must be a BSgenome object.")

  cnv_sce <- SingleCellExperiment::altExp(sce, cnv_altExp_name)
  cnv_rd  <- SummarizedExperiment::rowData(cnv_sce)
  rowData_chr_col <- .resolve_colname(cnv_rd, rowData_chr_col)
  rowData_start_col <- .resolve_colname(cnv_rd, rowData_start_col)
  rowData_end_col <- .resolve_colname(cnv_rd, rowData_end_col)

  if (new_gc_col_name %in% colnames(cnv_rd)) {
    warning(sprintf("GC column '%s' already exists; overwriting.", new_gc_col_name))
  }

  .vmsg(verbose, sprintf("Calculating GC content for altExp '%s'...", cnv_altExp_name))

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

  # Standardize seqnames to UCSC without relying on Seqinfo/GenomeInfoDb generics (conflicts)
  valid_bs <- tryCatch(
    BSgenome::seqnames(bsgenome),
    error = function(e) GenomeInfoDb::seqnames(bsgenome)
  )
  seqs <- as.character(gr@seqnames)
  orig_lvls <- unique(seqs)
  map <- tryCatch(GenomeInfoDb::mapSeqlevels(orig_lvls, style = "UCSC"), error = function(e) NULL)
  if (is.null(map)) {
    warning("Could not map seqlevels to UCSC style. Proceeding with original names; ensure they match BSgenome.")
    map <- setNames(orig_lvls, orig_lvls)
  } else {
    names(map) <- orig_lvls
  }
  if (length(map)) {
    hit <- seqs %in% names(map)
    seqs[hit] <- map[seqs[hit]]
  }
  keep <- seqs %in% valid_bs
  if (!any(keep)) stop("No chromosome names mapped to valid BSgenome seqnames.")
  if (!all(keep)) {
    gr <- gr[keep]
    seqs <- seqs[keep]
  }
  gr@seqnames <- S4Vectors::Rle(factor(seqs, levels = unique(seqs)))

  seqinfo_obj <- tryCatch(BSgenome::seqinfo(bsgenome), error = function(e) NULL)
  if (is.null(seqinfo_obj)) stop("Failed to retrieve seqinfo from BSgenome object.")
  sl <- as.numeric(GenomeInfoDb::seqlengths(seqinfo_obj))
  names(sl) <- names(GenomeInfoDb::seqlengths(seqinfo_obj))
  seq_lengths <- sl[seqs]
  if (all(is.na(seq_lengths))) {
    seqs_alt <- ifelse(grepl("^chr", seqs), sub("^chr", "", seqs), paste0("chr", seqs))
    seq_lengths <- sl[seqs_alt]
    if (!all(is.na(seq_lengths))) {
      seqs <- seqs_alt
      gr@seqnames <- S4Vectors::Rle(factor(seqs, levels = unique(seqs)))
    }
  }
  if (any(is.na(seq_lengths))) {
    bad <- is.na(seq_lengths)
    warning(sprintf("Dropping %d ranges with missing chromosome lengths.", sum(bad)), call. = FALSE)
    gr <- gr[!bad]
    seqs <- seqs[!bad]
    seq_lengths <- seq_lengths[!bad]
  }
  if (length(gr) == 0) stop("No valid genomic ranges after seqname/length filtering.")
  too_start <- IRanges::start(gr) > seq_lengths
  if (any(too_start)) {
    warning(sprintf("Dropping %d ranges with start beyond chromosome length.", sum(too_start)), call. = FALSE)
    gr <- gr[!too_start]
    seqs <- seqs[!too_start]
    seq_lengths <- seq_lengths[!too_start]
  }
  if (length(gr) == 0) stop("No valid genomic ranges after length filtering.")
  too_end <- IRanges::end(gr) > seq_lengths
  if (any(too_end)) {
    IRanges::end(gr)[too_end] <- seq_lengths[too_end]
  }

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

  .vmsg(verbose, sprintf("Assigned GC for %d/%d bins (may include NAs where sequence invalid).",
                         sum(!is.na(gc_full)), length(gc_full)))
  sce
}

# -------------------------
# CNV calculation with optional GC correction (sparse-safe)
# -------------------------
#' @title Calculate single-cell CNV profiles (paper method, centered)
#'
#' @description
#'
#' Perform per-sample normalization of CNV read counts, derive relative ploidy,
#' log2 ratios, and copy number, and store results in CNV altExp assays.
#'
#' @param sce SingleCellExperiment; must include a CNV altExp with a counts assay
#'   (default candidates: `counts` or `read_counts`) and colData columns for
#'   sample and cell type annotations.
#' @param cnv_altExp_name character(1); altExp name holding CNV counts.
#' @param counts_assay character vector; candidate assay names in CNV altExp.
#' @param sample_col character vector; candidate colData column names for sample IDs.
#' @param ref_col_norm character vector; candidate colData column indicating reference cells.
#' @param ref_val_norm character(1); value in `ref_col_norm` denoting reference.
#' @param cell_type_col character vector; candidate colData column with cell type labels.
#' @param excluded_cell_type character(1); label to exclude from algorithmic refs.
#' @param min_ref_cells integer(1); minimum annotated reference cells.
#' @param allow_algorithmic_ref logical(1); allow algorithmic reference selection.
#' @param min_algo_ref_cells integer(1); minimum cells for algorithmic reference.
#' @param algo_fraction_quiet numeric(1); fraction of low-MAD cells to pick.
#' @param min_lib_size_for_norm numeric(1); minimum CNV library size per cell.
#' @param perform_gc_correction logical(1); apply GC correction (default TRUE).
#'   It may significantly increase analysis time; disable with
#'   `perform_gc_correction = FALSE`.
#' @param gc_col character(1); CNV rowData GC column used when GC correction is on.
#' @param loess_span numeric(1); loess span for GC correction.
#' @param min_bins_for_loess integer(1); minimum bins for GC loess fit.
#' @param cn_cap numeric(1); upper cap for copy number values.
#' @param cn_floor numeric(1); lower floor for copy number values.
#' @param na_cn_value numeric(1); value to use for missing CNs.
#' @param center_log2ratio logical(1); center log2 ratios using reference cells.
#' @param store_arm_level logical(1); store arm-level CN in `arm_altExp_name`.
#' @param arm_altExp_name character(1); altExp name for arm-level CN.
#' @param arm_boundaries data.frame or NULL; custom arm boundaries. When NULL,
#'   the built-in hg38 table is used and the object's recorded genome build must
#'   be hg38.
#' @param verbose logical(1); whether to emit progress messages.
#' @return SingleCellExperiment with updated CNV altExp assays.
#' @details Adds assays `doubly_normalized`, `relative_ploidy`, `log2ratio`, and
#'   `copy_number` to `altExp(sce, cnv_altExp_name)`. When `store_arm_level` is
#'   TRUE and CNV rowData contains CHROM/START/END, adds `altExp(sce, arm_altExp_name)`
#'   with arm-level `copy_number`. Updates `metadata(sce)$CNV_processing` with
#'   reference selection and parameter info.
#'
#'   Arm assignment uses hardcoded hg38 boundaries, so when `store_arm_level` is
#'   TRUE and `arm_boundaries` is NULL this errors if
#'   `metadata(sce)$genome_build` records a build other than hg38 - hg19 bin
#'   coordinates would otherwise be placed on the wrong arms. Bin-level CN does
#'   not depend on the genome build, so `store_arm_level = FALSE` and
#'   user-supplied `arm_boundaries` both bypass the check. Lift coordinates over
#'   with `standardize_sce_variants_to_hg38()`, which lifts the CNV altExp
#'   alongside the variants.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("SummarizedExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE) &&
#'     requireNamespace("matrixStats", quietly = TRUE)) {
#'   cnv_counts <- matrix(1, nrow = 2, ncol = 2)
#'   cnv_se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(read_counts = cnv_counts),
#'     rowData = S4Vectors::DataFrame(CHROM = c("chr1", "chr1"),
#'                                    START = c(1, 100),
#'                                    END = c(50, 150)),
#'     colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2"))
#'   )
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = matrix(0, 1, 2)),
#'     colData = S4Vectors::DataFrame(
#'       sample = c("S1", "S1"),
#'       cell_classification = c("reference", "tumor"),
#'       row.names = c("cell1", "cell2")
#'     )
#'   )
#'   SingleCellExperiment::altExp(sce, "CNV") <- cnv_se
#'   calculate_SC_CN_PaperMethod_Centered(sce, counts_assay = "read_counts")
#' }
#' @export
calculate_SC_CN_PaperMethod_Centered <- function(sce,
                                                 cnv_altExp_name = "CNV",
                                                 counts_assay = c("counts", "read_counts"),
                                                 sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
                                                 ref_col_norm = c("cell_classification", "cell_class", "Cell_Classification"),
                                                 ref_val_norm = "reference",
                                                 cell_type_col = c("cell_classification", "cell_class", "Cell_Classification"),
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
                                                 center_log2ratio = TRUE,
                                                 store_arm_level = TRUE,
                                                 arm_altExp_name = "CNV_arm",
                                                 arm_boundaries = NULL,
                                                 verbose = TRUE) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "matrixStats"), attach = TRUE)

  .validate_sce(sce, "calculate_SC_CN_PaperMethod_Centered")
  .validate_character_scalar(cnv_altExp_name, "cnv_altExp_name")
  .validate_character_vec(counts_assay, "counts_assay")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_vec(ref_col_norm, "ref_col_norm")
  .validate_character_vec(cell_type_col, "cell_type_col")
  .validate_character_scalar(excluded_cell_type, "excluded_cell_type", allow_empty = TRUE)
  .validate_integer_scalar(min_ref_cells, "min_ref_cells", min = 0)
  .validate_logical_scalar(allow_algorithmic_ref, "allow_algorithmic_ref")
  .validate_integer_scalar(min_algo_ref_cells, "min_algo_ref_cells", min = 0)
  .validate_numeric_scalar(algo_fraction_quiet, "algo_fraction_quiet", min = 0, max = 1)
  .validate_numeric_scalar(min_lib_size_for_norm, "min_lib_size_for_norm", min = 0)
  .validate_logical_scalar(perform_gc_correction, "perform_gc_correction")
  .validate_character_scalar(gc_col, "gc_col")
  .validate_numeric_scalar(loess_span, "loess_span", min = 0, max = 1)
  .validate_integer_scalar(min_bins_for_loess, "min_bins_for_loess", min = 0)
  .validate_numeric_scalar(cn_cap, "cn_cap", min = 0)
  .validate_numeric_scalar(cn_floor, "cn_floor", min = 0)
  .validate_logical_scalar(center_log2ratio, "center_log2ratio")
  .validate_logical_scalar(store_arm_level, "store_arm_level")
  .validate_character_scalar(arm_altExp_name, "arm_altExp_name")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  # Arm-level CN is assigned using hardcoded hg38 arm boundaries, so hg19 bin
  # coordinates would be placed on the wrong arms. Only guard when those
  # built-in boundaries are actually going to be used: bin-level CN is derived
  # from per-amplicon counts and does not depend on the genome build, and a user
  # supplying their own `arm_boundaries` has taken responsibility for the match.
  if (isTRUE(store_arm_level) && is.null(arm_boundaries)) {
    .assert_genome_build(
      sce, "hg38", "calculate_SC_CN_PaperMethod_Centered",
      "the built-in arm boundary table (.cnv_arm_boundaries_hg38)"
    )
  }

  if (!inherits(sce, "SingleCellExperiment")) stop("Input 'sce' must be a SingleCellExperiment.")
  if (!cnv_altExp_name %in% SingleCellExperiment::altExpNames(sce)) stop(sprintf("AltExp '%s' not found.", cnv_altExp_name))
  cd <- SummarizedExperiment::colData(sce)
  sample_col <- .resolve_colname(cd, sample_col)
  ref_col_norm <- .resolve_colname(cd, ref_col_norm)
  cell_type_col <- .resolve_colname(cd, cell_type_col)

  cnv_sce_all <- SingleCellExperiment::altExp(sce, cnv_altExp_name)
  counts_name <- .resolve_assay_name(cnv_sce_all, counts_assay, error_if_missing = FALSE)
  if (is.null(counts_name)) stop(sprintf("Counts assay not found in altExp '%s'.", cnv_altExp_name))
  if (nrow(cnv_sce_all) == 0 || ncol(cnv_sce_all) == 0) stop("CNV altExp has zero rows or columns.")

  rd_cnv <- SummarizedExperiment::rowData(cnv_sce_all)
  if (isTRUE(perform_gc_correction) && !gc_col %in% colnames(rd_cnv)) {
    .vmsg(verbose, sprintf("GC column '%s' missing; computing GC content.", gc_col))
    sce <- add_gc_content_to_cnv(
      sce,
      cnv_altExp_name = cnv_altExp_name,
      new_gc_col_name = gc_col,
      verbose = verbose
    )
    cnv_sce_all <- SingleCellExperiment::altExp(sce, cnv_altExp_name)
    rd_cnv <- SummarizedExperiment::rowData(cnv_sce_all)
  }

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

  .vmsg(verbose, sprintf("Starting CNV calculation (Centered=%s) for %d samples...", center_log2ratio, length(samples)))

  for (samp in samples) {
    .vmsg(verbose, sprintf("\nProcessing sample: %s", samp))
    idx_cols <- which(cd[[sample_col]] == samp & !is.na(cd[[sample_col]]))
    if (length(idx_cols) == 0) { ref_info[[samp]] <- "Skipped (No Cells)"; gc_correction_status[[samp]] <- "Skipped"; next }

    sce_s    <- sce[, idx_cols, drop = FALSE]
    cnv_sce  <- SingleCellExperiment::altExp(sce_s, cnv_altExp_name)
    if (is.null(.resolve_assay_name(cnv_sce, counts_assay, error_if_missing = FALSE))) { ref_info[[samp]] <- "Skipped (No Counts)"; gc_correction_status[[samp]] <- "Skipped"; next }

    cnv_counts_raw <- SummarizedExperiment::assay(cnv_sce, counts_name)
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
.vmsg(verbose, "\nCombining results into main SCE object...")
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

  if (isTRUE(store_arm_level)) {
    arm_se <- .compute_arm_level_cn(copy_number_full, SummarizedExperiment::rowData(cnv_final), SummarizedExperiment::colData(sce), arm_boundaries = arm_boundaries)
    if (!is.null(arm_se)) {
      SingleCellExperiment::altExp(sce, arm_altExp_name) <- arm_se
    }
  }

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
    center_log2ratio = center_log2ratio,
    store_arm_level = store_arm_level,
    arm_altExp_name = arm_altExp_name
  )

.vmsg(verbose, "\nFinal assays in altExp '", cnv_altExp_name, "': ",
      paste(SummarizedExperiment::assayNames(SingleCellExperiment::altExp(sce, cnv_altExp_name)), collapse = ", "))
  sce
}
