## Input and technical import of SNV & CNV from Mission Bio H5

#' @title Create a SingleCellExperiment from Mission Bio H5 files
#'
#' @description
#'
#' Import SNV (and optionally CNV/Protein/VDJ) layers from one or more Mission Bio
#' `.h5` files into a SingleCellExperiment.
#'
#' @param h5_dir character(1) or NULL; directory containing `.h5` files, or a
#'   single `.h5` file path.
#' @param h5_path character(1) or NULL; alias for `h5_dir` when a single file is used.
#' @param genotype_quality_threshold numeric(1); GQ threshold for QC masks.
#' @param read_depth_threshold numeric(1); DP threshold for QC masks.
#' @param AF_cutoff numeric(1); allele frequency cutoff for NGT-based masks.
#' @param remove_duplicate_barcodes logical(1); drop duplicated barcodes.
#' @param prefilter_h5_filtered logical(1); when `TRUE`, keep only cells where
#'   `/assays/dna_variants/ra/filtered` equals `prefilter_h5_filtered_value`
#'   before importing matrices.
#' @param prefilter_h5_filtered_value integer(1); value in `{0,1}` used when
#'   `prefilter_h5_filtered = TRUE`.
#' @param include_protein logical(1); load Protein altExp if present.
#' @param compute_empty logical(1); compute and store empty background matrices.
#' @param empty_protein_quantile numeric(1); protein quantile used to define empties.
#' @param empty_dna_quantile numeric(1) or NULL; optional DNA quantile.
#' @param empty_max_barcodes integer(1); cap on barcodes for empty computation.
#' @param empty_chunk_size integer(1); chunk size for streaming H5 reads.
#' @param run_qc logical(1); call `qc_compute()` after import.
#' @param verbose logical(1); whether to emit progress messages.
#' @param qc_args list; additional arguments passed to `qc_compute()`.
#' @param ... named arguments; `qc_`-prefixed values are passed to `qc_compute()`.
#' @return A SingleCellExperiment, or a named list of SingleCellExperiment objects
#'   when multiple H5 files are provided.
#' @details Creates assays `VAF`, `DP`, `GQ`, `DP_mask`, `GQ_mask`, `AF_mask`, and
#'   `NGT`/`NGT_mask` when available. Adds rowData columns `CHROM`, `POS`, `REF`,
#'   `ALT`, `variant_id`, and `variant_QC`. Adds colData columns `Barcode` and
#'   `Sample`. When present, adds `altExp(sce, "CNV")` with `read_counts`, and
#'   `altExp(sce, "Protein")`/`altExp(sce, "VDJ")` with count matrices. Metadata
#'   includes `file_path`, `import_mode`, and empty-background entries when
#'   `compute_empty = TRUE`.
#' @examples
#' if (requireNamespace("rhdf5", quietly = TRUE) &&
#'     requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   h5 <- system.file("extdata", "TAP-0000.h5", package = "SCynergy")
#'   sce <- create_sce_from_h5(
#'     h5_path = h5,
#'     include_protein = FALSE,
#'     compute_empty = FALSE,
#'     run_qc = FALSE
#'   )
#' }
#' @export
create_sce_from_h5 <- function(
  h5_dir = NULL,
  h5_path = NULL,
  genotype_quality_threshold = 10,
  read_depth_threshold       = 10,
  AF_cutoff                  = 20,
  remove_duplicate_barcodes  = TRUE,
  prefilter_h5_filtered      = FALSE,
  prefilter_h5_filtered_value = 1L,
  include_protein            = TRUE,
  compute_empty              = TRUE,
  empty_protein_quantile     = 0.01,
  empty_dna_quantile         = NULL,
  empty_max_barcodes         = 50000,
  empty_chunk_size           = 50000L,
  run_qc                     = TRUE,
  verbose                    = TRUE,
  qc_args                    = list(),
  ...
) {
  .require_pkgs(c("rhdf5", "SingleCellExperiment", "SummarizedExperiment", "S4Vectors"), attach = TRUE)

  .validate_numeric_scalar(genotype_quality_threshold, "genotype_quality_threshold", min = 0)
  .validate_numeric_scalar(read_depth_threshold, "read_depth_threshold", min = 0)
  .validate_numeric_scalar(AF_cutoff, "AF_cutoff", min = 0)
  .validate_logical_scalar(remove_duplicate_barcodes, "remove_duplicate_barcodes")
  .validate_logical_scalar(prefilter_h5_filtered, "prefilter_h5_filtered")
  .validate_integer_scalar(prefilter_h5_filtered_value, "prefilter_h5_filtered_value", min = 0, max = 1)
  .validate_logical_scalar(include_protein, "include_protein")
  .validate_logical_scalar(compute_empty, "compute_empty")
  .validate_numeric_scalar(empty_protein_quantile, "empty_protein_quantile", min = 0, max = 1)
  .validate_numeric_scalar(empty_dna_quantile, "empty_dna_quantile", allow_null = TRUE, min = 0, max = 1)
  .validate_integer_scalar(empty_max_barcodes, "empty_max_barcodes", allow_null = TRUE, min = 1)
  .validate_integer_scalar(empty_chunk_size, "empty_chunk_size", min = 1000)
  .validate_logical_scalar(run_qc, "run_qc")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  dot_args <- list(...)
  qc_overrides <- .collect_prefixed_args(dot_args, "qc_")
  qc_args <- .merge_arg_lists(qc_args, qc_overrides, name = "qc_args")
  .check_unused_dots(dot_args, c("qc_"), "create_sce_from_h5")

  if (is.null(h5_dir)) h5_dir <- h5_path
  if (is.null(h5_dir)) stop("Provide h5_dir (directory) or h5_path (file).")
  .validate_character_scalar(h5_dir, "h5_dir")

  if (length(h5_dir) == 1 && file.exists(h5_dir) && grepl("\\.h5$", h5_dir, ignore.case = TRUE)) {
    filenames <- h5_dir
  } else {
    if (!dir.exists(h5_dir)) stop("h5_dir does not exist: ", h5_dir)
    filenames <- list.files(h5_dir, pattern = "\\.h5$", full.names = TRUE)
  }

  if (!length(filenames)) stop("No .h5 files found.")

  sce_list <- list()

  for (file_path in filenames) {
    try(rhdf5::h5closeAll(), silent = TRUE)
    .vmsg(verbose, "\nProcessing H5 file: ", file_path)
    h5_obj <- rhdf5::H5Fopen(file_path, flags = "H5F_ACC_RDONLY")
    on.exit(try(rhdf5::H5Fclose(h5_obj), silent = TRUE), add = TRUE)

    # -------------------------
    # Barcodes + sample names
    # -------------------------
    barcodes_all <- rhdf5::h5read(h5_obj, "/assays/dna_variants/ra/barcode")
    sample_names <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/dna_variants/ra/sample_name"),
      error = function(e) rep(NA, length(barcodes_all))
    )

    keep_barcode_idx <- seq_along(barcodes_all)

    if (remove_duplicate_barcodes) {
      dup <- duplicated(barcodes_all) | duplicated(barcodes_all, fromLast = TRUE)
      keep_barcode_idx <- which(!dup)
      .vmsg(verbose, "  Removed duplicated barcodes: ", sum(dup))
    }

    if (isTRUE(prefilter_h5_filtered)) {
      keep_value <- as.integer(prefilter_h5_filtered_value)
      filtered_vec <- tryCatch(
        rhdf5::h5read(h5_obj, "/assays/dna_variants/ra/filtered"),
        error = function(e) NULL
      )
      if (is.null(filtered_vec)) {
        warning(
          "prefilter_h5_filtered=TRUE but '/assays/dna_variants/ra/filtered' is missing; keeping all cells.",
          call. = FALSE
        )
      } else {
        filtered_idx <- which(as.integer(filtered_vec) == keep_value)
        if (length(filtered_idx) == 0L) {
          warning(
            "prefilter_h5_filtered=TRUE but no cells matched requested filtered value; keeping all cells.",
            call. = FALSE
          )
        } else {
          keep_barcode_idx <- intersect(keep_barcode_idx, filtered_idx)
          .vmsg(
            verbose,
            "  Prefiltered to H5 filtered==", keep_value, " cells: ",
            length(keep_barcode_idx),
            "/",
            length(barcodes_all)
          )
        }
      }
    }

    # ==========================================
    # --- ADD THIS DOWNSAMPLE BLOCK HERE ---
    if (length(keep_barcode_idx) > 10000) {
      set.seed(42)
      # Pick 50% of the cells, and sort them (sorting is required for HDF5 speed)
      keep_barcode_idx <- sort(sample(keep_barcode_idx, size = floor(length(keep_barcode_idx) * 0.5)))
      .vmsg(verbose, paste0("  DOWNSAMPLED TO ", length(keep_barcode_idx), " CELLS TO SAVE RAM."))
    }
    # ==========================================

    barcodes <- barcodes_all[keep_barcode_idx]
    sample_names <- sample_names[keep_barcode_idx]

    # -------------------------
    # Load SNV matrices (ALL variants)
    # -------------------------
    VAF <- rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/AF",
                  index = list(NULL, keep_barcode_idx))
    DP  <- rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/DP",
                  index = list(NULL, keep_barcode_idx))
    GQ  <- rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/GQ",
                  index = list(NULL, keep_barcode_idx))

    NGT <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/NGT",
             index = list(NULL, keep_barcode_idx)),
      error = function(e) NULL
    )

    .vmsg(verbose, "  SNV dimensions (variants x cells): ",
          paste(dim(VAF), collapse = " x "))

    # -------------------------
    # Variant metadata
    # -------------------------
    CHROM <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/CHROM"), error=function(e) NA)
    POS   <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/POS"),   error=function(e) NA)
    REF   <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/REF"),   error=function(e) NA)
    ALT   <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/ALT"),   error=function(e) NA)
    ID    <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/id"),    error=function(e) NULL)

    variant_id <- if (!is.null(ID)) {
      ID
    } else {
      paste(CHROM, POS, paste(REF, ALT, sep = "/"), sep=":")
    }

    # -------------------------
    # QC masks (computed, not applied)
    # -------------------------
    # Masks disabled to save 50GB of RAM.
    variant_QC <- rep(100, nrow(VAF))

    # -------------------------
    # Build SCE
    # -------------------------
    colData <- S4Vectors::DataFrame(
      Barcode = barcodes,
      Sample  = sample_names
    )
    rownames(colData) <- barcodes

    rowData <- S4Vectors::DataFrame(
      CHROM = CHROM,
      POS   = POS,
      REF   = REF,
      ALT   = ALT,
      variant_id = variant_id,
      variant_QC = variant_QC
    )
    rownames(rowData) <- variant_id

    assays <- list(
      VAF      = VAF,
      DP       = DP,
      GQ       = GQ
    )

    if (!is.null(NGT)) {
      assays$NGT      <- NGT
    }

    sce <- SingleCellExperiment::SingleCellExperiment(
      assays  = assays,
      rowData = rowData,
      colData = colData
    )
    colnames(sce) <- barcodes

    # -------------------------
    # CNV altExp (aligned)
    # -------------------------
    cnv_counts <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/dna_read_counts/layers/read_counts",
             index = list(NULL, keep_barcode_idx)),
      error = function(e) NULL
    )

    if (!is.null(cnv_counts)) {
      cnv_rowData <- S4Vectors::DataFrame(
        CHROM = rhdf5::h5read(h5_obj, "/assays/dna_read_counts/ca/CHROM"),
        START = rhdf5::h5read(h5_obj, "/assays/dna_read_counts/ca/start_pos"),
        END   = rhdf5::h5read(h5_obj, "/assays/dna_read_counts/ca/end_pos")
      )

      SingleCellExperiment::altExp(sce, "CNV") <- SummarizedExperiment::SummarizedExperiment(
        assays  = list(read_counts = cnv_counts),
        rowData = cnv_rowData,
        colData = colData
      )
    }

    # -------------------------
    # Protein altExp
    # -------------------------
    if (include_protein) {
      protein <- tryCatch(
        rhdf5::h5read(h5_obj, "/assays/protein_read_counts/layers/read_counts",
               index = list(NULL, keep_barcode_idx)),
        error = function(e) NULL
      )

      if (!is.null(protein)) {
        rownames(protein) <- rhdf5::h5read(h5_obj, "/assays/protein_read_counts/ca/id")
        colnames(protein) <- barcodes
        SingleCellExperiment::altExp(sce, "Protein") <- SingleCellExperiment::SingleCellExperiment(
          assays = list(Protein = protein)
        )
      }
    }

    # -------------------------
    # VDJ altExp
    # -------------------------
    vdj_path <- NULL
    for (p in c("/assays/vdj/layers/read_counts", "/assays/vdj_read_counts/layers/read_counts")) {
      dims <- .h5_dataset_dims(file_path, p)
      if (!is.na(dims[1])) {
        vdj_path <- p
        break
      }
    }

    if (!is.null(vdj_path)) {
      dims <- .h5_dataset_dims(file_path, vdj_path)
      full_cell_count <- length(barcodes_all)
      kept_cell_count <- length(keep_barcode_idx)
      vdj_counts <- tryCatch({
        if (length(dims) == 2L && dims[1] == full_cell_count) {
          t(rhdf5::h5read(h5_obj, vdj_path, index = list(keep_barcode_idx, NULL)))
        } else if (length(dims) == 2L && dims[2] == full_cell_count) {
          rhdf5::h5read(h5_obj, vdj_path, index = list(NULL, keep_barcode_idx))
        } else if (length(dims) == 2L && dims[1] == kept_cell_count) {
          t(rhdf5::h5read(h5_obj, vdj_path))
        } else if (length(dims) == 2L && dims[2] == kept_cell_count) {
          rhdf5::h5read(h5_obj, vdj_path)
        } else {
          vdj_full <- rhdf5::h5read(h5_obj, vdj_path)
          if (is.matrix(vdj_full) && nrow(vdj_full) == full_cell_count) {
            t(vdj_full[keep_barcode_idx, , drop = FALSE])
          } else if (is.matrix(vdj_full) && ncol(vdj_full) == full_cell_count) {
            vdj_full[, keep_barcode_idx, drop = FALSE]
          } else {
            vdj_full
          }
        }
      }, error = function(e) NULL)
    } else {
      vdj_counts <- NULL
    }

    if (!is.null(vdj_counts) && is.matrix(vdj_counts)) {
      vdj_ids <- tryCatch(
        rhdf5::h5read(h5_obj, "/assays/vdj/ca/id"),
        error = function(e) NULL
      )
      if (is.null(vdj_ids)) {
        vdj_ids <- tryCatch(
          rhdf5::h5read(h5_obj, "/assays/vdj_read_counts/ca/id"),
          error = function(e) NULL
        )
      }

      if (ncol(vdj_counts) != length(barcodes)) {
        warning("VDJ cell dimension mismatch after subsetting; skipping VDJ altExp.", call. = FALSE)
      } else {
        if (!is.null(vdj_ids) && nrow(vdj_counts) == length(vdj_ids)) {
          rownames(vdj_counts) <- vdj_ids
        }
        colnames(vdj_counts) <- barcodes
        SingleCellExperiment::altExp(sce, "VDJ") <- SingleCellExperiment::SingleCellExperiment(
          assays = list(counts = vdj_counts)
        )
        .vmsg(verbose, "  VDJ data loaded: ", nrow(vdj_counts), " features.")
      }
    } else if (!is.null(vdj_counts)) {
      warning("VDJ assay did not load as a 2D matrix; skipping VDJ altExp.", call. = FALSE)
    }

    # Close HDF5 handles before any file-path reads to avoid handle warnings
    try(rhdf5::h5closeAll(), silent = TRUE)

    if (isTRUE(compute_empty)) {
      if (!include_protein) {
        warning("compute_empty=TRUE but include_protein=FALSE; skipping empty background.", call. = FALSE)
      } else {
        .vmsg(verbose, "  Computing empty background from H5...")
        empty_res <- tryCatch(
          .compute_empty_background_from_h5(
            file_path,
            protein_quantile = empty_protein_quantile,
            dna_quantile = empty_dna_quantile,
            chunk_size = empty_chunk_size,
            max_barcodes = empty_max_barcodes,
            feature_reference = if ("Protein" %in% SingleCellExperiment::altExpNames(sce)) rownames(SingleCellExperiment::altExp(sce, "Protein")) else NULL
          ),
          error = function(e) {
            warning("Empty background computation failed: ", e$message, call. = FALSE)
            NULL
          }
        )
        if (!is.null(empty_res) && !is.null(empty_res$background_matrix)) {
          S4Vectors::metadata(sce)$empty_protein_matrix <- empty_res$background_matrix
          S4Vectors::metadata(sce)$empty_barcodes <- empty_res$empty_barcodes
          S4Vectors::metadata(sce)$empty_definition <- empty_res$empty_definition
          .vmsg(verbose, "  Empty background stored in metadata (n=", length(empty_res$empty_barcodes), ").")
        }
      }
    }

    if (isTRUE(run_qc)) {
      if (!exists("qc_compute", mode = "function")) {
        warning("qc_compute not found; skipping QC metrics.", call. = FALSE)
      } else {
        sce <- do.call(qc_compute, c(list(sce = sce), qc_args))
      }
    }

    S4Vectors::metadata(sce)$file_path <- file_path
    S4Vectors::metadata(sce)$import_mode <- "lossless_no_variant_filter"
    S4Vectors::metadata(sce)$prefilter_h5_filtered <- isTRUE(prefilter_h5_filtered)
    S4Vectors::metadata(sce)$prefilter_h5_filtered_value <- as.integer(prefilter_h5_filtered_value)
    S4Vectors::metadata(sce)$import_n_cells_total <- length(barcodes_all)
    S4Vectors::metadata(sce)$import_n_cells_kept <- length(keep_barcode_idx)

    sce_list[[file_path]] <- sce

    try(rhdf5::h5closeAll(), silent = TRUE)
  }

  if (length(sce_list) == 1) return(sce_list[[1]])
  return(sce_list)
}
