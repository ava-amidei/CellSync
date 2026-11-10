######################################################################
# VDJ + Protein processing
######################################################################

#' @title Build VDJ clonotype table
#'
#' @description
#'
#' Summarize dominant heavy and light chain gene combinations per cell.
#'
#' @param vdj_counts matrix-like; rows are V/D/J gene segments, columns are cells
#'   (must have rownames and colnames).
#' @param verbose logical(1); whether to emit progress messages.
#' @return data.frame with per-cell clonotype combinations and mean counts.
#' @examples
#' mat <- matrix(0, nrow = 4, ncol = 2,
#'   dimnames = list(c("IGHV1", "IGHD1", "IGHJ1", "IGKJ1"), c("cell1", "cell2")))
#' mat["IGHV1", "cell1"] <- 5
#' mat["IGHD1", "cell1"] <- 5
#' mat["IGHJ1", "cell1"] <- 5
#' mat["IGKJ1", "cell1"] <- 3
#' build_clone_table(mat)
#' @export
build_clone_table <- function(vdj_counts, verbose = TRUE) {
  .require_pkgs(c("Matrix"), attach = FALSE)
  .validate_matrixlike(vdj_counts, "vdj_counts")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  if (is.data.frame(vdj_counts)) vdj_counts <- as.matrix(vdj_counts)
  if (is.null(rownames(vdj_counts)) || is.null(colnames(vdj_counts))) {
    stop("vdj_counts must have row and column names.", call. = FALSE)
  }

  # Exclude columns that are all zeros
  nonzero_cells <- colnames(vdj_counts)[colSums(vdj_counts) != 0]
  vdj_counts <- vdj_counts[, colSums(vdj_counts) != 0, drop=FALSE]
  if (length(nonzero_cells) == 0) {
    .vmsg(verbose, "All columns have zero sums. Returning empty result.")
    return(data.frame())
  }

  # rownames for heavy and light chain
  is_IGHV <- grepl("^IGHV", rownames(vdj_counts))
  is_IGHD <- grepl("^IGHD", rownames(vdj_counts))
  is_IGHJ <- grepl("^IGHJ", rownames(vdj_counts))

  is_lightV <- grepl("^IGKV|^IGLV", rownames(vdj_counts))
  is_lightJ <- grepl("^IGKJ|^IGLJ", rownames(vdj_counts))

  # output cols
  out_cols <- c("Cell",
                "IGH1", "IGH.Counts.1", "IGL1", "IGL.Counts.1",
                "IGH2", "IGH.Counts.2", "IGL2", "IGL.Counts.2")
  results <- data.frame(matrix(NA, nrow = 0, ncol = length(out_cols)),
                        stringsAsFactors = FALSE)
  colnames(results) <- out_cols

  # Loop over each nonzero cell
  for (cell in nonzero_cells) {

    # HEAVY: V,D,J combos
    hv_genes <- rownames(vdj_counts)[is_IGHV & (vdj_counts[, cell] > 0)]
    hd_genes <- rownames(vdj_counts)[is_IGHD & (vdj_counts[, cell] > 0)]
    hj_genes <- rownames(vdj_counts)[is_IGHJ & (vdj_counts[, cell] > 0)]

    heavy_combos <- data.frame(combo = character(0), mean_count = numeric(0))
    # Build combos
    if (length(hv_genes) > 0 && length(hd_genes) > 0 && length(hj_genes) > 0) {
      for (v in hv_genes) {
        for (d in hd_genes) {
          for (j in hj_genes) {
            cV <- vdj_counts[v, cell]
            cD <- vdj_counts[d, cell]
            cJ <- vdj_counts[j, cell]
            combo_str <- paste(v, d, j, sep = "|")
            # Mean read count across the 3 heavy genes
            mc <- mean(c(cV, cD, cJ))
            heavy_combos <- rbind(heavy_combos,
                                  data.frame(combo = combo_str, mean_count = mc))
          }
        }
      }
    }
    if (nrow(heavy_combos) > 0) {
      heavy_combos <- heavy_combos[order(heavy_combos$mean_count, decreasing = TRUE), ]
    }
    # Dominant = 1, next = 2
    top_igh1    <- if (nrow(heavy_combos) >= 1) heavy_combos$combo[1] else NA
    top_igh1_ct <- if (nrow(heavy_combos) >= 1) heavy_combos$mean_count[1] else NA
    top_igh2    <- if (nrow(heavy_combos) >= 2) heavy_combos$combo[2] else NA
    top_igh2_ct <- if (nrow(heavy_combos) >= 2) heavy_combos$mean_count[2] else NA

    # LIGHT: V,J combos (K or L)
    lv_genes <- rownames(vdj_counts)[is_lightV & (vdj_counts[, cell] > 0)]
    lj_genes <- rownames(vdj_counts)[is_lightJ & (vdj_counts[, cell] > 0)]

    light_combos <- data.frame(combo = character(0), mean_count = numeric(0))
    if (length(lv_genes) > 0 && length(lj_genes) > 0) {
      for (v in lv_genes) {
        for (j in lj_genes) {
          cV <- vdj_counts[v, cell]
          cJ <- vdj_counts[j, cell]
          combo_str <- paste(v, j, sep = "|")
          # Mean read count across the 2 genes
          mc <- mean(c(cV, cJ))
          light_combos <- rbind(light_combos,
                                data.frame(combo = combo_str, mean_count = mc))
        }
      }
    }
    if (nrow(light_combos) > 0) {
      light_combos <- light_combos[order(light_combos$mean_count, decreasing = TRUE), ]
    }
    # Dominant = 1, subdominant = 2
    top_igl1    <- if (nrow(light_combos) >= 1) light_combos$combo[1] else NA
    top_igl1_ct <- if (nrow(light_combos) >= 1) light_combos$mean_count[1] else NA
    top_igl2    <- if (nrow(light_combos) >= 2) light_combos$combo[2] else NA
    top_igl2_ct <- if (nrow(light_combos) >= 2) light_combos$mean_count[2] else NA
    # Combine into one row
    new_row <- data.frame(
      Cell           = cell,
      IGH1           = top_igh1,
      IGH.Counts.1   = top_igh1_ct,
      IGL1           = top_igl1,
      IGL.Counts.1   = top_igl1_ct,
      IGH2           = top_igh2,
      IGH.Counts.2   = top_igh2_ct,
      IGL2           = top_igl2,
      IGL.Counts.2   = top_igl2_ct,
      stringsAsFactors = FALSE
    )
    results <- rbind(results, new_row)
  }

  results
}

#' @title Add VDJ clonotype annotations to colData
#'
#' @description
#'
#' Compute clonotypes from a VDJ altExp and add per-cell summaries to colData.
#'
#' @param sce SingleCellExperiment; must contain VDJ altExp with counts assay.
#' @param vdj_altExp character vector; candidate VDJ altExp names.
#' @param vdj_assay_candidates character vector; candidate assay names for VDJ counts.
#' @param sample_col_candidates character vector; candidate colData sample columns.
#' @param sample_col_out character(1); output colData column for sample names.
#' @param clonotype_freq_col character(1); colData column to store clonotype frequency.
#' @param primary_clonotype_col character(1); colData column to store primary clonotype.
#' @param vdj_chain character(1); "full" (default), "heavy", or "light" to
#'   control which clonotype is mirrored to `primary_clonotype_col` and
#'   `clonotype_freq_col` (when those are custom columns).
#' @param light_chain_only logical(1); convenience alias for `vdj_chain = "light"`.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce` (updated) and `clone_table` (data.frame).
#' @details Always adds canonical full/heavy/light VDJ columns to colData:
#'   `PrimaryClonotype`, `clonotype_freq`, `PrimaryHeavyClonotype`,
#'   `heavy_clonotype_freq`, `PrimaryLightClonotype`, and
#'   `light_clonotype_freq`. Also writes `selected_primary_clonotype`,
#'   `selected_clonotype_freq`, and `selected_vdj_chain`.
#'   If `primary_clonotype_col`/`clonotype_freq_col` are custom names, the
#'   selected chain is mirrored there for convenience.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   vdj_counts <- matrix(0, nrow = 2, ncol = 2,
#'     dimnames = list(c("IGHV1", "IGHJ1"), c("cell1", "cell2")))
#'   vdj_counts["IGHV1", "cell1"] <- 5
#'   vdj_counts["IGHJ1", "cell1"] <- 5
#'   vdj_sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = vdj_counts)
#'   )
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = matrix(0, 1, 2)),
#'     colData = S4Vectors::DataFrame(sample = c("S1", "S1"), row.names = c("cell1", "cell2"))
#'   )
#'   SingleCellExperiment::altExp(sce, "VDJ") <- vdj_sce
#'   add_vdj_to_coldata(sce)
#' }
#' @export
add_vdj_to_coldata <- function(
  sce,
  vdj_altExp = c("VDJ", "vdj"),
  vdj_assay_candidates = c("counts", "read_counts"),
  sample_col_candidates = c("Sample", "full_sample_name", "sample_name", "sample", "Sample_ID"),
  sample_col_out = "full_sample_name",
  clonotype_freq_col = "clonotype_freq",
  primary_clonotype_col = "PrimaryClonotype",
  vdj_chain = "full",
  light_chain_only = FALSE,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "dplyr", "tibble", "stringr"), attach = TRUE)
  .validate_sce(sce, "add_vdj_to_coldata")
  .validate_character_vec(vdj_altExp, "vdj_altExp")
  .validate_character_vec(vdj_assay_candidates, "vdj_assay_candidates")
  .validate_character_vec(sample_col_candidates, "sample_col_candidates")
  .validate_character_scalar(sample_col_out, "sample_col_out")
  .validate_character_scalar(clonotype_freq_col, "clonotype_freq_col")
  .validate_character_scalar(primary_clonotype_col, "primary_clonotype_col")
  .validate_character_scalar(vdj_chain, "vdj_chain")
  .validate_logical_scalar(light_chain_only, "light_chain_only")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  vdj_chain <- .resolve_vdj_chain(vdj_chain)
  if (isTRUE(light_chain_only)) {
    if (identical(vdj_chain, "heavy")) {
      stop("`light_chain_only = TRUE` cannot be combined with `vdj_chain = 'heavy'`.", call. = FALSE)
    }
    vdj_chain <- "light"
  }

  vdj_name <- .resolve_altExp_name(sce, vdj_altExp, error_if_missing = FALSE)
  if (is.null(vdj_name)) {
    warning("VDJ altExp not found; returning input SCE.", call. = FALSE)
    return(list(sce = sce, clone_table = NULL))
  }

  vdj <- SingleCellExperiment::altExp(sce, vdj_name)
  assay_name_counts <- .resolve_assay_name(vdj, vdj_assay_candidates, error_if_missing = FALSE)
  if (is.null(assay_name_counts)) {
    warning("No VDJ counts assay found; returning input SCE.", call. = FALSE)
    return(list(sce = sce, clone_table = NULL))
  }

  vdj_counts <- SummarizedExperiment::assay(vdj, assay_name_counts)
  rownames(vdj_counts) <- rownames(vdj)

  final_table <- build_clone_table(vdj_counts, verbose = verbose)

  if (nrow(final_table) == 0 || ncol(final_table) == 0) {
    final_table <- tibble::tibble(
      Cell = character(0),
      IGH1 = character(0), IGH.Counts.1 = numeric(0),
      IGL1 = character(0), IGL.Counts.1 = numeric(0),
      IGH2 = character(0), IGH.Counts.2 = numeric(0),
      IGL2 = character(0), IGL.Counts.2 = numeric(0)
    )
  }

  final_table <- final_table |>
    dplyr::mutate(
      PrimaryClonotype = dplyr::case_when(
        !is.na(IGH1) & !is.na(IGL1) ~ paste(IGH1, IGL1, sep = "_"),
        TRUE ~ NA_character_
      ),
      SecondaryClonotype = dplyr::case_when(
        !is.na(IGH2) & !is.na(IGL2) ~ paste(IGH2, IGL2, sep = "_"),
        TRUE ~ NA_character_
      ),
      PrimaryHeavyClonotype = IGH1,
      PrimaryLightClonotype = IGL1
    )

  if (!"clonotype" %in% names(final_table)) {
    final_table <- final_table |>
      dplyr::mutate(
        clonotype = dplyr::case_when(
          !is.na(IGH1) & !is.na(IGL1) ~
            paste("H:", stringr::str_replace_all(IGH1, "\\|", ""),
                  " L:", stringr::str_replace_all(IGL1, "\\|", "")),
          !is.na(IGH1) ~
            paste("H:", stringr::str_replace_all(IGH1, "\\|", "")),
          !is.na(IGL1) ~
            paste("L:", stringr::str_replace_all(IGL1, "\\|", "")),
          TRUE ~ NA_character_
        )
      )
  }

  # add sample to every row
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  sample_col_use <- .resolve_colname(cd, sample_col_candidates, error_if_missing = FALSE)
  if (is.null(sample_col_use)) {
    cd[[sample_col_out]] <- "sample"
  } else {
    cd[[sample_col_out]] <- as.character(cd[[sample_col_use]])
  }
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(cd)

  cell_meta <- SummarizedExperiment::colData(sce) |>
    as.data.frame() |>
    tibble::rownames_to_column("Cell") |>
    dplyr::select(Cell, dplyr::all_of(sample_col_out))

  final_table <- final_table |>
    dplyr::left_join(cell_meta, by = "Cell")

  normalize_clonotype <- function(x) {
    v <- suppressWarnings(as.character(x))
    v <- trimws(v)
    bad <- is.na(v) | !nzchar(v) | toupper(v) %in% c("NA", "N/A", "NONE", "NULL", "NAN", ".", "-")
    v[bad] <- NA_character_
    v
  }

  final_table <- final_table |>
    dplyr::mutate(
      PrimaryClonotype = normalize_clonotype(PrimaryClonotype),
      PrimaryHeavyClonotype = normalize_clonotype(PrimaryHeavyClonotype),
      PrimaryLightClonotype = normalize_clonotype(PrimaryLightClonotype)
    )

  # per-sample clonotype_freq (clonotype_freq 1 is most frequent)
  clonotype_map <- final_table |>
    dplyr::filter(!is.na(PrimaryClonotype)) |>
    dplyr::count(.data[[sample_col_out]], PrimaryClonotype, name = "n") |>
    dplyr::group_by(.data[[sample_col_out]]) |>
    dplyr::arrange(dplyr::desc(n), .by_group = TRUE) |>
    dplyr::mutate(clonotype_freq = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::all_of(sample_col_out), PrimaryClonotype, clonotype_freq)

  final_table <- final_table |>
    dplyr::left_join(clonotype_map, by = c(sample_col_out, "PrimaryClonotype"))

  # per-sample heavy clonotype frequency (heavy_clonotype_freq 1 is most frequent)
  heavy_map <- final_table |>
    dplyr::filter(!is.na(PrimaryHeavyClonotype)) |>
    dplyr::count(.data[[sample_col_out]], PrimaryHeavyClonotype, name = "n") |>
    dplyr::group_by(.data[[sample_col_out]]) |>
    dplyr::arrange(dplyr::desc(n), .by_group = TRUE) |>
    dplyr::mutate(heavy_clonotype_freq = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::all_of(sample_col_out), PrimaryHeavyClonotype, heavy_clonotype_freq)

  final_table <- final_table |>
    dplyr::left_join(heavy_map, by = c(sample_col_out, "PrimaryHeavyClonotype"))

  # per-sample light clonotype frequency (light_clonotype_freq 1 is most frequent)
  light_map <- final_table |>
    dplyr::filter(!is.na(PrimaryLightClonotype)) |>
    dplyr::count(.data[[sample_col_out]], PrimaryLightClonotype, name = "n") |>
    dplyr::group_by(.data[[sample_col_out]]) |>
    dplyr::arrange(dplyr::desc(n), .by_group = TRUE) |>
    dplyr::mutate(light_clonotype_freq = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::all_of(sample_col_out), PrimaryLightClonotype, light_clonotype_freq)

  final_table <- final_table |>
    dplyr::left_join(light_map, by = c(sample_col_out, "PrimaryLightClonotype"))

  required_char_cols <- c(
    "PrimaryClonotype", "PrimaryHeavyClonotype", "PrimaryLightClonotype",
    "selected_primary_clonotype", "selected_vdj_chain"
  )
  required_int_cols <- c(
    "clonotype_freq", "heavy_clonotype_freq", "light_clonotype_freq",
    "selected_clonotype_freq"
  )
  for (nm in required_char_cols) {
    if (!(nm %in% colnames(SummarizedExperiment::colData(sce)))) {
      SummarizedExperiment::colData(sce)[[nm]] <- NA_character_
    }
  }
  for (nm in required_int_cols) {
    if (!(nm %in% colnames(SummarizedExperiment::colData(sce)))) {
      SummarizedExperiment::colData(sce)[[nm]] <- NA_integer_
    }
  }
  if (!(clonotype_freq_col %in% colnames(SummarizedExperiment::colData(sce)))) {
    SummarizedExperiment::colData(sce)[[clonotype_freq_col]] <- NA_integer_
  }
  if (!(primary_clonotype_col %in% colnames(SummarizedExperiment::colData(sce)))) {
    SummarizedExperiment::colData(sce)[[primary_clonotype_col]] <- NA_character_
  }

  lookup <- final_table |>
    dplyr::select(
      Cell, clonotype_freq, PrimaryClonotype,
      PrimaryHeavyClonotype, heavy_clonotype_freq,
      PrimaryLightClonotype, light_clonotype_freq
    ) |>
    tibble::column_to_rownames("Cell")

  reindex <- function(x) {
    if (nrow(lookup) == 0) return(rep(NA, ncol(sce)))
    x[match(colnames(sce), rownames(lookup))]
  }

  freq_src <- switch(vdj_chain,
    heavy = "heavy_clonotype_freq",
    light = "light_clonotype_freq",
    "clonotype_freq"
  )
  primary_src <- switch(vdj_chain,
    heavy = "PrimaryHeavyClonotype",
    light = "PrimaryLightClonotype",
    "PrimaryClonotype"
  )
  # Always preserve full/heavy/light clonotypes in canonical columns.
  SummarizedExperiment::colData(sce)[["clonotype_freq"]] <- reindex(lookup$clonotype_freq)
  SummarizedExperiment::colData(sce)[["PrimaryClonotype"]] <- reindex(lookup$PrimaryClonotype)
  SummarizedExperiment::colData(sce)[["PrimaryHeavyClonotype"]] <- reindex(lookup$PrimaryHeavyClonotype)
  SummarizedExperiment::colData(sce)[["heavy_clonotype_freq"]] <- reindex(lookup$heavy_clonotype_freq)
  SummarizedExperiment::colData(sce)[["PrimaryLightClonotype"]] <- reindex(lookup$PrimaryLightClonotype)
  SummarizedExperiment::colData(sce)[["light_clonotype_freq"]] <- reindex(lookup$light_clonotype_freq)

  # Selected chain mirrors for convenience and downstream chaining.
  SummarizedExperiment::colData(sce)[["selected_primary_clonotype"]] <- reindex(lookup[[primary_src]])
  SummarizedExperiment::colData(sce)[["selected_clonotype_freq"]] <- reindex(lookup[[freq_src]])
  SummarizedExperiment::colData(sce)[["selected_vdj_chain"]] <- rep(vdj_chain, ncol(sce))

  # Backward-compatible custom aliases.
  if (identical(clonotype_freq_col, "clonotype_freq")) {
    SummarizedExperiment::colData(sce)[[clonotype_freq_col]] <- reindex(lookup$clonotype_freq)
  } else {
    SummarizedExperiment::colData(sce)[[clonotype_freq_col]] <- reindex(lookup[[freq_src]])
  }
  if (identical(primary_clonotype_col, "PrimaryClonotype")) {
    SummarizedExperiment::colData(sce)[[primary_clonotype_col]] <- reindex(lookup$PrimaryClonotype)
  } else {
    SummarizedExperiment::colData(sce)[[primary_clonotype_col]] <- reindex(lookup[[primary_src]])
  }

  list(sce = sce, clone_table = final_table)
}

#' @title Read the first available H5 dataset
#'
#' @description
#'
#' Iterate over candidate paths and return the first dataset that can be read.
#'
#' @param h5_path character(1); path to an H5 file.
#' @param paths character vector; candidate dataset paths.
#' @return The first successfully read dataset, or NULL if none exist.
#' @examples
#' \dontrun{
#' .h5_read_first("file.h5", c("path1", "path2"))
#' }
#' @export
.h5_read_first <- function(h5_path, paths) {
  for (p in paths) {
    val <- tryCatch(rhdf5::h5read(h5_path, p), error = function(e) NULL)
    if (!is.null(val)) return(val)
  }
  NULL
}

#' @title Row sums for an H5 dataset
#'
#' @description
#'
#' Compute row sums by streaming through an H5 dataset in chunks.
#'
#' @param h5_path character(1); path to an H5 file.
#' @param dataset character(1); dataset path within the H5 file.
#' @param n_rows integer(1); number of rows in the dataset.
#' @param chunk_size integer(1); chunk size for streaming reads.
#' @return numeric vector of row sums (length = n_rows).
#' @examples
#' \dontrun{
#' .h5_row_sums("file.h5", "dataset", n_rows = 100)
#' }
#' @export
.h5_row_sums <- function(h5_path, dataset, n_rows, chunk_size = 50000L) {
  sums <- numeric(n_rows)
  idx <- seq_len(n_rows)
  for (start in seq(1L, n_rows, by = chunk_size)) {
    end <- min(n_rows, start + chunk_size - 1L)
    mat <- rhdf5::h5read(h5_path, dataset, index = list(start:end, NULL))
    sums[start:end] <- rowSums(mat, na.rm = TRUE)
  }
  sums
}

#' @title Get dataset dimensions from an H5 file
#'
#' @description
#' Get dataset dimensions from an H5 file
#'
#' @param h5_path character(1); path to an H5 file.
#' @param dataset character(1); dataset path within the H5 file.
#' @return integer vector of dataset dimensions, or NA on failure.
#' @examples
#' \dontrun{
#' .h5_dataset_dims("file.h5", "dataset")
#' }
#' @export
.h5_dataset_dims <- function(h5_path, dataset) {
  h5 <- tryCatch(rhdf5::H5Fopen(h5_path, flags = "H5F_ACC_RDONLY"), error = function(e) NULL)
  if (is.null(h5)) return(NA_integer_)
  on.exit(try(rhdf5::H5Fclose(h5), silent = TRUE), add = TRUE)
  dset <- tryCatch(rhdf5::H5Dopen(h5, dataset), error = function(e) NULL)
  if (is.null(dset)) return(NA_integer_)
  on.exit(try(rhdf5::H5Dclose(dset), silent = TRUE), add = TRUE)
  space <- tryCatch(rhdf5::H5Dget_space(dset), error = function(e) NULL)
  if (is.null(space)) return(NA_integer_)
  on.exit(try(rhdf5::H5Sclose(space), silent = TRUE), add = TRUE)
  dims <- tryCatch(rhdf5::H5Sget_simple_extent_dims(space)$size, error = function(e) NULL)
  if (is.null(dims) || !length(dims)) return(NA_integer_)
  as.integer(dims)
}

#' @title Column sums for an H5 dataset
#'
#' @description
#'
#' Compute column sums by streaming through an H5 dataset in chunks.
#'
#' @param h5_path character(1); path to an H5 file.
#' @param dataset character(1); dataset path within the H5 file.
#' @param n_cols integer(1); number of columns in the dataset.
#' @param chunk_size integer(1); chunk size for streaming reads.
#' @return numeric vector of column sums (length = n_cols).
#' @examples
#' \dontrun{
#' .h5_col_sums("file.h5", "dataset", n_cols = 100)
#' }
#' @export
.h5_col_sums <- function(h5_path, dataset, n_cols, chunk_size = 50000L) {
  sums <- numeric(n_cols)
  for (start in seq(1L, n_cols, by = chunk_size)) {
    end <- min(n_cols, start + chunk_size - 1L)
    mat <- rhdf5::h5read(h5_path, dataset, index = list(NULL, start:end))
    sums[start:end] <- colSums(mat, na.rm = TRUE)
  }
  sums
}

#' @title Identify empty barcodes from H5
#'
#' @description
#'
#' Determine empty barcodes based on protein (and optional DNA) quantiles.
#'
#' @param h5_path character(1); path to an H5 file.
#' @param protein_quantile numeric(1); protein quantile for empty definition.
#' @param dna_quantile numeric(1) or NULL; DNA quantile filter (optional).
#' @param chunk_size integer(1); chunk size for streaming reads.
#' @return list with empty barcode indices, totals, and thresholds.
#' @examples
#' \dontrun{
#' .compute_empty_barcodes_from_h5("file.h5")
#' }
#' @export
.compute_empty_barcodes_from_h5 <- function(h5_path,
                                            protein_quantile = 0.01,
                                            dna_quantile = NULL,
                                            chunk_size = 50000L) {
  .validate_file_exists(h5_path, "h5_path")
  .validate_numeric_scalar(protein_quantile, "protein_quantile", min = 0, max = 1)
  .validate_numeric_scalar(dna_quantile, "dna_quantile", allow_null = TRUE, min = 0, max = 1)
  .validate_integer_scalar(chunk_size, "chunk_size", min = 1000)

  protein_bc_path <- "all_barcodes/protein_read_counts/ra/barcode"
  protein_counts_path <- "all_barcodes/protein_read_counts/layers/read_counts"
  called_paths <- c(
    "assays/protein_read_counts/ra/barcode",
    "assays/dna_variants/ra/barcode",
    "assays/dna_read_counts/ra/barcode"
  )

  all_barcodes <- tryCatch(rhdf5::h5read(h5_path, protein_bc_path), error = function(e) NULL)
  if (is.null(all_barcodes)) {
    stop("Protein barcode list not found in H5 at: ", protein_bc_path, call. = FALSE)
  }
  all_barcodes <- as.character(all_barcodes)
  n_all <- length(all_barcodes)
  if (n_all == 0) stop("No protein barcodes found in H5.", call. = FALSE)
  dims <- .h5_dataset_dims(h5_path, protein_counts_path)
  if (!length(dims) || any(!is.finite(dims))) {
    stop("Could not determine protein count matrix dimensions in H5.", call. = FALSE)
  }
  if (length(dims) != 2) stop("Protein count matrix is not 2D.", call. = FALSE)
  if (!(n_all %in% dims)) {
    stop(
      "Protein barcode list length (", n_all, ") does not match count matrix dimensions (",
      paste(dims, collapse = " x "), ").",
      call. = FALSE
    )
  }
  barcode_axis <- if (n_all == dims[1]) "row" else "col"

  called_barcodes <- .h5_read_first(h5_path, called_paths)
  if (is.null(called_barcodes)) {
    stop("Cell-called barcode list not found in H5 assays.", call. = FALSE)
  }
  called_barcodes <- unique(as.character(called_barcodes))

  non_called <- !(all_barcodes %in% called_barcodes)
  if (!any(non_called)) stop("No non-called barcodes found for empty definition.", call. = FALSE)

  prot_totals <- if (barcode_axis == "row") {
    .h5_row_sums(h5_path, protein_counts_path, n_all, chunk_size = chunk_size)
  } else {
    .h5_col_sums(h5_path, protein_counts_path, n_all, chunk_size = chunk_size)
  }
  protein_threshold <- as.numeric(stats::quantile(prot_totals[non_called], probs = protein_quantile, na.rm = TRUE))
  empty_mask <- non_called & prot_totals <= protein_threshold

  dna_threshold <- NULL
  if (!is.null(dna_quantile)) {
    dna_bc_path <- "all_barcodes/dna_read_counts/ra/barcode"
    dna_counts_path <- "all_barcodes/dna_read_counts/layers/read_counts"
    dna_barcodes <- tryCatch(rhdf5::h5read(h5_path, dna_bc_path), error = function(e) NULL)
    if (!is.null(dna_barcodes)) {
      dna_barcodes <- as.character(dna_barcodes)
      dna_dims <- .h5_dataset_dims(h5_path, dna_counts_path)
      if (!length(dna_dims) || any(!is.finite(dna_dims)) || length(dna_dims) != 2) {
        warning("DNA read count matrix has unexpected dimensions; skipping DNA-based empty filter.", call. = FALSE)
        dna_totals <- NULL
      } else if (!(length(dna_barcodes) %in% dna_dims)) {
        warning("DNA barcode list length does not match DNA count matrix; skipping DNA-based empty filter.", call. = FALSE)
        dna_totals <- NULL
      } else {
        dna_axis <- if (length(dna_barcodes) == dna_dims[1]) "row" else "col"
        dna_totals <- if (dna_axis == "row") {
          .h5_row_sums(h5_path, dna_counts_path, length(dna_barcodes), chunk_size = chunk_size)
        } else {
          .h5_col_sums(h5_path, dna_counts_path, length(dna_barcodes), chunk_size = chunk_size)
        }
      }
      if (is.null(dna_totals)) {
        dna_threshold <- NULL
      } else {
        names(dna_totals) <- dna_barcodes
        dna_for_protein <- dna_totals[all_barcodes]
        dna_threshold <- as.numeric(stats::quantile(dna_for_protein[non_called & is.finite(dna_for_protein)], probs = dna_quantile, na.rm = TRUE))
        empty_mask <- empty_mask & is.finite(dna_for_protein) & dna_for_protein <= dna_threshold
      }
    } else {
      warning("DNA read counts not found in H5; skipping DNA-based empty filter.", call. = FALSE)
    }
  }

  empty_idx <- which(empty_mask)
  empty_barcodes <- all_barcodes[empty_idx]
  empty_protein_totals <- prot_totals[empty_idx]

  list(
    empty_idx = empty_idx,
    empty_barcodes = empty_barcodes,
    empty_protein_totals = empty_protein_totals,
    barcode_axis = barcode_axis,
    protein_threshold = protein_threshold,
    dna_threshold = dna_threshold,
    n_non_called = sum(non_called),
    n_empty = length(empty_idx)
  )
}

#' @title Compute empty protein background from H5
#'
#' @description
#'
#' Build an empty-cell background matrix for DSB normalization.
#'
#' @param h5_path character(1); path to an H5 file.
#' @param protein_quantile numeric(1); protein quantile for empty definition.
#' @param dna_quantile numeric(1) or NULL; DNA quantile filter (optional).
#' @param chunk_size integer(1); chunk size for streaming reads.
#' @param max_barcodes integer(1); maximum number of empty barcodes to keep.
#' @param feature_reference character vector or NULL; feature IDs to subset.
#' @return list with `background_matrix`, `empty_barcodes`, and metadata, or NULL.
#' @examples
#' \dontrun{
#' .compute_empty_background_from_h5("file.h5")
#' }
#' @export
.compute_empty_background_from_h5 <- function(h5_path,
                                              protein_quantile = 0.01,
                                              dna_quantile = NULL,
                                              chunk_size = 50000L,
                                              max_barcodes = 50000,
                                              feature_reference = NULL) {
  .validate_file_exists(h5_path, "h5_path")
  .validate_numeric_scalar(protein_quantile, "protein_quantile", min = 0, max = 1)
  .validate_numeric_scalar(dna_quantile, "dna_quantile", allow_null = TRUE, min = 0, max = 1)
  .validate_integer_scalar(chunk_size, "chunk_size", min = 1000)
  .validate_integer_scalar(max_barcodes, "max_barcodes", allow_null = TRUE, min = 1)
  if (!is.null(feature_reference)) .validate_character_vec(feature_reference, "feature_reference")

  empty_info <- .compute_empty_barcodes_from_h5(
    h5_path,
    protein_quantile = protein_quantile,
    dna_quantile = dna_quantile,
    chunk_size = chunk_size
  )
  if (is.null(empty_info) || empty_info$n_empty == 0) return(NULL)

  empty_idx <- empty_info$empty_idx
  empty_barcodes <- empty_info$empty_barcodes
  empty_protein_totals <- empty_info$empty_protein_totals
  barcode_axis <- empty_info$barcode_axis %||% "row"

  if (!is.null(max_barcodes) && length(empty_idx) > max_barcodes) {
    keep <- seq_len(max_barcodes)
    if (!is.null(empty_protein_totals) && length(empty_protein_totals) == length(empty_idx)) {
      keep <- order(empty_protein_totals, decreasing = FALSE)[seq_len(max_barcodes)]
    }
    empty_idx <- empty_idx[keep]
    empty_barcodes <- empty_barcodes[keep]
    empty_protein_totals <- empty_protein_totals[keep]
  }

  protein_counts_path <- "all_barcodes/protein_read_counts/layers/read_counts"
  dims <- .h5_dataset_dims(h5_path, protein_counts_path)
  if (length(dims) == 2 && all(is.finite(dims))) {
    n_barcodes <- if (barcode_axis == "row") dims[1] else dims[2]
    keep_idx <- empty_idx <= n_barcodes
    if (!all(keep_idx)) {
      empty_idx <- empty_idx[keep_idx]
      empty_barcodes <- empty_barcodes[keep_idx]
      if (!is.null(empty_protein_totals)) empty_protein_totals <- empty_protein_totals[keep_idx]
    }
  }
  empty_counts_raw <- tryCatch(
    rhdf5::h5read(
      h5_path,
      protein_counts_path,
      index = if (barcode_axis == "row") list(empty_idx, NULL) else list(NULL, empty_idx)
    ),
    error = function(e) NULL
  )
  if (is.null(empty_counts_raw)) return(NULL)
  if (is.vector(empty_counts_raw)) empty_counts_raw <- matrix(empty_counts_raw, nrow = 1)

  dims <- dim(empty_counts_raw)
  if (length(dims) != 2) return(NULL)
  if (barcode_axis == "row") {
    empty_counts <- t(empty_counts_raw)
  } else {
    empty_counts <- empty_counts_raw
  }

  feature_paths <- c(
    "all_barcodes/protein_read_counts/ca/id",
    "all_barcodes/protein_read_counts/ca/feature_id",
    "all_barcodes/protein_read_counts/ca/feature_name",
    "assays/protein_read_counts/ca/id",
    "assays/protein_read_counts/ca/feature_id",
    "assays/protein_read_counts/ca/feature_name"
  )
  feature_ids <- .h5_read_first(h5_path, feature_paths)
  if (!is.null(feature_ids)) {
    feature_ids <- as.character(feature_ids)
    if (length(feature_ids) == nrow(empty_counts)) rownames(empty_counts) <- feature_ids
  }
  if (!is.null(feature_reference) && is.null(rownames(empty_counts)) &&
      length(feature_reference) == nrow(empty_counts)) {
    rownames(empty_counts) <- feature_reference
  }
  if (ncol(empty_counts) == length(empty_barcodes)) {
    colnames(empty_counts) <- empty_barcodes
  }

  background_matrix <- empty_counts
  feature_subset <- rownames(empty_counts)
  if (!is.null(feature_reference)) {
    if (is.null(rownames(empty_counts))) return(NULL)
    common_features <- intersect(feature_reference, rownames(empty_counts))
    if (!length(common_features)) return(NULL)
    background_matrix <- empty_counts[common_features, , drop = FALSE]
    feature_subset <- common_features
  }

  list(
    background_matrix = background_matrix,
    empty_barcodes = empty_barcodes,
    empty_protein_totals = empty_protein_totals,
    feature_subset = feature_subset,
    empty_definition = list(
      source = "h5",
      protein_quantile = protein_quantile,
      dna_quantile = dna_quantile,
      protein_threshold = empty_info$protein_threshold,
      dna_threshold = empty_info$dna_threshold,
      n_empty = length(empty_barcodes)
    )
  )
}

#' @title Normalize protein counts in a Protein altExp
#'
#' @description
#'
#' Apply DSB or CLR normalization to protein counts and store results in the
#' Protein altExp.
#'
#' @param sce SingleCellExperiment; must contain a Protein altExp with a raw
#'   counts assay (e.g., `counts`, `Protein`, `ADT`, or `read_counts`).
#' @param protein_altExp character vector; candidate Protein altExp names.
#' @param counts_assays character vector; candidate assay names for raw counts.
#' @param normalization_method character(1); `"dsb"` or `"clr"`.
#' @param empty_cell_col character(1); colData column used for empty cells.
#' @param dsb_assay character(1); assay name for DSB-normalized output.
#' @param clr_assay character(1); assay name for CLR-normalized output.
#' @param use_isotype_control logical(1); use isotype controls in DSB.
#' @param isotype_control_name character vector; isotype control feature names.
#' @param denoise_counts logical(1); pass through to DSB normalization.
#' @param empty_from_h5 logical(1); derive empty background from H5 when possible.
#' @param empty_protein_quantile numeric(1); protein quantile for empty definition.
#' @param empty_dna_quantile numeric(1) or NULL; DNA quantile filter (optional).
#' @param empty_max_barcodes integer(1); maximum empty barcodes to use.
#' @param empty_h5_path character(1) or NULL; H5 path for empty background.
#' @param empty_chunk_size integer(1); chunk size for streaming reads.
#' @param verbose logical(1); whether to emit progress messages.
#' @param make_plots logical(1); run `plot_protein_umap_panel()` after normalization.
#' @param plot_out_png character(1) or NULL; filename for plot output.
#' @param plot_out_dir character(1) or NULL; directory for plot output.
#' @param plot_assay_candidates character vector; assays for plotting.
#' @param plot_markers character vector or NULL; markers to plot.
#' @param plot_args list; additional arguments passed to `plot_protein_umap_panel()`.
#' @param ... additional arguments passed to DSB normalization or plot overrides.
#' @return SingleCellExperiment with normalized protein assay added to Protein altExp.
#' @details Adds an assay named by `dsb_assay` or `clr_assay` to the Protein altExp.
#'   May populate metadata fields `empty_protein_matrix`, `empty_barcodes`,
#'   `empty_definition`, and `dsb_stats`.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   prot <- matrix(1:6, nrow = 3, ncol = 2,
#'                  dimnames = list(c("CD3", "CD4", "CD8"), c("cell1", "cell2")))
#'   prot_sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(Protein = prot)
#'   )
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = matrix(0, 1, 2)),
#'     colData = S4Vectors::DataFrame(row.names = c("cell1", "cell2"))
#'   )
#'   SingleCellExperiment::altExp(sce, "Protein") <- prot_sce
#'   process_protein(sce, normalization_method = "clr", make_plots = FALSE)
#' }
#' @export
process_protein <- function(
  sce,
  protein_altExp = c("Protein", "protein"),
  counts_assays = c("counts", "Protein", "ADT", "adt", "read_counts"),
  normalization_method = c("dsb", "clr"),
  empty_cell_col = "low_quality",
  dsb_assay = "dsb",
  clr_assay = "clr",
  use_isotype_control = TRUE,
  isotype_control_name = "mmIgG",
  denoise_counts = FALSE,
  empty_from_h5 = TRUE,
  empty_protein_quantile = 0.01,
  empty_dna_quantile = NULL,
  empty_max_barcodes = 50000,
  empty_h5_path = NULL,
  empty_chunk_size = 50000L,
  verbose = TRUE,
  make_plots = TRUE,
  plot_out_png = NULL,
  plot_out_dir = NULL,
  plot_assay_candidates = c("dsb", "clr", "logcounts", "counts", "Protein"),
  plot_markers = NULL,
  plot_args = list(),
  ...
) {
  normalization_method <- match.arg(normalization_method)
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix"), attach = TRUE)
  if (normalization_method == "dsb") {
    if (isTRUE(empty_from_h5)) {
      .require_pkgs(c("rhdf5"), attach = TRUE)
    }
    .require_pkgs(c("dsb"), attach = TRUE)
  }

  .validate_sce(sce, "process_protein")
  .validate_character_vec(protein_altExp, "protein_altExp")
  .validate_character_vec(counts_assays, "counts_assays")
  .validate_character_scalar(empty_cell_col, "empty_cell_col")
  .validate_character_scalar(dsb_assay, "dsb_assay")
  .validate_character_scalar(clr_assay, "clr_assay")
  .validate_logical_scalar(use_isotype_control, "use_isotype_control")
  .validate_character_vec(isotype_control_name, "isotype_control_name", allow_empty = TRUE)
  .validate_logical_scalar(empty_from_h5, "empty_from_h5")
  .validate_numeric_scalar(empty_protein_quantile, "empty_protein_quantile", min = 0, max = 1)
  .validate_numeric_scalar(empty_dna_quantile, "empty_dna_quantile", allow_null = TRUE, min = 0, max = 1)
  .validate_integer_scalar(empty_max_barcodes, "empty_max_barcodes", allow_null = TRUE, min = 1)
  if (!is.null(empty_h5_path)) .validate_character_scalar(empty_h5_path, "empty_h5_path")
  .validate_integer_scalar(empty_chunk_size, "empty_chunk_size", min = 1000)
  .validate_logical_scalar(verbose, "verbose")
  .validate_logical_scalar(make_plots, "make_plots")
  if (!is.null(plot_out_dir)) .validate_character_scalar(plot_out_dir, "plot_out_dir")
  .validate_character_vec(plot_assay_candidates, "plot_assay_candidates")
  if (!is.null(plot_markers)) .validate_character_vec(plot_markers, "plot_markers")
  dot_args <- list(...)
  res <- .extract_prefixed_args(dot_args, "plot_")
  plot_overrides <- res$args
  dot_args <- res$remaining
  if (!is.null(dot_args$denoise.counts)) {
    if (missing(denoise_counts)) denoise_counts <- dot_args$denoise.counts
    dot_args$denoise.counts <- NULL
  }
  if (!is.null(dot_args$denoise_counts)) {
    if (missing(denoise_counts)) denoise_counts <- dot_args$denoise_counts
    dot_args$denoise_counts <- NULL
  }
  .validate_logical_scalar(denoise_counts, "denoise_counts")
  plot_args <- .merge_arg_lists(plot_args, plot_overrides, name = "plot_args")
  if (normalization_method != "dsb" && length(dot_args)) {
    .check_unused_dots(dot_args, character(0), "process_protein")
  }

  protein_name <- .resolve_altExp_name(sce, protein_altExp, error_if_missing = FALSE)
  if (is.null(protein_name)) {
    warning("Protein altExp not found; returning input SCE.", call. = FALSE)
    return(sce)
  }

  protein_se <- SingleCellExperiment::altExp(sce, protein_name)
  assay_name_counts <- .resolve_assay_name(protein_se, counts_assays, error_if_missing = FALSE)

  if (is.null(assay_name_counts)) {
    stop(
      "No raw protein counts assay found in Protein altExp. ",
      "Available assays: ", paste(SummarizedExperiment::assayNames(protein_se), collapse = ", ")
    )
  } else {
    .vmsg(verbose, "Using raw protein counts assay: '", assay_name_counts, "'")
  }

  # Extract raw counts (features x cells)
  prot_counts <- SummarizedExperiment::assay(protein_se, assay_name_counts, withDimnames = TRUE)

  # Coerce to matrix/Matrix
  if (is.data.frame(prot_counts)) prot_counts <- as.matrix(prot_counts)
  if (!is.matrix(prot_counts) && !is(prot_counts, "Matrix")) {
    stop("Protein counts assay is not matrix-like after extraction.")
  }

  # Ensure numeric
  prot_vec <- if (isS4(prot_counts) && "x" %in% slotNames(prot_counts)) prot_counts@x else as.vector(prot_counts)
  if (!is.numeric(prot_vec)) {
    stop("Protein counts matrix does not contain numeric data.")
  }

  normalized_assay <- if (normalization_method == "dsb") dsb_assay else clr_assay
  if (is.null(normalized_assay) || !nzchar(normalized_assay)) {
    stop("normalized assay name must be a non-empty string.")
  }

  if (normalization_method == "dsb") {
    background_matrix <- NULL
    cell_matrix <- prot_counts
    empty_source <- NULL
    feature_subset <- rownames(prot_counts)

    empty_meta <- S4Vectors::metadata(sce)$empty_protein_matrix %||% NULL
    if (!is.null(empty_meta)) {
      if (is.data.frame(empty_meta)) empty_meta <- as.matrix(empty_meta)
      if (is.matrix(empty_meta) || is(empty_meta, "Matrix")) {
        if (is.null(rownames(empty_meta)) && nrow(empty_meta) == nrow(prot_counts)) {
          rownames(empty_meta) <- rownames(prot_counts)
        }
        common_features <- intersect(rownames(prot_counts), rownames(empty_meta))
        if (length(common_features)) {
          cell_matrix <- prot_counts[common_features, , drop = FALSE]
          background_matrix <- empty_meta[common_features, , drop = FALSE]
          empty_source <- "metadata"
          feature_subset <- common_features
        } else {
          warning("Empty protein background in metadata has no overlapping features; ignoring.", call. = FALSE)
        }
      } else {
        warning("metadata(sce)$empty_protein_matrix is not matrix-like; ignoring.", call. = FALSE)
      }
    }

    if (is.null(background_matrix) && isTRUE(empty_from_h5)) {
      h5_path <- empty_h5_path
      if (is.null(h5_path)) {
        h5_path <- S4Vectors::metadata(sce)$file_path %||% S4Vectors::metadata(sce)$h5_path %||% NULL
      }
      if (!is.null(h5_path)) {
        empty_res <- tryCatch(
          .compute_empty_background_from_h5(
            h5_path,
            protein_quantile = empty_protein_quantile,
            dna_quantile = empty_dna_quantile,
            chunk_size = empty_chunk_size,
            max_barcodes = empty_max_barcodes,
            feature_reference = rownames(prot_counts)
          ),
          error = function(e) {
            warning("Failed to compute empty background from H5: ", e$message, call. = FALSE)
            NULL
          }
        )

        if (!is.null(empty_res) && !is.null(empty_res$background_matrix)) {
          background_matrix <- empty_res$background_matrix
          cell_matrix <- prot_counts[empty_res$feature_subset, , drop = FALSE]
          empty_source <- "h5"
          feature_subset <- empty_res$feature_subset

          S4Vectors::metadata(sce)$empty_barcodes <- empty_res$empty_barcodes
          S4Vectors::metadata(sce)$empty_definition <- empty_res$empty_definition
          S4Vectors::metadata(sce)$empty_protein_matrix <- empty_res$background_matrix
        } else {
          warning("No empty barcodes found in H5; falling back to low_quality cells.", call. = FALSE)
        }
      } else {
        warning("empty_from_h5=TRUE but no H5 path found; falling back to low_quality cells.", call. = FALSE)
      }
    }

    if (is.null(background_matrix)) {
      if (!empty_cell_col %in% colnames(SummarizedExperiment::colData(sce))) {
        stop(
          "colData(sce)$", empty_cell_col, " not found. Run QC to label low-quality cells or provide empty_h5_path."
        )
      }

      empty_cells <- colnames(sce)[which(SummarizedExperiment::colData(sce)[[empty_cell_col]] %in% TRUE)]
      if (length(empty_cells) < 20) {
        warning(
          "Very few low_quality cells (n=", length(empty_cells),
          "). DSB background estimation may be unstable."
        )
      }

      background_matrix <- prot_counts[, empty_cells, drop = FALSE]
      cell_matrix <- prot_counts
      empty_source <- "low_quality"
    }

    if (is.null(background_matrix) || ncol(background_matrix) == 0) {
      warning("No empty background cells available; skipping DSB normalization. Using raw counts as dsb.")
      norm_matrix <- prot_counts
    } else {
      feature_subset <- rownames(cell_matrix)
      if (empty_source == "h5" && ncol(background_matrix) < 20) {
        warning(
          "Very few empty barcodes from H5 (n=", ncol(background_matrix),
          "). DSB background estimation may be unstable.",
          call. = FALSE
        )
      }

      .vmsg(verbose, "Running DSB normalization...")
      iso_vec <- NULL
      if (isTRUE(use_isotype_control)) {
        iso_vec <- as.character(isotype_control_name)
        iso_vec <- iso_vec[!is.na(iso_vec) & nzchar(iso_vec)]
        if (!length(iso_vec)) {
          warning("use_isotype_control=TRUE but isotype_control_name is empty; disabling isotype control.", call. = FALSE)
          use_isotype_control <- FALSE
        } else {
          present_iso <- intersect(iso_vec, rownames(cell_matrix))
          if (!length(present_iso)) {
            warning("Isotype control(s) not found in protein rows; disabling isotype control.", call. = FALSE)
            use_isotype_control <- FALSE
            iso_vec <- NULL
          } else {
            iso_vec <- present_iso
          }
        }
      }

      dsb_args <- dot_args
      dsb_args$cell_protein_matrix <- cell_matrix
      dsb_args$empty_drop_matrix <- background_matrix
      dsb_args$denoise.counts <- denoise_counts
      dsb_args$use.isotype.control <- use_isotype_control
      dsb_args$isotype.control.name.vec <- iso_vec
      norm_matrix <- do.call(DSBNormalizeProtein, dsb_args)
      if (is.list(norm_matrix)) {
        if (!is.null(norm_matrix$dsb_normalized_matrix)) {
          S4Vectors::metadata(sce)$dsb_stats <- norm_matrix
          norm_matrix <- norm_matrix$dsb_normalized_matrix
        } else if (!is.null(norm_matrix$normalized_matrix)) {
          S4Vectors::metadata(sce)$dsb_stats <- norm_matrix
          norm_matrix <- norm_matrix$normalized_matrix
        } else {
          stop("DSBNormalizeProtein returned a list without a normalized matrix.", call. = FALSE)
        }
      }
    }
  } else {
    .vmsg(verbose, "Running CLR normalization...")
    if (is(prot_counts, "Matrix")) {
      log_mat <- log1p(prot_counts)
      cell_means <- Matrix::colMeans(log_mat)
    } else {
      log_mat <- log1p(prot_counts)
      cell_means <- colMeans(log_mat)
    }
    norm_matrix <- sweep(log_mat, 2, cell_means, FUN = "-")
  }

  # Put back dimnames to be safe
  if (normalization_method == "dsb" && length(feature_subset) < nrow(prot_counts)) {
    norm_full <- prot_counts
    norm_full[feature_subset, ] <- norm_matrix
    norm_matrix <- norm_full
  }
  rownames(norm_matrix) <- rownames(prot_counts)
  colnames(norm_matrix) <- colnames(prot_counts)

  # Save into Protein altExp
  SummarizedExperiment::assay(protein_se, normalized_assay) <- norm_matrix
  SingleCellExperiment::altExp(sce, protein_name) <- protein_se

  .vmsg(verbose, "Protein altExp updated. Assays now: ", paste(SummarizedExperiment::assayNames(SingleCellExperiment::altExp(sce, protein_name)), collapse = ", "))

  if (isTRUE(make_plots)) {
    if (is.null(plot_out_dir) || !nzchar(plot_out_dir)) plot_out_dir <- getwd()
    if (is.null(plot_out_png) || !nzchar(plot_out_png)) plot_out_png <- "protein_umap_facets.png"
    plot_out_png <- file.path(plot_out_dir, plot_out_png)
    plot_defaults <- list(
      sce = sce,
      altExp_name = protein_name,
      assay_candidates = unique(c(normalized_assay, plot_assay_candidates)),
      markers = plot_markers,
      out_png = plot_out_png,
      out_dir = plot_out_dir
    )
    plot_call <- c(plot_defaults, plot_args)
    tryCatch(
      do.call(plot_protein_umap_panel, plot_call),
      error = function(e) warning("Protein UMAP plotting failed: ", e$message, call. = FALSE)
    )
  }

  sce
}

# ---- helper: pick first available assay name ----
#' @title Pick first available assay name
#'
#' @description
#' Pick first available assay name
#'
#' @param se SummarizedExperiment; object with assays.
#' @param candidates character vector; candidate assay names.
#' @return character(1) first matching assay name.
#' @examples
#' if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
#'   se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = matrix(1, 1, 1)))
#'   .pick_assay(se, c("counts", "logcounts"))
#' }
#' @export
.pick_assay <- function(se, candidates = c("dsb", "logcounts", "counts", "Protein")) {
  an <- SummarizedExperiment::assayNames(se)
  hit <- intersect(candidates, an)
  if (!length(hit)) stop("None of these assays found in Protein altExp: ", paste(candidates, collapse = ", "))
  hit[[1]]
}

# ---- main: Protein UMAP + facet expression panels ----
#' @title Plot protein UMAP panels
#'
#' @description
#'
#' Compute a UMAP embedding from protein features and save a faceted plot.
#'
#' @param sce SingleCellExperiment; must contain Protein altExp with assays.
#' @param altExp_name character(1); Protein altExp name.
#' @param assay_candidates character vector; candidate assay names to plot.
#' @param markers character vector or NULL; markers to plot (default all).
#' @param seed integer(1); random seed for UMAP.
#' @param n_neighbors integer(1); UMAP neighbors.
#' @param min_dist numeric(1); UMAP min_dist.
#' @param metric character(1); distance metric for UMAP.
#' @param scale_features logical(1); z-score markers before UMAP.
#' @param max_cells integer(1); downsample to this many cells.
#' @param point_size numeric(1); point size for plots.
#' @param point_alpha numeric(1); point alpha for plots.
#' @param facet_ncol integer(1); number of facet columns.
#' @param out_png character(1); output PNG filename.
#' @param out_dir character(1) or NULL; output directory.
#' @param expression_scale character(1); `"raw"` or `"zscore"` for coloring.
#' @param cap_expression logical(1); cap expression at 1st/99th percentiles.
#' @param width numeric(1); plot width in inches.
#' @param height numeric(1); plot height in inches.
#' @param dpi integer(1); plot DPI.
#' @param verbose logical(1); whether to emit progress messages.
#' @return Invisible list with `plot`, `umap`, `assay_used`, `markers`, `cells_used`.
#' @details Writes a PNG file to `out_png` (optionally under `out_dir`).
#' @examples
#' \dontrun{
#' # Requires uwot and a Protein altExp with assay data.
#' plot_protein_umap_panel(sce, out_png = "protein_umap.png")
#' }
#' @export
plot_protein_umap_panel <- function(
  sce,
  altExp_name = "Protein",
  assay_candidates = c("dsb", "logcounts", "counts", "Protein"),
  markers = NULL,                 # NULL = all markers in Protein rownames
  seed = 123,
  n_neighbors = 30,
  min_dist = 0.25,
  metric = "cosine",
  scale_features = TRUE,          # scale markers before UMAP (recommended)
  max_cells = 50000,              # downsample if huge
  point_size = 0.20,
  point_alpha = 0.85,
  facet_ncol = 4,
  out_png = "protein_umap_facets.png",
  out_dir = NULL,
  expression_scale = c("raw", "zscore"),
  cap_expression = TRUE,
  width = 16,
  height = 11,
  dpi = 300,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "Matrix", "dplyr", "tidyr", "tibble", "ggplot2", "uwot"), attach = TRUE)

  .validate_sce(sce, "plot_protein_umap_panel")
  .validate_character_scalar(altExp_name, "altExp_name")
  .validate_character_vec(assay_candidates, "assay_candidates")
  .validate_integer_scalar(seed, "seed")
  .validate_integer_scalar(n_neighbors, "n_neighbors", min = 2)
  .validate_numeric_scalar(min_dist, "min_dist", min = 0, max = 1)
  .validate_character_scalar(metric, "metric")
  .validate_logical_scalar(scale_features, "scale_features")
  .validate_integer_scalar(max_cells, "max_cells", min = 1)
  .validate_numeric_scalar(point_size, "point_size", min = 0)
  .validate_numeric_scalar(point_alpha, "point_alpha", min = 0, max = 1)
  .validate_integer_scalar(facet_ncol, "facet_ncol", min = 1)
  .validate_character_scalar(out_png, "out_png")
  if (!is.null(out_dir)) .validate_character_scalar(out_dir, "out_dir")
  .validate_logical_scalar(cap_expression, "cap_expression")
  .validate_numeric_scalar(width, "width", min = 0)
  .validate_numeric_scalar(height, "height", min = 0)
  .validate_integer_scalar(dpi, "dpi", min = 1)
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  expression_scale <- match.arg(expression_scale)
  if (!is.null(markers)) .validate_character_vec(markers, "markers")

  stopifnot(is(sce, "SingleCellExperiment"))
  if (!altExp_name %in% SingleCellExperiment::altExpNames(sce)) {
    stop("altExp '", altExp_name, "' not found. altExpNames(sce): ", paste(SingleCellExperiment::altExpNames(sce), collapse = ", "))
  }

  adt <- SingleCellExperiment::altExp(sce, altExp_name)
  assay_use <- .pick_assay(adt, assay_candidates)

  # markers
  all_markers <- rownames(adt)
  if (is.null(markers)) {
    markers <- all_markers
  } else {
    markers <- intersect(markers, all_markers)
  }
  if (!length(markers)) stop("No markers found (after intersect with rownames of Protein altExp).")

  # extract matrix: markers x cells
  M <- SummarizedExperiment::assay(adt, assay_use)
  if (inherits(M, "dgCMatrix") || inherits(M, "dgRMatrix")) {
    M <- as.matrix(M)  # protein panels are usually small (tens of markers), dense is fine
  } else {
    M <- as.matrix(M)
  }

  M <- M[markers, , drop = FALSE]

  # optional: downsample cells for speed
  .local_pkg_seed(seed)
  cells_all <- colnames(adt)
  if (length(cells_all) > max_cells) {
    keep_cells <- sample(cells_all, max_cells)
    M <- M[, keep_cells, drop = FALSE]
    cells <- keep_cells
  } else {
    cells <- cells_all
  }

  # build UMAP input: cells x markers
  X <- t(M)
  X[!is.finite(X)] <- 0

  if (scale_features) {
    # scale columns (markers) across cells
    X <- scale(X)
    X[!is.finite(X)] <- 0
  }

  nn <- min(as.integer(n_neighbors), max(2L, nrow(X) - 1L))
  .local_pkg_seed(seed)
  .vmsg(verbose, "Computing UMAP (n_neighbors=", nn, ", min_dist=", min_dist, ") ...")
  um <- uwot::umap(
    X,
    n_neighbors = nn,
    min_dist = min_dist,
    metric = metric,
    verbose = FALSE,
    n_threads = 1,
    init = "spectral"
  )
  um <- as.matrix(um)
  colnames(um) <- c("UMAP1", "UMAP2")

  # long df for facets
  df_um <- data.frame(cell = cells, UMAP1 = um[, 1], UMAP2 = um[, 2], stringsAsFactors = FALSE)

  df_expr <- as.data.frame(t(M)) |>
    tibble::rownames_to_column("cell") |>
    dplyr::left_join(df_um, by = "cell") |>
    tidyr::pivot_longer(cols = dplyr::all_of(markers), names_to = "marker", values_to = "expression")

  if (expression_scale == "zscore") {
    df_expr <- df_expr |>
      dplyr::group_by(marker) |>
      dplyr::mutate(expression_plot = as.numeric(scale(expression))) |>
      dplyr::ungroup()
  } else {
    df_expr$expression_plot <- df_expr$expression
  }

  if (isTRUE(cap_expression)) {
    qlo <- stats::quantile(df_expr$expression_plot, 0.01, na.rm = TRUE)
    qhi <- stats::quantile(df_expr$expression_plot, 0.99, na.rm = TRUE)
    df_expr$expression_plot <- pmin(pmax(df_expr$expression_plot, qlo), qhi)
  }

  p <- ggplot2::ggplot(df_expr, ggplot2::aes(UMAP1, UMAP2, color = expression_plot)) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha) +
    ggplot2::facet_wrap(~ marker, ncol = facet_ncol) +
    ggplot2::scale_color_viridis_c(option = "magma") +
    ggplot2::labs(
      title = "Single Cell Protein Data UMAP Visualization",
      x = "UMAP1",
      y = "UMAP2",
      color = "expression"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(fill = "white"),
      strip.text = ggplot2::element_text(size = 10),
      panel.grid = ggplot2::element_blank()
    )

  if (!is.null(out_dir) && nzchar(out_dir)) {
    out_dir <- .ensure_out_dir(out_dir)
    if (!grepl("[/\\\\]", out_png)) {
      out_png <- file.path(out_dir, out_png)
    }
  }
  dims <- .cap_plot_dims(width, height)
  ggplot2::ggsave(out_png, p, width = dims$width, height = dims$height, dpi = dpi)
  .vmsg(verbose, "Saved protein UMAP panel: ", out_png)
  invisible(list(plot = p, umap = df_um, assay_used = assay_use, markers = markers, cells_used = cells))
}

#' @title Infer cell types using classification workflow
#'
#' @description
#'
#' Wrapper that runs `visualize_cell_types()` and `assign_cell_types()`.
#'
#' @param sce SingleCellExperiment; object to classify.
#' @param out_dir character(1) or NULL; output directory for plots.
#' @param cfg list or NULL; classification configuration.
#' @param write_plots logical(1); whether to write plots.
#' @param protein_normalization character(1) or NULL; `"dsb"` or `"clr"`.
#' @param vdj_chain character(1) or NULL; VDJ chain mode for clonotype-based
#'   seeding/plots: `"full"`, `"heavy"`, or `"light"`.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional configuration overrides.
#' @return list with `sce`, `per_cell`, `cluster_log`, `cluster_plots`,
#'   `biology_qc_plot`, and `config`.
#' @examples
#' \dontrun{
#' infer_cell_types(sce, out_dir = "cell_type_plots")
#' }
#' @export
infer_cell_types <- function(
  sce,
  out_dir = NULL,
  cfg = NULL,
  write_plots = TRUE,
  protein_normalization = NULL,
  verbose = TRUE,
  vdj_chain = NULL,
  ...
) {
  if (!exists("visualize_cell_types", mode = "function") ||
      !exists("assign_cell_types", mode = "function")) {
    stop("visualize_cell_types/assign_cell_types not found. Ensure R/classify_cells.R is loaded.")
  }
  .validate_sce(sce, "infer_cell_types")
  if (!is.null(out_dir)) .validate_character_scalar(out_dir, "out_dir")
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

  if (is.null(protein_normalization) && !is.null(cfg$protein_normalization)) {
    protein_normalization <- cfg$protein_normalization
  }
  if (!is.null(protein_normalization)) {
    protein_normalization <- match.arg(as.character(protein_normalization), c("dsb", "clr"))
    cfg$protein_assay <- unique(c(protein_normalization, cfg$protein_assay %||% character(0)))
  }
  if (!is.null(vdj_chain)) {
    .validate_character_scalar(vdj_chain, "vdj_chain")
    cfg$vdj_chain <- .resolve_vdj_chain(vdj_chain)
  }
  .vmsg(verbose, "Running cell type inference...")
  vis <- visualize_cell_types(
    sce = sce,
    cfg = cfg,
    out_dir = out_dir,
    protein_normalization = protein_normalization,
    vdj_chain = vdj_chain,
    verbose = verbose
  )
  assign <- assign_cell_types(
    sce = vis$sce,
    umap_coords = vis$umap,
    clusters = vis$clusters,
    assignment_mode = "automatic",
    cfg = cfg,
    write_plots = write_plots,
    out_dir = out_dir,
    protein_normalization = protein_normalization,
    vdj_chain = vdj_chain,
    verbose = verbose
  )

  list(
    sce = assign$sce,
    per_cell = assign$per_cell,
    cluster_log = assign$cluster_log,
    cluster_plots = assign$cluster_plots,
    biology_qc_plot = assign$biology_qc_plot,
    config = assign$config
  )
}
