#' @title Cohort oncoprint
#'
#' @description
#'
#' Generate a multi-panel oncoprint combining CNV, SNV, and clinical annotations
#' across cohorts. This wraps the provided cohort oncoprint script into a
#' reusable function.
#'
#' @param sce_list list or NULL; list of SingleCellExperiment objects.
#' @param sce_paths character vector or NULL; paths to `.rds` or `.rda` files containing SCE objects.
#' @param metadata data.frame or NULL; external sample metadata (one row per sample).
#' @param metadata_path character(1) or NULL; path to metadata file (.xlsx/.xls/.csv/.tsv).
#' @param metadata_sample_col character vector; candidate columns for sample IDs in metadata.
#' @param metadata_cohort_col character vector; candidate columns for cohort label in metadata.
#' @param treatment_row_map named character vector or NULL; optional mapping of
#'   oncoprint treatment row labels to metadata columns.
#' @param fish_row_map named character vector or NULL; optional mapping of
#'   oncoprint FISH row labels to metadata columns.
#' @param treatment_cols character vector or NULL; convenience input for
#'   treatment metadata columns. If `treatment_row_map` is NULL, this is
#'   auto-converted to a named map with labels equal to column names.
#' @param fish_cols character vector or NULL; convenience input for FISH
#'   metadata columns. If `fish_row_map` is NULL, this is auto-converted to
#'   a named map with labels equal to column names.
#' @param cohort_labels character vector or NULL; labels for each cohort (used when metadata missing).
#' @param cohort_filter character vector or NULL; restrict to these cohort labels (e.g., "I").
#' @param genes character vector; genes of interest.
#' @param sample_col character vector; candidate columns in colData for sample IDs (e.g., PPID).
#' @param out_path character(1); file path for the output plot.
#' @param sample_order character vector or NULL; explicit sample ordering.
#' @param gain_thr numeric(1); CNV gain threshold.
#' @param loss_thr numeric(1); CNV loss threshold.
#' @param cnv_altExp character(1); CNV altExp name.
#' @param cnv_assay character(1); CNV assay name.
#' @param ngt_assay character vector; NGT assay candidates.
#' @param binary_stage logical(1); if TRUE, render Stage annotation as binary
#'   (known vs unknown). Default FALSE preserves multilevel stage coloring.
#' @param run logical(1); if FALSE, skip saving to disk.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with plot and supporting data frames.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' op <- cohort_oncoprint(sce_list = list(`TAP-0000` = som$sce),
#'                        out_path = tempfile(fileext = ".pdf"), verbose = FALSE)
#' names(op)
#' @export
cohort_oncoprint <- function(
  sce_list = NULL,
  sce_paths = NULL,
  metadata = NULL,
  metadata_path = NULL,
  metadata_sample_col = c("TAP ID", "TAP_ID", "SampleID", "Sample", "sample", "sample_id", "PPID", "Patient", "patient"),
  metadata_cohort_col = c("Cohort", "cohort"),
  treatment_row_map = NULL,
  fish_row_map = NULL,
  treatment_cols = NULL,
  fish_cols = NULL,
  cohort_labels = NULL,
  cohort_filter = NULL,
  genes = c("TNFRSF17","GPRC5D","SLAMF7","DIS3","KRAS","TP53","BRAF","CD38","FCRL5"),
  sample_col = c("PPID", "Sample", "sample", "sample_id", "Patient", "patient"),
  out_path = file.path(.default_results_dir(), "cohort_report", "05_oncoprint", "Combined_Oncoprint_Final_wider.pdf"),
  sample_order = NULL,
  gain_thr = 2.4,
  loss_thr = 1.7,
  cnv_altExp = "CNV",
  cnv_assay = "copy_number",
  ngt_assay = c("ngt", "NGT"),
  binary_stage = FALSE,
  run = TRUE,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "ggplot2", "patchwork", "dplyr", "tidyr", "Matrix", "RColorBrewer"))
  .validate_character_vec(sce_paths, "sce_paths", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(cohort_labels, "cohort_labels", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(cohort_filter, "cohort_filter", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(metadata_sample_col, "metadata_sample_col", allow_null = FALSE, allow_empty = FALSE)
  .validate_character_vec(metadata_cohort_col, "metadata_cohort_col", allow_null = FALSE, allow_empty = TRUE)
  .validate_character_vec(treatment_row_map, "treatment_row_map", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(fish_row_map, "fish_row_map", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(treatment_cols, "treatment_cols", allow_null = TRUE, allow_empty = TRUE)
  .validate_character_vec(fish_cols, "fish_cols", allow_null = TRUE, allow_empty = TRUE)
  if (!is.null(metadata_path)) .validate_character_scalar(metadata_path, "metadata_path")
  .validate_character_vec(genes, "genes", allow_null = FALSE, allow_empty = FALSE)
  .validate_character_vec(sample_col, "sample_col", allow_null = FALSE, allow_empty = FALSE)
  .validate_character_scalar(out_path, "out_path")
  .validate_character_vec(sample_order, "sample_order", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(binary_stage, "binary_stage")
  .validate_logical_scalar(run, "run")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  .oncoprint_pick_col <- function(df, candidates) {
    cand <- candidates[candidates %in% colnames(df)]
    if (!length(cand)) return(rep(NA, nrow(df)))
    df[[cand[1]]]
  }

  .oncoprint_sample_vec <- function(sce) {
    cd <- as.data.frame(SummarizedExperiment::colData(sce))
    if (!nrow(cd)) return(rep(NA_character_, ncol(sce)))
    v <- .oncoprint_pick_col(cd, sample_col)
    v <- as.character(v)
    v[v == ""] <- NA_character_
    if (all(is.na(v))) {
      warning("Sample ID column missing; falling back to NA sample IDs.", call. = FALSE)
    }
    v
  }

  .oncoprint_load_sce <- function(path) {
    ext <- tolower(tools::file_ext(path))
    if (ext == "rds") {
      return(readRDS(path))
    }
    if (ext %in% c("rda", "rdata")) {
      env <- new.env(parent = emptyenv())
      load(path, envir = env)
      objs <- ls(env)
      if (!length(objs)) return(NULL)
      for (obj in objs) {
        val <- get(obj, envir = env)
        if (inherits(val, "SingleCellExperiment")) return(val)
      }
      return(NULL)
    }
    stop("Unsupported file extension: ", path, call. = FALSE)
  }

  .oncoprint_read_metadata <- function(path) {
    ext <- tolower(tools::file_ext(path))
    if (ext %in% c("xlsx", "xls")) {
      .require_pkgs("readxl", attach = FALSE)
      return(readxl::read_excel(path))
    }
    if (ext %in% c("csv")) {
      return(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE))
    }
    if (ext %in% c("tsv", "txt")) {
      return(utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE))
    }
    stop("Unsupported metadata file extension: ", path, call. = FALSE)
  }

  .oncoprint_normalize_row_map <- function(x) {
    if (is.null(x) || !length(x)) return(NULL)
    cols <- as.character(x)
    labels <- names(x)
    if (is.null(labels)) labels <- cols
    labels <- as.character(labels)
    labels[is.na(labels) | !nzchar(labels)] <- cols[is.na(labels) | !nzchar(labels)]
    keep <- !is.na(cols) & nzchar(cols)
    cols <- cols[keep]
    labels <- labels[keep]
    if (!length(cols)) return(NULL)
    labels <- make.unique(labels)
    list(labels = labels, cols = cols)
  }

  .oncoprint_map_from_cols <- function(cols) {
    if (is.null(cols) || !length(cols)) return(NULL)
    cols <- as.character(cols)
    cols <- cols[!is.na(cols) & nzchar(cols)]
    if (!length(cols)) return(NULL)
    names(cols) <- cols
    cols
  }

  .oncoprint_to_binary <- function(v) {
    if (is.logical(v)) return(ifelse(is.na(v), "Gray", ifelse(v, "Black", "Gray")))
    if (is.numeric(v)) return(ifelse(is.na(v), "Gray", ifelse(v > 0, "Black", "Gray")))
    x <- tolower(trimws(as.character(v)))
    pos <- grepl("^(1|true|t|yes|y|pos|positive|exposed|present|detected)$", x, ignore.case = TRUE)
    ifelse(pos, "Black", "Gray")
  }

  .oncoprint_build_custom_rows <- function(tbl, sample_candidates, row_map, key_prefix, row_type) {
    if (is.null(row_map)) return(NULL)
    tbl <- as.data.frame(tbl)
    if (!nrow(tbl)) {
      warning(row_type, " row map provided but source table is empty; skipping custom rows.", call. = FALSE)
      return(NULL)
    }

    sample_ids <- as.character(.oncoprint_pick_col(tbl, sample_candidates))
    sample_ids[sample_ids == ""] <- NA_character_
    if (all(is.na(sample_ids))) {
      warning(row_type, " row map provided but sample ID column was not found in source table; skipping custom rows.", call. = FALSE)
      return(NULL)
    }

    out <- data.frame(SampleID = sample_ids, stringsAsFactors = FALSE)
    keys <- character(0)
    labels <- character(0)
    for (i in seq_along(row_map$cols)) {
      col_nm <- row_map$cols[i]
      lbl <- row_map$labels[i]
      if (!col_nm %in% colnames(tbl)) {
        warning(row_type, " column not found in source table: ", col_nm, " (label: ", lbl, "); skipping.", call. = FALSE)
        next
      }
      key <- paste0(key_prefix, i)
      out[[key]] <- .oncoprint_to_binary(tbl[[col_nm]])
      keys <- c(keys, key)
      labels <- c(labels, lbl)
    }
    if (!length(keys)) return(NULL)

    out <- out[!is.na(out$SampleID) & nzchar(out$SampleID), c("SampleID", keys), drop = FALSE]
    if (!nrow(out)) return(NULL)

    reduce_binary <- function(x) if (any(x == "Black", na.rm = TRUE)) "Black" else "Gray"
    out <- out |>
      dplyr::group_by(SampleID) |>
      dplyr::summarise(dplyr::across(dplyr::all_of(keys), reduce_binary), .groups = "drop")

    list(df = out, keys = keys, labels = labels)
  }

  if (is.null(treatment_row_map)) {
    treatment_row_map <- .oncoprint_map_from_cols(treatment_cols)
  }
  if (is.null(fish_row_map)) {
    fish_row_map <- .oncoprint_map_from_cols(fish_cols)
  }
  treatment_row_map <- .oncoprint_normalize_row_map(treatment_row_map)
  fish_row_map <- .oncoprint_normalize_row_map(fish_row_map)

  if (is.null(sce_list)) {
    if (is.null(sce_paths) || !length(sce_paths)) {
      stop("Provide sce_list or sce_paths.", call. = FALSE)
    }
    sce_list <- lapply(sce_paths, function(p) {
      tryCatch(.oncoprint_load_sce(p), error = function(e) {
        warning("Failed to load SCE: ", p, " (", conditionMessage(e), ")", call. = FALSE)
        NULL
      })
    })
  }
  if (inherits(sce_list, "SingleCellExperiment")) {
    sce_list <- list(sce_list)
  }
  if (is.list(sce_list) && length(sce_list)) {
    keep_sce <- vapply(sce_list, function(x) inherits(x, "SingleCellExperiment"), logical(1))
    dropped <- sum(!keep_sce)
    if (dropped > 0) {
      warning("Dropping ", dropped, " non-SCE entry/entries from sce_list.", call. = FALSE)
      sce_list <- sce_list[keep_sce]
    }
  }
  if (!is.list(sce_list) || !length(sce_list)) {
    stop("sce_list must contain at least one SCE.", call. = FALSE)
  }

  n_sce <- length(sce_list)
  if (is.null(cohort_labels) || length(cohort_labels) != n_sce) {
    cohort_labels <- names(sce_list)
  }
  if (is.null(cohort_labels) || length(cohort_labels) != n_sce || any(!nzchar(cohort_labels))) {
    cohort_labels <- paste0("C", seq_len(n_sce))
  }

  make_patient_df_from_table <- function(
    cd,
    sample_candidates,
    cohort_candidates = NULL,
    cohort_label = NULL,
    allow_fallback = TRUE
  ) {
    cd <- as.data.frame(cd)
    if (!nrow(cd)) {
      return(tibble::tibble(
        SampleID = character(0), Cohort = character(0), LinesOfTreatment = numeric(0),
        DaysSinceDiagnosis = numeric(0), RefractoryStatus = character(0),
        AntiBCMAExposure = character(0), CD38Exposure = character(0),
        Bcl2Exposure = character(0), IMIDExposure = character(0),
        PIExposure = character(0), VitalStatus = character(0),
        Stage = character(0), Age = numeric(0),
        FISH_Hyperdiploid = character(0), FISH_t_11_14 = character(0),
        FISH_t_4_14 = character(0), FISH_del_17p = character(0)
      ))
    }

    cd$SampleID <- as.character(.oncoprint_pick_col(cd, sample_candidates))
    cd$SampleID[cd$SampleID == ""] <- NA_character_
    if (all(is.na(cd$SampleID))) {
      if (!allow_fallback) {
        stop("No sample ID column found in metadata. Candidates: ",
             paste(sample_candidates, collapse = ", "), call. = FALSE)
      }
      cd$SampleID <- if (!is.null(cohort_label)) paste0(cohort_label, "_sample") else "sample"
    }

    get_exposure <- function(v) {
      if (is.logical(v)) return(ifelse(v, "Exposed", "Not Exposed"))
      if (is.numeric(v)) return(ifelse(v > 0, "Exposed", "Not Exposed"))
      if (is.character(v)) {
        return(
          dplyr::case_when(
            grepl("^(pos|exposed|yes|true|1)", v, ignore.case = TRUE) ~ "Exposed",
            grepl("^(neg|not|no|0)", v, ignore.case = TRUE) ~ "Not Exposed",
            TRUE ~ "Unknown"
          )
        )
      }
      rep("Unknown", length(v))
    }

    pick_col <- function(df, ...) {
      nms <- c(...)
      hit <- nms[nms %in% names(df)]
      if (!length(hit)) return(rep(NA, nrow(df)))
      df[[hit[1]]]
    }

    bcma_exp <- get_exposure(pick_col(cd, "Prior.BCMA.Exposure", "Anti.BCMA", "Anti.BCMA.1"))
    cd38_exp <- get_exposure(pick_col(cd, "Anti.CD38", "Anti.CD38.1"))
    bcl2_exp <- get_exposure(pick_col(cd, "BCL2.inhibitor", "BCL2.inhibitor.1"))
    imid_exp <- get_exposure(pick_col(cd, "IMiD", "IMiD.x", "IMiD.y", "IMID.cycles"))
    pi_exp   <- get_exposure(pick_col(cd, "Proteasome.inhibitor", "Proteasome.inhibitor.1", "PI.cycles"))

    fish_raw <- pick_col(cd, "FISH.results", "FISH.nomenclature")
    fish_del17 <- dplyr::coalesce(pick_col(cd, "del17p"), grepl("del\\(17p\\)", fish_raw, ignore.case = TRUE))
    fish_t1114 <- dplyr::coalesce(pick_col(cd, "t.11.14.", "t.11.14..1"), grepl("t\\(11;14\\)", fish_raw, ignore.case = TRUE))
    fish_t414  <- dplyr::coalesce(pick_col(cd, "t.4.14.", "t.4.14..1"), grepl("t\\(4;14\\)", fish_raw, ignore.case = TRUE))
    fish_hyper <- grepl("Hyperdiploid", fish_raw, ignore.case = TRUE)

    cohort_vec <- NULL
    if (!is.null(cohort_candidates) && length(cohort_candidates)) {
      cohort_vec <- .oncoprint_pick_col(cd, cohort_candidates)
    }
    cohort_vec <- as.character(cohort_vec)
    cohort_vec[cohort_vec == ""] <- NA_character_
    if (all(is.na(cohort_vec))) {
      cohort_vec <- if (!is.null(cohort_label)) rep(cohort_label, nrow(cd)) else rep("Unknown", nrow(cd))
    }

    tibble::tibble(
      SampleID           = cd$SampleID,
      Cohort             = cohort_vec,
      LinesOfTreatment   = suppressWarnings(as.numeric(pick_col(cd, "Number.of.Treatment.Lines"))),
      DaysSinceDiagnosis = suppressWarnings(as.numeric(pick_col(cd, "Days.Since.Diagnosis", "Days.from.Diagnosis"))),
      RefractoryStatus   = pick_col(cd, "Treatment.status", "Treatment.status.1"),
      AntiBCMAExposure   = bcma_exp,
      CD38Exposure       = cd38_exp,
      Bcl2Exposure       = bcl2_exp,
      IMIDExposure       = imid_exp,
      PIExposure         = pi_exp,
      VitalStatus        = pick_col(cd, "Vital.Status", "Vital.Status.1"),
      Stage              = pick_col(cd, "Stage"),
      Age                = suppressWarnings(as.numeric(pick_col(cd, "Age", "Age.at.Biopsy"))),
      FISH_Hyperdiploid  = fish_hyper,
      FISH_t_11_14       = fish_t1114,
      FISH_t_4_14        = fish_t414,
      FISH_del_17p       = fish_del17
    ) |>
      dplyr::mutate(dplyr::across(where(is.character), ~tidyr::replace_na(., "Unknown"))) |>
      dplyr::distinct(SampleID, .keep_all = TRUE)
  }

  make_patient_df <- function(sce, cohort_label) {
    cd <- as.data.frame(SummarizedExperiment::colData(sce))
    make_patient_df_from_table(cd, sample_candidates = sample_col, cohort_label = cohort_label, allow_fallback = TRUE)
  }

  if (!is.null(metadata_path) && is.null(metadata)) {
    metadata <- .oncoprint_read_metadata(metadata_path)
  }
  if (!is.null(metadata) && !is.data.frame(metadata)) {
    metadata <- as.data.frame(metadata)
  }

  sce_sample_ids <- unique(unlist(lapply(sce_list, function(sce) {
    unique(.oncoprint_sample_vec(sce))
  })))
  sce_sample_ids <- sce_sample_ids[!is.na(sce_sample_ids) & nzchar(sce_sample_ids)]

  if (!is.null(metadata)) {
    patient_history <- make_patient_df_from_table(
      metadata,
      sample_candidates = metadata_sample_col,
      cohort_candidates = metadata_cohort_col,
      allow_fallback = FALSE
    )
  } else {
    patient_history <- dplyr::bind_rows(
      lapply(seq_along(sce_list), function(i) make_patient_df(sce_list[[i]], cohort_labels[i]))
    )
  }

  patient_history <- patient_history |>
    dplyr::distinct(SampleID, .keep_all = TRUE)

  custom_source_tbl <- NULL
  custom_sample_candidates <- sample_col
  if (!is.null(metadata)) {
    custom_source_tbl <- metadata
    custom_sample_candidates <- metadata_sample_col
  } else if (!is.null(treatment_row_map) || !is.null(fish_row_map)) {
    custom_source_tbl <- dplyr::bind_rows(lapply(sce_list, function(sce) as.data.frame(SummarizedExperiment::colData(sce))))
  }

  custom_treatment_rows <- .oncoprint_build_custom_rows(
    tbl = custom_source_tbl,
    sample_candidates = custom_sample_candidates,
    row_map = treatment_row_map,
    key_prefix = ".tx_custom_",
    row_type = "Treatment"
  )
  custom_fish_rows <- .oncoprint_build_custom_rows(
    tbl = custom_source_tbl,
    sample_candidates = custom_sample_candidates,
    row_map = fish_row_map,
    key_prefix = ".fish_custom_",
    row_type = "FISH"
  )

  if (!is.null(custom_treatment_rows)) {
    patient_history <- patient_history |>
      dplyr::left_join(custom_treatment_rows$df, by = "SampleID")
  }
  if (!is.null(custom_fish_rows)) {
    patient_history <- patient_history |>
      dplyr::left_join(custom_fish_rows$df, by = "SampleID")
  }

  patient_history$Cohort <- as.character(patient_history$Cohort)
  if (!is.null(cohort_filter) && length(cohort_filter)) {
    cohort_filter <- as.character(cohort_filter)
    cohort_vals <- patient_history$Cohort
    cohort_known <- any(!is.na(cohort_vals) & nzchar(cohort_vals) & cohort_vals != "Unknown")
    if (!cohort_known) {
      warning("cohort_filter requested but Cohort column is missing/Unknown; ignoring filter.", call. = FALSE)
    } else {
      patient_history <- patient_history[patient_history$Cohort %in% cohort_filter, , drop = FALSE]
      if (!nrow(patient_history)) {
        warning("No samples matched cohort_filter; oncoprint will be empty.", call. = FALSE)
      }
    }
  }

  if (length(sce_sample_ids)) {
    keep <- patient_history$SampleID %in% sce_sample_ids
    if (any(keep)) {
      patient_history <- patient_history[keep, , drop = FALSE]
    } else {
      warning("No overlap between metadata sample IDs and SCE sample IDs.", call. = FALSE)
    }
  }

  cohort_rank_vec <- function(x) {
    ux <- toupper(trimws(as.character(x)))
    out <- rep(99L, length(ux))
    out[ux %in% c("I", "1", "COHORT I", "COHORT 1", "COHORT_I")] <- 1L
    out[ux %in% c("II", "2", "COHORT II", "COHORT 2", "COHORT_II")] <- 2L
    out
  }

  format_sample_label <- function(x) {
    s <- as.character(x)
    u <- toupper(s)
    if (grepl("TAP-?0535", u, perl = TRUE)) {
      if (grepl("MNCA", u, perl = TRUE)) return("0535-MNCa")
      if (grepl("MNCB", u, perl = TRUE)) return("0535-MNCb")
      return("0535")
    }
    if (grepl("TAP-?0066-(?:0?1|O1)", u, perl = TRUE) || (grepl("TAP-?0066", u, perl = TRUE) && grepl("PRE", u, perl = TRUE))) {
      return("0066-01")
    }
    if (grepl("TAP-?0066-(?:0?2|O2)", u, perl = TRUE) || (grepl("TAP-?0066", u, perl = TRUE) && grepl("C5", u, perl = TRUE))) {
      return("0066-02")
    }
    m <- regexec("TAP-?([0-9]{4})", u, perl = TRUE)
    g <- regmatches(u, m)[[1]]
    if (length(g) >= 2) return(g[2])
    s
  }

  if (is.null(sample_order) || !length(sample_order)) {
    sample_order <- patient_history |>
      dplyr::mutate(.cohort_rank = cohort_rank_vec(Cohort)) |>
      dplyr::arrange(.cohort_rank, SampleID) |>
      dplyr::pull(SampleID)
  }
  sample_order <- unique(as.character(sample_order))
  sample_order <- sample_order[sample_order %in% patient_history$SampleID]
  sample_order <- c(sample_order, setdiff(patient_history$SampleID, sample_order))
  if (!length(sample_order) && nrow(patient_history)) {
    sample_order <- patient_history$SampleID
  }
  label_source <- stats::setNames(sample_order, sample_order)
  label_cols <- intersect(c("TAP ID", "TAP_ID"), colnames(patient_history))
  if (length(label_cols)) {
    src_col <- label_cols[1]
    src_map <- patient_history |>
      dplyr::mutate(.sid = as.character(SampleID), .src = as.character(.data[[src_col]])) |>
      dplyr::group_by(.sid) |>
      dplyr::summarise(
        .src = dplyr::first(.src[!is.na(.src) & nzchar(.src)]),
        .groups = "drop"
      )
    hit <- match(sample_order, src_map$.sid)
    src_vals <- src_map$.src[hit]
    use_src <- !is.na(src_vals) & nzchar(src_vals)
    label_source[use_src] <- src_vals[use_src]
  }
  sample_labels <- setNames(vapply(sample_order, function(sid) {
    src <- label_source[[sid]]
    if (grepl("TAP-?0535", toupper(sid), perl = TRUE) && grepl("MNC[AB]", toupper(sid), perl = TRUE)) {
      src <- sid
    }
    format_sample_label(src)
  }, character(1)), sample_order)

  process_cnv <- function(sce, genes) {
    empty_cnv <- data.frame(SampleID = character(), Gene = character(), CNV = character())

    .norm_chr <- function(x) {
      x <- toupper(trimws(as.character(x)))
      x[!nzchar(x)] <- NA_character_
      x <- sub("^CHR", "", x)
      x[x == "M"] <- "MT"
      x
    }

    .split_genes <- function(x) {
      x <- as.character(x)
      x[is.na(x)] <- ""
      strsplit(x, "[,;]")
    }

    alt_name <- .resolve_altExp_name(sce, cnv_altExp, error_if_missing = FALSE)
    if (is.null(alt_name)) return(empty_cnv)
    alt <- SingleCellExperiment::altExp(sce, alt_name)

    cnv_assay_name <- .resolve_assay_name(alt, cnv_assay, error_if_missing = FALSE)
    if (is.null(cnv_assay_name)) return(empty_cnv)
    mat <- SummarizedExperiment::assay(alt, cnv_assay_name)
    if (is.null(mat) || !nrow(mat) || !ncol(mat)) return(empty_cnv)
    if (is.null(rownames(mat))) rownames(mat) <- paste0("bin_", seq_len(nrow(mat)))

    alt_rd <- as.data.frame(SummarizedExperiment::rowData(alt))
    if (!nrow(alt_rd)) return(empty_cnv)

    n_bins <- min(nrow(mat), nrow(alt_rd))
    if (n_bins < 1L) return(empty_cnv)
    if (n_bins < nrow(mat)) mat <- mat[seq_len(n_bins), , drop = FALSE]
    if (n_bins < nrow(alt_rd)) alt_rd <- alt_rd[seq_len(n_bins), , drop = FALSE]

    gene_lookup <- setNames(as.character(genes), toupper(as.character(genes)))
    gene_map <- data.frame(bin = character(), Gene = character(), stringsAsFactors = FALSE)

    # Preferred path: CNV rowData already has per-bin gene labels.
    alt_gene_col <- .resolve_colname(alt_rd, c("GENE", "Gene", "gene", "Gene.refGene"), error_if_missing = FALSE)
    if (!is.null(alt_gene_col)) {
      gene_list <- .split_genes(alt_rd[[alt_gene_col]])
      idx_rep <- rep(seq_len(n_bins), lengths(gene_list))
      tok <- trimws(unlist(gene_list, use.names = FALSE))
      tok_key <- toupper(tok)
      keep_tok <- nzchar(tok_key) & tok_key %in% names(gene_lookup)
      if (any(keep_tok)) {
        gene_map <- data.frame(
          bin = rownames(mat)[idx_rep[keep_tok]],
          Gene = unname(gene_lookup[tok_key[keep_tok]]),
          stringsAsFactors = FALSE
        )
      }
    }

    # Fallback path: map oncoplot genes to CNV bins by SNV rowData CHROM/POS overlap.
    if (!nrow(gene_map)) {
      cnv_chr_col <- .resolve_colname(alt_rd, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
      cnv_start_col <- .resolve_colname(alt_rd, c("START", "startPos", "start", "start_pos"), error_if_missing = FALSE)
      cnv_end_col <- .resolve_colname(alt_rd, c("END", "endPos", "end", "end_pos"), error_if_missing = FALSE)
      rd <- as.data.frame(SummarizedExperiment::rowData(sce))
      rd_gene_col <- .resolve_colname(rd, c("Gene.refGene", "Gene.refGene_annovar", "Gene", "gene", "gene_name", "SYMBOL"), error_if_missing = FALSE)
      rd_chr_col <- .resolve_colname(rd, c("CHROM", "Chr", "chr", "chrom"), error_if_missing = FALSE)
      rd_pos_col <- .resolve_colname(rd, c("POS", "Start", "start", "start_pos"), error_if_missing = FALSE)

      if (!is.null(cnv_chr_col) && !is.null(cnv_start_col) && !is.null(cnv_end_col) &&
          !is.null(rd_gene_col) && !is.null(rd_chr_col) && !is.null(rd_pos_col)) {
        cnv_chr <- .norm_chr(alt_rd[[cnv_chr_col]])
        cnv_start <- suppressWarnings(as.numeric(alt_rd[[cnv_start_col]]))
        cnv_end <- suppressWarnings(as.numeric(alt_rd[[cnv_end_col]]))
        swap <- is.finite(cnv_start) & is.finite(cnv_end) & (cnv_end < cnv_start)
        if (any(swap)) {
          tmp <- cnv_start[swap]
          cnv_start[swap] <- cnv_end[swap]
          cnv_end[swap] <- tmp
        }

        var_gene_list <- .split_genes(rd[[rd_gene_col]])
        var_chr <- .norm_chr(rd[[rd_chr_col]])
        var_pos <- suppressWarnings(as.numeric(rd[[rd_pos_col]]))
        var_ok <- !is.na(var_chr) & is.finite(var_pos)
        var_idx <- which(var_ok & lengths(var_gene_list) > 0L)

        if (length(var_idx)) {
          idx_rep <- rep(var_idx, lengths(var_gene_list[var_idx]))
          tok <- trimws(unlist(var_gene_list[var_idx], use.names = FALSE))
          tok_key <- toupper(tok)
          keep_tok <- nzchar(tok_key) & tok_key %in% names(gene_lookup)
          if (any(keep_tok)) {
            gene_pos_df <- data.frame(
              Gene = unname(gene_lookup[tok_key[keep_tok]]),
              Chr = var_chr[idx_rep[keep_tok]],
              Pos = var_pos[idx_rep[keep_tok]],
              stringsAsFactors = FALSE
            )
            gene_pos_df <- gene_pos_df[!is.na(gene_pos_df$Chr) & is.finite(gene_pos_df$Pos), , drop = FALSE]

            if (nrow(gene_pos_df)) {
              gene_coord <- gene_pos_df |>
                dplyr::group_by(Gene, Chr) |>
                dplyr::summarise(n = dplyr::n(), Pos = stats::median(Pos), .groups = "drop") |>
                dplyr::arrange(Gene, dplyr::desc(n)) |>
                dplyr::group_by(Gene) |>
                dplyr::slice(1) |>
                dplyr::ungroup() |>
                dplyr::select(Gene, Chr, Pos)

              mapped <- lapply(seq_len(nrow(gene_coord)), function(i) {
                hit <- which(
                  !is.na(cnv_chr) & is.finite(cnv_start) & is.finite(cnv_end) &
                    cnv_chr == gene_coord$Chr[i] &
                    cnv_start <= gene_coord$Pos[i] &
                    cnv_end >= gene_coord$Pos[i]
                )
                if (!length(hit)) return(NULL)
                if (length(hit) > 1L) {
                  seg_width <- cnv_end[hit] - cnv_start[hit]
                  hit <- hit[which.min(seg_width)]
                }
                data.frame(
                  bin = rownames(mat)[hit[1]],
                  Gene = gene_coord$Gene[i],
                  stringsAsFactors = FALSE
                )
              })
              gene_map <- dplyr::bind_rows(mapped)
            }
          }
        }
      }
    }

    if (!nrow(gene_map)) return(empty_cnv)
    gene_map <- dplyr::distinct(gene_map, bin, Gene, .keep_all = TRUE)

    sample_vec <- .oncoprint_sample_vec(sce)
    cd <- as.data.frame(SummarizedExperiment::colData(sce))
    class_col <- .resolve_colname(
      cd,
      c("cell_classification", "CellClassification", "classification", "Classification", "cell_type", "CellType"),
      error_if_missing = FALSE
    )
    if (is.null(class_col)) {
      warning("No cell classification column found; skipping CNV for this SCE in tumor-only mode.", call. = FALSE)
      return(empty_cnv)
    }
    class_vec <- tolower(trimws(as.character(cd[[class_col]])))
    tumor_flag <- class_vec %in% c("tumor", "malignant", "myeloma", "mm")
    keep_cells <- !is.na(sample_vec) & !is.na(tumor_flag) & tumor_flag
    sample_vec <- sample_vec[keep_cells]
    mat <- mat[, keep_cells, drop = FALSE]
    if (!ncol(mat)) return(empty_cnv)

    idx_list <- split(seq_along(sample_vec), sample_vec)
    if (!length(idx_list)) return(empty_cnv)

    mean_mat <- vapply(idx_list, function(ix) {
      rowMeans(mat[, ix, drop = FALSE], na.rm = TRUE)
    }, numeric(nrow(mat)))
    colnames(mean_mat) <- names(idx_list)

    mean_df <- as.data.frame(mean_mat[gene_map$bin, , drop = FALSE]) |>
      tibble::rownames_to_column("bin") |>
      tidyr::pivot_longer(-bin, names_to = "SampleID", values_to = "Copy") |>
      dplyr::left_join(gene_map, by = "bin") |>
      dplyr::group_by(SampleID, Gene) |>
      dplyr::summarise(Copy = mean(Copy, na.rm = TRUE), .groups = "drop") |>
      dplyr::mutate(
        CNV = dplyr::case_when(
          Copy > gain_thr ~ "Amplification",
          Copy < loss_thr ~ "Deletion",
          TRUE ~ "Neutral"
        )
      ) |>
      dplyr::select(SampleID, Gene, CNV)

    mean_df
  }

  process_snv <- function(sce, genes) {
    gene_vec <- .safe_rowdata_vec(sce, c("Gene.refGene", "Gene.refGene_annovar", "Gene", "gene", "gene_name"))
    var_type <- .safe_rowdata_vec(sce, c("variant_type", "VariantType", "Type"), default = NA_character_)
    exonic_vec <- .safe_rowdata_vec(sce, c("ExonicFunc.refGene", "ExonicFunc.refGene_annovar", "ExonicFunc"), default = NA_character_)
    exonic_vec <- trimws(as.character(exonic_vec))
    ref_vec <- toupper(trimws(as.character(.safe_rowdata_vec(sce, c("REF", "Ref"), default = NA_character_))))
    alt_vec <- toupper(trimws(as.character(.safe_rowdata_vec(sce, c("ALT", "Alt"), default = NA_character_))))
    non_impactful <- c("synonymous SNV", "intronic", "unknown", "")
    classify_snv_type <- function(exonic_label, ref, alt) {
      if (is.na(exonic_label) || exonic_label != "nonsynonymous SNV") return(exonic_label)
      if (is.na(ref) || is.na(alt) || nchar(ref) != 1L || nchar(alt) != 1L) return(exonic_label)
      if (paste0(ref, alt) %in% c("AG", "GA", "CT", "TC")) {
        return("missense transition")
      }
      "missense transversion"
    }

    keep <- gene_vec %in% genes &
      !tolower(var_type) %in% "germline" &
      !tolower(exonic_vec) %in% tolower(non_impactful)
    if (!any(keep)) {
      return(tibble::tibble(
        SampleID = character(),
        Gene = character(),
        SNVType = character(),
        CellCount = integer()
      ))
    }

    ngt_name <- .resolve_assay_name(sce, ngt_assay, error_if_missing = FALSE)
    if (is.null(ngt_name)) {
      return(tibble::tibble(
        SampleID = character(),
        Gene = character(),
        SNVType = character(),
        CellCount = integer()
      ))
    }

    ngt <- SummarizedExperiment::assay(sce, ngt_name)[keep, , drop = FALSE]
    cells_with_mut <- which(ngt > 0, arr.ind = TRUE)
    if (!nrow(cells_with_mut)) {
      return(tibble::tibble(
        SampleID = character(),
        Gene = character(),
        SNVType = character(),
        CellCount = integer()
      ))
    }

    sample_vec <- .oncoprint_sample_vec(sce)
    tibble::tibble(
      CellID = colnames(ngt)[cells_with_mut[, 2]],
      Gene = gene_vec[keep][cells_with_mut[, 1]],
      SNVType = vapply(
        seq_len(nrow(cells_with_mut)),
        function(i) classify_snv_type(
          exonic_vec[keep][cells_with_mut[i, 1]],
          ref_vec[keep][cells_with_mut[i, 1]],
          alt_vec[keep][cells_with_mut[i, 1]]
        ),
        FUN.VALUE = character(1)
      )
    ) |>
      dplyr::mutate(
        SampleID = sample_vec[match(CellID, colnames(sce))]
      ) |>
      dplyr::filter(!is.na(SampleID)) |>
      dplyr::distinct(SampleID, Gene, SNVType, CellID, .keep_all = TRUE) |>
      dplyr::count(SampleID, Gene, SNVType, name = "CellCount")
  }

  cnv_data <- dplyr::bind_rows(lapply(sce_list, process_cnv, genes = genes)) |>
    dplyr::distinct(SampleID, Gene, .keep_all = TRUE)
  mutation_data <- dplyr::bind_rows(lapply(sce_list, process_snv, genes = genes)) |>
    dplyr::group_by(SampleID, Gene, SNVType) |>
    dplyr::summarise(CellCount = sum(CellCount), .groups = "drop_last") |>
    dplyr::arrange(dplyr::desc(CellCount), SNVType) |>
    dplyr::slice_head(n = 1L) |>
    dplyr::ungroup()

  patient_history <- patient_history |>
    dplyr::mutate(SampleID = factor(SampleID, levels = sample_order))

  onco_df <- expand.grid(
    SampleID = sample_order,
    Gene = genes,
    stringsAsFactors = FALSE
  ) |>
    dplyr::left_join(cnv_data, by = c("SampleID", "Gene")) |>
    dplyr::left_join(mutation_data, by = c("SampleID", "Gene")) |>
    dplyr::mutate(
      SampleID = factor(SampleID, levels = sample_order),
      CNV = tidyr::replace_na(CNV, "Neutral"),
      SNVType = tidyr::replace_na(SNVType, "No SNV"),
      CellCount = tidyr::replace_na(CellCount, 0L),
      Mutation = SNVType != "No SNV"
    )

  cnv_cols     <- c(Amplification = "#d53e4f", Deletion = "#3288bd", Neutral = "#dcdcdc")
  snv_levels <- sort(unique(as.character(onco_df$SNVType)))
  snv_levels <- snv_levels[!is.na(snv_levels) & nzchar(snv_levels) & snv_levels != "No SNV"]
  snv_named_cols <- c(
    `missense transition` = "#baffc9",
    `missense transversion` = "#bae1ff",
    stopgain = "#ffb3ba"
  )
  remaining_snv <- setdiff(snv_levels, names(snv_named_cols))
  if (length(remaining_snv)) {
    fallback_pal <- c("#bae1ff", "#ffffba", "#ffb3ba")
    fallback_pal <- rep(fallback_pal, length.out = length(remaining_snv))
    snv_named_cols <- c(snv_named_cols, stats::setNames(fallback_pal, remaining_snv))
  }
  snv_cols <- c(snv_named_cols[snv_levels], `No SNV` = "#dcdcdc")
  binary_cols  <- c(`Black` = "black", `Gray` = "#bdbdbd")
  therapy_cols <- c(Exposed = "black", `Not Exposed` = "#bdbdbd", Unknown = "#bdbdbd")
  vital_cols   <- c(Alive = "#bdbdbd", Dead = "black", Unknown = "#bdbdbd")
  fish_cols    <- c(`TRUE` = "black", `FALSE` = "#bdbdbd", Unknown = "#bdbdbd")

  default_treatment_specs <- data.frame(
    label = c("anti-BCMA", "anti-CD38", "anti-BCL2", "IMiD", "PI"),
    col = c("AntiBCMAExposure", "CD38Exposure", "Bcl2Exposure", "IMIDExposure", "PIExposure"),
    stringsAsFactors = FALSE
  )
  default_fish_specs <- data.frame(
    label = c("Hyperdip", "t(11;14)", "t(4;14)", "del(17p)"),
    col = c("FISH_Hyperdiploid", "FISH_t_11_14", "FISH_t_4_14", "FISH_del_17p"),
    stringsAsFactors = FALSE
  )

  stage_vals <- sort(unique(as.character(patient_history$Stage)))
  stage_vals <- stage_vals[!is.na(stage_vals) & nzchar(stage_vals)]
  if (isTRUE(binary_stage)) {
    stage_cols <- c(Known = "black", Unknown = "#bdbdbd")
    patient_history$StagePlot <- ifelse(
      !is.na(patient_history$Stage) & nzchar(patient_history$Stage) & patient_history$Stage != "Unknown",
      "Known",
      "Unknown"
    )
  } else if (!length(stage_vals)) {
    stage_cols <- c(Unknown = "#bdbdbd")
    patient_history$StagePlot <- "Unknown"
  } else if (length(stage_vals) < 3) {
    pal <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(3, "YlGnBu"))(length(stage_vals))
    stage_cols <- setNames(pal, stage_vals)
    patient_history$StagePlot <- as.character(patient_history$Stage)
  } else {
    stage_cols <- setNames(RColorBrewer::brewer.pal(length(stage_vals), "YlGnBu"), stage_vals)
    patient_history$StagePlot <- as.character(patient_history$Stage)
  }
  patient_history$TxHistoryBinary <- ifelse(
    !is.na(patient_history$LinesOfTreatment) & is.finite(patient_history$LinesOfTreatment) & patient_history$LinesOfTreatment > 0,
    "Black",
    "Gray"
  )

  tile_panel <- function(y_lab, fill_var, palette, data = patient_history) {
    data <- data |>
      dplyr::mutate(.row_lab = y_lab)
    ggplot2::ggplot(data, ggplot2::aes(x = SampleID, y = .row_lab, fill = .data[[fill_var]])) +
      ggplot2::geom_tile(color = "white", linewidth = .4) +
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::labs(y = NULL) +
      ggplot2::scale_fill_manual(values = palette, na.value = "#bdbdbd") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(face = "bold", size = 9, hjust = 1, margin = ggplot2::margin(r = -8, unit = "pt")),
        axis.ticks.y = ggplot2::element_blank(),
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        legend.title = ggplot2::element_blank(),
        legend.text = ggplot2::element_text(size = 6),
        legend.key.size = grid::unit(0.3, "cm"),
        plot.margin = ggplot2::margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")
      )
  }

  maybe_tile_panel <- function(y_lab, fill_var, palette, data = patient_history, require_any = NULL, drop_if_all = NULL) {
    vals <- as.character(data[[fill_var]])
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (!length(vals)) return(NULL)
    if (!is.null(require_any) && !any(vals %in% require_any)) return(NULL)
    if (!is.null(drop_if_all) && all(vals %in% drop_if_all)) return(NULL)
    tile_panel(y_lab, fill_var, palette, data = data)
  }

  p_age <- ggplot2::ggplot(patient_history, ggplot2::aes(x = SampleID, y = 1, fill = Age)) +
    ggplot2::geom_tile(color = "white", linewidth = .4) +
    ggplot2::labs(y = "Age") +
    ggplot2::scale_fill_viridis_c() +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_text(angle = 0, vjust = .5, face = "bold", size = 9),
                   panel.grid = ggplot2::element_blank(),
                   legend.title = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 6),
                   legend.key.size = grid::unit(0.3, "cm"))

  p_lines <- maybe_tile_panel("Tx Lines", "TxHistoryBinary", binary_cols, require_any = "Black")

  if (!is.null(custom_treatment_rows) && length(custom_treatment_rows$keys)) {
    tx_panels <- lapply(seq_along(custom_treatment_rows$keys), function(i) {
      maybe_tile_panel(custom_treatment_rows$labels[i], custom_treatment_rows$keys[i], binary_cols, require_any = "Black")
    })
  } else {
    tx_panels <- lapply(seq_len(nrow(default_treatment_specs)), function(i) {
      maybe_tile_panel(default_treatment_specs$label[i], default_treatment_specs$col[i], therapy_cols, require_any = "Exposed")
    })
  }
  tx_panels <- Filter(Negate(is.null), tx_panels)

  if (!is.null(custom_fish_rows) && length(custom_fish_rows$keys)) {
    fish_panels <- lapply(seq_along(custom_fish_rows$keys), function(i) {
      maybe_tile_panel(custom_fish_rows$labels[i], custom_fish_rows$keys[i], binary_cols)
    })
  } else {
    fish_panels <- lapply(seq_len(nrow(default_fish_specs)), function(i) {
      maybe_tile_panel(default_fish_specs$label[i], default_fish_specs$col[i], fish_cols, require_any = "TRUE")
    })
  }
  fish_panels <- Filter(Negate(is.null), fish_panels)

  p_vital    <- maybe_tile_panel("Vital", "VitalStatus", vital_cols, drop_if_all = "Unknown")
  p_stage    <- maybe_tile_panel("Stage", "StagePlot", stage_cols, drop_if_all = "Unknown")

  patient_history <- patient_history |>
    dplyr::mutate(
      .cohort_rank = cohort_rank_vec(Cohort),
      SampleID = factor(SampleID, levels = sample_order)
    ) |>
    dplyr::arrange(.cohort_rank, SampleID)

  cohort_vals <- unique(as.character(patient_history$Cohort))
  cohort_vals <- cohort_vals[!is.na(cohort_vals) & nzchar(cohort_vals)]
  if (!length(cohort_vals)) {
    cohort_pal <- c(Unknown = "#bdbdbd")
  } else if (all(c("I", "II") %in% cohort_vals)) {
    cohort_pal <- c(I = "grey30", II = "grey70")
  } else {
    cohort_pal <- stats::setNames(
      grDevices::gray.colors(length(cohort_vals), start = 0.25, end = 0.75),
      cohort_vals
    )
  }

  cohort_strip <- ggplot2::ggplot(patient_history, ggplot2::aes(x = SampleID, y = 1, fill = Cohort)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_manual(values = cohort_pal, na.value = "#bdbdbd") +
    ggplot2::scale_x_discrete(labels = sample_labels, drop = FALSE) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 9),
      axis.text.y = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "none"
    )

  main_onco <- ggplot2::ggplot(onco_df, ggplot2::aes(x = SampleID, y = Gene)) +
    ggplot2::geom_tile(ggplot2::aes(fill = SNVType), color = "white", linewidth = .4) +
    ggplot2::geom_point(data = subset(onco_df, Mutation), shape = 21, size = 2.5, fill = "black", colour = "white") +
    ggplot2::scale_fill_manual(values = snv_cols) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 9),
                   panel.grid = ggplot2::element_blank(),
                   legend.position = "bottom",
                   legend.title = ggplot2::element_blank())

  annotation_panels <- Filter(Negate(is.null), c(fish_panels, tx_panels, list(p_lines, p_vital, p_stage)))
  if (!length(annotation_panels)) {
    annotation_panels <- list(ggplot2::ggplot() + ggplot2::theme_void())
  }
  top_panels <- patchwork::wrap_plots(annotation_panels, ncol = 1)
  n_annotation <- length(annotation_panels)

  final_plot <- ((top_panels & ggplot2::theme(plot.margin = ggplot2::margin(t = 0, b = 0, unit = "pt"))) /
                   main_onco / cohort_strip) +
    patchwork::plot_layout(
      heights = c(rep(1, n_annotation), 15, 1),
      guides = "collect"
    ) &
    ggplot2::theme(plot.margin = ggplot2::margin(t = 1, b = 1, unit = "pt"))

  if (isTRUE(run)) {
    dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(out_path, final_plot, width = 12, height = 6, units = "in")
  } else {
    .vmsg(verbose, "run=FALSE; skipping oncoprint save.")
  }

  list(
    plot = final_plot,
    out_path = out_path,
    patient_history = patient_history,
    cnv_data = cnv_data,
    mutation_data = mutation_data,
    onco_df = onco_df
  )
}

#' @title Run cohort oncoprint with SCE auto-discovery
#'
#' @description
#'
#' Discover one SCE file per sample folder (most recently modified `.sce*` file)
#' and run `cohort_oncoprint()` end-to-end.
#'
#' @param results_dir character(1); directory containing per-sample folders.
#' @param metadata data.frame or NULL; optional external sample metadata.
#' @param metadata_path character(1) or NULL; path to metadata file.
#' @param sample_dir_pattern character vector or NULL; optional regex filters
#'   applied to sample folder names.
#' @param sce_pattern character(1); regex used to detect SCE files.
#' @param include_root logical(1); if TRUE, also search `results_dir` itself.
#' @param strict logical(1); if TRUE, error when any selected folder has no SCE.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... additional arguments passed to `cohort_oncoprint()`.
#' @return list with oncoprint result, selected SCE paths, and discovery manifest.
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "TAP-0000"), recursive = TRUE, showWarnings = FALSE)
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' saveRDS(som$sce, file.path(res_dir, "TAP-0000", "TAP-0000.sce.rds"))
#' op <- cohort_oncoprint_autodiscover(res_dir,
#'                                     out_path = tempfile(fileext = ".pdf"),
#'                                     verbose = FALSE)
#' names(op)
#' @export
cohort_oncoprint_autodiscover <- function(
  results_dir,
  metadata = NULL,
  metadata_path = NULL,
  sample_dir_pattern = NULL,
  sce_pattern = "\\.sce(?:_MANE)?\\.(?:rda|rds|rdata)$",
  include_root = FALSE,
  strict = FALSE,
  verbose = TRUE,
  ...
) {
  .validate_character_scalar(results_dir, "results_dir")
  .validate_character_scalar(sce_pattern, "sce_pattern")
  .validate_character_vec(sample_dir_pattern, "sample_dir_pattern", allow_null = TRUE, allow_empty = TRUE)
  .validate_logical_scalar(include_root, "include_root")
  .validate_logical_scalar(strict, "strict")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  if (!dir.exists(results_dir)) {
    stop("results_dir does not exist: ", results_dir, call. = FALSE)
  }

  sample_dirs <- list.dirs(results_dir, recursive = FALSE, full.names = TRUE)
  if (isTRUE(include_root)) sample_dirs <- c(results_dir, sample_dirs)
  sample_dirs <- unique(sample_dirs[dir.exists(sample_dirs)])

  if (!is.null(sample_dir_pattern) && length(sample_dir_pattern)) {
    keep <- rep(FALSE, length(sample_dirs))
    base_names <- basename(sample_dirs)
    for (pat in sample_dir_pattern) {
      keep <- keep | grepl(pat, base_names, perl = TRUE)
    }
    sample_dirs <- sample_dirs[keep]
  }

  if (!length(sample_dirs)) {
    stop("No sample directories found after applying filters.", call. = FALSE)
  }

  file_contains_sce <- function(path) {
    ext <- tolower(tools::file_ext(path))
    tryCatch({
      if (ext == "rds") {
        obj <- readRDS(path)
        return(inherits(obj, "SingleCellExperiment"))
      }
      if (ext %in% c("rda", "rdata")) {
        env <- new.env(parent = emptyenv())
        load(path, envir = env)
        objs <- ls(env)
        if (!length(objs)) return(FALSE)
        is_sce <- vapply(
          objs,
          function(nm) inherits(get(nm, envir = env), "SingleCellExperiment"),
          logical(1)
        )
        return(any(is_sce))
      }
      FALSE
    }, error = function(e) FALSE)
  }

  pick_latest_sce <- function(d) {
    files <- list.files(d, pattern = sce_pattern, full.names = TRUE, ignore.case = TRUE)
    if (!length(files)) return(NULL)

    fi <- file.info(files)
    fi$path <- files
    fi <- fi[!is.na(fi$mtime), , drop = FALSE]
    if (!nrow(fi)) return(NULL)
    fi <- fi[order(fi$mtime, fi$path, decreasing = TRUE), , drop = FALSE]

    pick_idx <- NA_integer_
    for (i in seq_len(nrow(fi))) {
      if (isTRUE(file_contains_sce(fi$path[i]))) {
        pick_idx <- i
        break
      }
    }
    if (is.na(pick_idx)) {
      warning("No valid SingleCellExperiment found among SCE candidates in: ", basename(d), call. = FALSE)
      return(NULL)
    }

    data.frame(
      sample_dir = basename(d),
      dir_path = d,
      selected_sce_path = fi$path[pick_idx],
      selected_sce_mtime = as.character(fi$mtime[pick_idx]),
      n_candidates = nrow(fi),
      n_checked = pick_idx,
      stringsAsFactors = FALSE
    )
  }

  manifest_list <- lapply(sample_dirs, pick_latest_sce)
  manifest <- dplyr::bind_rows(manifest_list)

  missing_dirs <- setdiff(sample_dirs, manifest$dir_path)
  if (length(missing_dirs)) {
    msg <- paste(basename(missing_dirs), collapse = ", ")
    if (isTRUE(strict)) {
      stop("No SCE files found in sample directories: ", msg, call. = FALSE)
    }
    warning("No SCE files found in sample directories (skipped): ", msg, call. = FALSE)
  }

  if (!nrow(manifest)) {
    stop("No SCE files discovered; cannot run cohort_oncoprint.", call. = FALSE)
  }

  manifest <- manifest[order(manifest$sample_dir), , drop = FALSE]
  sce_paths <- manifest$selected_sce_path

  .vmsg(
    verbose,
    "Autodiscovered ", length(sce_paths), " SCE file(s) from ",
    length(sample_dirs), " sample folder(s)."
  )

  oncoprint_res <- cohort_oncoprint(
    sce_paths = sce_paths,
    metadata = metadata,
    metadata_path = metadata_path,
    verbose = verbose,
    ...
  )

  list(
    oncoprint = oncoprint_res,
    sce_paths = sce_paths,
    discovery_manifest = manifest
  )
}
