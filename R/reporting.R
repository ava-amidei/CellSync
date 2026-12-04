# Patient report rendering using pipeline outputs

.report_sample_tag <- function(sample_id) {
  gsub("[^A-Za-z0-9._-]", "_", as.character(sample_id))
}

.report_get_clonotype <- function(sce_sub) {
  cd <- SummarizedExperiment::colData(sce_sub)
  cand <- c("clonotype", "PrimaryClonotype", "primary_clonotype", "clonotype_id")
  idx <- cand[cand %in% colnames(cd)]
  if (!length(idx)) return(rep(NA_character_, ncol(sce_sub)))
  as.character(cd[[idx[1]]])
}

.report_vdj_group <- function(clonotype, sample_id) {
  if (is.null(clonotype)) {
    return(factor(rep("No VDJ", length(sample_id)), levels = c("Top VDJ", "Other VDJ", "No VDJ")))
  }
  cl <- as.character(clonotype)
  cl[cl == ""] <- NA_character_
  grp <- .make_clonotype_group(cl, rep(sample_id, length(cl)))
  out <- ifelse(grp == "Primary clonotype", "Top VDJ",
                ifelse(grp == "Other clonotype", "Other VDJ", "No VDJ"))
  factor(out, levels = c("Top VDJ", "Other VDJ", "No VDJ"))
}

.report_marker_z <- function(sce_sub, marker = "CD38") {
  alt_name <- .resolve_altExp_name(sce_sub, c("Protein", "protein"), error_if_missing = FALSE)
  if (is.null(alt_name)) return(rep(NA_real_, ncol(sce_sub)))
  prot <- SingleCellExperiment::altExp(sce_sub, alt_name)
  assay_name <- .resolve_assay_name(prot, c("dsb", "clr", "logcounts", "counts"), error_if_missing = FALSE)
  if (is.null(assay_name)) assay_name <- SummarizedExperiment::assayNames(prot)[1]
  if (is.null(assay_name)) return(rep(NA_real_, ncol(sce_sub)))
  M <- SummarizedExperiment::assay(prot, assay_name)
  rn <- rownames(M)
  if (is.null(rn) || !length(rn)) rn <- rownames(prot)
  idx <- which(rn == marker)
  if (!length(idx) && "marker_canonical" %in% colnames(SummarizedExperiment::rowData(prot))) {
    idx <- which(SummarizedExperiment::rowData(prot)$marker_canonical == marker)
  }
  if (!length(idx)) return(rep(NA_real_, ncol(sce_sub)))
  v <- as.numeric(M[idx[1], ])
  v[!is.finite(v)] <- NA_real_
  if (all(is.na(v))) return(v)
  sdv <- stats::sd(v, na.rm = TRUE)
  if (!is.finite(sdv) || sdv < .Machine$double.eps) return(rep(NA_real_, length(v)))
  as.numeric(scale(v))
}

.report_build_variant_table <- function(plot_df, sce, sample_id, verbose = TRUE) {
  if (is.null(plot_df)) return(NULL)
  if (is.list(plot_df) && !is.data.frame(plot_df) && !is.null(plot_df$plot.df)) {
    plot_df <- plot_df$plot.df
  }
  if (is.null(plot_df)) {
    md <- S4Vectors::metadata(sce)
    if (!is.null(md$variant_plot_df)) plot_df <- md$variant_plot_df
  }
  if (!is.data.frame(plot_df) || !nrow(plot_df)) return(NULL)
  df <- as.data.frame(plot_df)
  if ("Sample" %in% colnames(df)) {
    df <- df[df$Sample == sample_id, , drop = FALSE]
  }
  if (!nrow(df)) return(NULL)

  out <- make_variant_enrichment_plot(df, label_somatic = FALSE, label_loh = FALSE, verbose = verbose)
  df2 <- out$data
  variant_df <- df2[df2$SomaticFlag | df2$LOHFlag, , drop = FALSE]
  if (!nrow(variant_df)) return(variant_df)

  rd <- SummarizedExperiment::rowData(sce)
  variant_ids <- .variant_ids_from_rowdata(sce)
  source_ids <- if ("ID" %in% colnames(rd)) as.character(rd$ID) else rownames(rd)
  source_rownames <- rownames(rd)

  map_idx <- rep(NA_integer_, nrow(variant_df))
  if ("ID.hg38" %in% colnames(variant_df)) {
    map_idx <- match(as.character(variant_df$ID.hg38), source_ids)
  }
  missing_map <- is.na(map_idx)
  if (any(missing_map)) {
    alt_idx <- match(rownames(variant_df)[missing_map], source_rownames)
    map_idx[missing_map] <- alt_idx
  }

  variant_df$variant_id <- variant_ids[map_idx]
  missing_idx <- is.na(variant_df$variant_id) | variant_df$variant_id == ""
  if (any(missing_idx)) {
    variant_df$variant_id[missing_idx] <- rownames(variant_df)[missing_idx]
  }

  variant_df$Category <- ifelse(variant_df$LOHFlag, "LOH",
                           ifelse(variant_df$SomaticFlag, "Somatic", "Other"))
  variant_df
}

.report_pick_aa_change_col <- function(df) {
  if (is.null(df) || !is.data.frame(df)) return(NULL)
  candidates <- c(
    "AAChange.refGene",
    "AAChange.refGene_annovar",
    "AAChange",
    "HGVSp",
    "protein_change",
    "AA_change",
    "aa_change",
    "aa_short"
  )
  cand <- candidates[candidates %in% colnames(df)]
  if (!length(cand)) return(NULL)
  cand[1]
}

.report_clean_variant_id <- function(x) {
  vapply(x, function(val) {
    if (is.na(val) || val == "") return(NA_character_)
    val <- as.character(val)
    val <- gsub("(?<=\\d),(?=\\d)", "", val, perl = TRUE)
    val <- strsplit(val, "[,;]")[[1]][1]
    val <- trimws(val)

    m <- regexpr("^[^:]+:[0-9]+:[^/]+/[^/]+$", val)
    if (m[1] == 1) return(val)

    m <- regexpr("[^:]+:[0-9]+:[^/]+/[^/]+", val)
    if (m[1] > 0) return(regmatches(val, m))

    m <- regexpr("[^:]+:[0-9]+:[^:]+:[^:]+", val)
    if (m[1] > 0) {
      parts <- strsplit(regmatches(val, m), ":", fixed = TRUE)[[1]]
      if (length(parts) >= 4) {
        return(paste0(parts[1], ":", parts[2], ":", parts[3], "/", parts[4]))
      }
    }

    parts <- strsplit(val, "_", fixed = TRUE)[[1]]
    if (length(parts) >= 4) {
      pos <- parts[2]
      ref <- parts[length(parts) - 1]
      alt <- parts[length(parts)]
      return(paste0(parts[1], ":", pos, ":", ref, "/", alt))
    }

    val
  }, character(1))
}

.report_normalize_match_key <- function(x) {
  out <- trimws(as.character(x))
  out[is.na(out) | !nzchar(out)] <- NA_character_
  out <- tolower(gsub("[^A-Za-z0-9]+", "", out))
  out[out == ""] <- NA_character_
  out
}

.chip_report_sample_alias_keys <- function(sce, sample_label = NULL, output_prefix = NULL) {
  cd <- as.data.frame(SummarizedExperiment::colData(sce), stringsAsFactors = FALSE)
  values <- c(sample_label, output_prefix)
  sample_cols <- intersect(c("Sample", "sample", "Sample_ID", "SampleID"), colnames(cd))
  if (length(sample_cols)) {
    for (nm in sample_cols) {
      values <- c(values, unique(as.character(cd[[nm]])))
    }
  }
  values <- unique(trimws(as.character(values)))
  values <- values[!is.na(values) & nzchar(values)]
  if (!length(values)) return(character(0))

  expanded <- values
  numeric_only <- grepl("^[0-9]+$", values)
  if (any(numeric_only)) {
    expanded <- c(expanded, paste0("TAP-", values[numeric_only]))
  }
  tap_only <- grepl("^TAP-[0-9]+$", values, ignore.case = TRUE)
  if (any(tap_only)) {
    expanded <- c(expanded, sub("^TAP-", "", values[tap_only], ignore.case = TRUE))
  }

  unique(stats::na.omit(.report_normalize_match_key(expanded)))
}

.chip_report_select_summary_rows <- function(chip_summary_df, sce, sample_label = NULL, output_prefix = NULL) {
  if (is.null(chip_summary_df) || !is.data.frame(chip_summary_df) || !nrow(chip_summary_df)) return(NULL)
  sample_col <- .resolve_colname(chip_summary_df, c("Sample", "sample", "Sample_ID", "SampleID"), error_if_missing = FALSE)
  variant_col <- .resolve_colname(chip_summary_df, c("Variant", "variant_id", "ID.hg38", "ID"), error_if_missing = FALSE)
  type_col <- .resolve_colname(chip_summary_df, c("variant_type", "Variant_Type", "VariantType"), error_if_missing = FALSE)
  if (is.null(sample_col) || is.null(variant_col) || is.null(type_col)) return(NULL)

  alias_keys <- .chip_report_sample_alias_keys(sce, sample_label = sample_label, output_prefix = output_prefix)
  if (!length(alias_keys)) return(NULL)

  df <- as.data.frame(chip_summary_df, stringsAsFactors = FALSE)
  sample_keys <- .report_normalize_match_key(df[[sample_col]])
  df <- df[!is.na(sample_keys) & sample_keys %in% alias_keys, , drop = FALSE]
  if (!nrow(df)) return(df)

  type_vals <- tolower(trimws(as.character(df[[type_col]])))
  df <- df[type_vals == "germline", , drop = FALSE]
  if (!nrow(df)) return(df)

  df$variant_id <- .report_clean_variant_id(df[[variant_col]])
  df <- df[!is.na(df$variant_id) & nzchar(df$variant_id), , drop = FALSE]
  if (!nrow(df)) return(df)

  df <- df[!duplicated(df$variant_id), , drop = FALSE]
  rownames(df) <- df$variant_id
  df
}

.report_clean_gene <- function(x) {
  vapply(x, .first_gene, character(1))
}

.report_clean_aa_change <- function(x) {
  vapply(x, function(val) {
    if (is.na(val) || val == "") return(NA_character_)
    val <- as.character(val)
    val <- strsplit(val, "[,;]")[[1]][1]
    val <- trimws(val)

    m <- regexpr("p\\.[^,:;\\s]+", val)
    if (m[1] > 0) {
      out <- regmatches(val, m)
      return(sub("^p\\.", "", out))
    }

    sub("^p\\.", "", val)
  }, character(1))
}

.report_prepare_variant_table <- function(tbl, n = 15) {
  if (is.null(tbl) || !nrow(tbl)) return(NULL)
  tbl <- as.data.frame(tbl, stringsAsFactors = FALSE)
  if ("malignant_proportion" %in% colnames(tbl)) {
    tbl <- tbl[order(-tbl$malignant_proportion), , drop = FALSE]
  }

  if (!"Gene.refGene" %in% colnames(tbl)) {
    if ("Gene" %in% colnames(tbl)) {
      tbl$Gene.refGene <- tbl$Gene
    } else if ("gene" %in% colnames(tbl)) {
      tbl$Gene.refGene <- tbl$gene
    }
  }
  if ("Gene.refGene" %in% colnames(tbl)) {
    tbl$Gene.refGene <- .report_clean_gene(tbl$Gene.refGene)
  }

  if ("ID.hg38" %in% colnames(tbl)) {
    tbl$variant_id <- .report_clean_variant_id(tbl$ID.hg38)
  } else if ("variant_id" %in% colnames(tbl)) {
    tbl$variant_id <- .report_clean_variant_id(tbl$variant_id)
  } else if ("ID" %in% colnames(tbl)) {
    tbl$variant_id <- .report_clean_variant_id(tbl$ID)
  } else if ("Variant" %in% colnames(tbl)) {
    tbl$variant_id <- .report_clean_variant_id(tbl$Variant)
  } else if (!is.null(rownames(tbl))) {
    tbl$variant_id <- .report_clean_variant_id(rownames(tbl))
  }

  aa_col <- .report_pick_aa_change_col(tbl)
  if (!is.null(aa_col)) {
    tbl$aa_change <- .report_clean_aa_change(tbl[[aa_col]])
  } else {
    tbl$aa_change <- NA_character_
  }

  dup_variant_cols <- intersect(colnames(tbl), c("ID.hg38", "ID", "Variant", "variant"))
  if (length(dup_variant_cols)) {
    tbl <- tbl[, !colnames(tbl) %in% dup_variant_cols, drop = FALSE]
  }

  cols_to_keep <- intersect(
    c("Gene.refGene", "variant_id", "aa_change",
      "malignant_proportion", "non_malignant_proportion",
      "LFC", "p_adj"),
    colnames(tbl)
  )
  if (!length(cols_to_keep)) return(NULL)

  out <- utils::head(tbl[, cols_to_keep, drop = FALSE], n)

  fmt_pct <- function(v) {
    if (all(is.na(v))) return(rep(NA_character_, length(v)))
    max_val <- suppressWarnings(max(v, na.rm = TRUE))
    if (!is.finite(max_val)) max_val <- 1
    vals <- if (max_val <= 1) v * 100 else v
    sprintf("%.1f%%", vals)
  }
  fmt_num <- function(v, digits = 2) sprintf(paste0("%.", digits, "f"), v)

  num_cols <- intersect(c("malignant_proportion", "non_malignant_proportion"), names(out))
  for (col in num_cols) {
    out[[col]] <- fmt_pct(out[[col]])
  }
  if ("LFC" %in% names(out)) out$LFC <- fmt_num(out$LFC, digits = 2)
  if ("p_adj" %in% names(out)) out$p_adj <- format(out$p_adj, digits = 2, scientific = TRUE)

  pretty_names <- c(
    "Gene.refGene" = "Gene",
    "variant_id" = "Variant ID",
    "aa_change" = "AA Change",
    "malignant_proportion" = "Tumor %",
    "non_malignant_proportion" = "Reference %",
    "LFC" = "log2 FC",
    "p_adj" = "FDR"
  )
  shared <- intersect(names(out), names(pretty_names))
  names(out)[match(shared, names(out))] <- pretty_names[shared]

  rownames(out) <- NULL
  out
}

.report_get_umap_df <- function(sce_sub, sample_id, class_col, umap_df = NULL,
                                umap_coords = NULL, compute_umap = TRUE, verbose = TRUE) {
  if (!is.null(umap_df)) {
    df <- as.data.frame(umap_df, stringsAsFactors = FALSE)
    if ("sample" %in% colnames(df)) {
      df <- df[df$sample == sample_id, , drop = FALSE]
    }
    if (!"cell" %in% colnames(df)) {
      if (!is.null(rownames(df))) df$cell <- rownames(df)
    }
    if (!"cell" %in% colnames(df)) return(NULL)
    df <- df[df$cell %in% colnames(sce_sub), , drop = FALSE]
    if (nrow(df)) return(df)
  }

  rd_names <- tryCatch(SingleCellExperiment::reducedDimNames(sce_sub), error = function(e) character(0))
  if (length(rd_names)) {
    preferred <- c("cell_classification_umap", "UMAP", "umap")
    rd_use <- rd_names[match(preferred, rd_names, nomatch = 0L)]
    if (!length(rd_use)) {
      rd_use <- rd_names[tolower(rd_names) %in% tolower(preferred)]
    }
    if (length(rd_use)) {
      coords <- tryCatch(SingleCellExperiment::reducedDim(sce_sub, rd_use[1]), error = function(e) NULL)
      if (!is.null(coords)) {
        df <- .coerce_umap_coords_df(coords, cells = colnames(sce_sub))
        if (!is.null(df) && nrow(df)) return(df)
      }
    }
  }

  if (is.null(umap_coords)) {
    md <- S4Vectors::metadata(sce_sub)
    if (!is.null(md$cell_classification_umap)) umap_coords <- md$cell_classification_umap
    if (!is.null(md$umap_df)) umap_coords <- md$umap_df
    if (is.null(umap_coords) && !is.null(md$umap)) umap_coords <- md$umap
    if (is.null(umap_coords) && !is.null(md$umap_coords)) umap_coords <- md$umap_coords
  }

  if (!is.null(umap_coords)) {
    df <- .coerce_umap_coords_df(umap_coords, cells = colnames(sce_sub))
    if (!is.null(df) && nrow(df)) return(df)
  }

  cd <- tryCatch(as.data.frame(SummarizedExperiment::colData(sce_sub), stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(cd) && nrow(cd) == ncol(sce_sub)) {
    if (all(c("cell_classification_umap_1", "cell_classification_umap_2") %in% colnames(cd))) {
      df <- data.frame(
        cell = colnames(sce_sub),
        UMAP1 = as.numeric(cd$cell_classification_umap_1),
        UMAP2 = as.numeric(cd$cell_classification_umap_2),
        stringsAsFactors = FALSE
      )
      if (any(is.finite(df$UMAP1)) && any(is.finite(df$UMAP2))) return(df)
    }
  }

  if (!isTRUE(compute_umap)) return(NULL)
  cfg <- tryCatch(default_cell_classification_config(), error = function(e) NULL)
  if (is.null(cfg)) {
    cfg <- list(umap_n_neighbors = 15L, umap_min_dist = 0.2, umap_metric = "euclidean", vaf_assay = c("VAF", "vaf"))
  }
  coords <- compute_umap_from_vaf(sce_sub, cells = seq_len(ncol(sce_sub)), cfg = cfg, sample_id = sample_id, verbose = verbose)
  if (is.null(coords)) return(NULL)
  df <- .coerce_umap_coords_df(coords, cells = colnames(sce_sub))
  df
}

.report_extract_clone_summary <- function(clone_info, clone_out_dir, sample_id, sample_tag) {
  clone_summary <- NULL
  if (!is.null(clone_info) && is.list(clone_info) && !is.null(clone_info$clone_summary)) {
    clone_summary <- clone_info$clone_summary
    if ("sample" %in% colnames(clone_summary)) {
      if (sample_id %in% clone_summary$sample) {
        clone_summary <- clone_summary[clone_summary$sample == sample_id, , drop = FALSE]
      } else if (sample_tag %in% clone_summary$sample) {
        clone_summary <- clone_summary[clone_summary$sample == sample_tag, , drop = FALSE]
      }
    }
  } else if (!is.null(clone_out_dir)) {
    path <- file.path(clone_out_dir, paste0("step6_final_clones_summary_", sample_tag, ".csv"))
    if (file.exists(path)) clone_summary <- utils::read.csv(path, stringsAsFactors = FALSE)
  }

  if (is.null(clone_summary) || !nrow(clone_summary)) return(NULL)
  if ("clone_id_final" %in% colnames(clone_summary)) {
    clone_summary$clone_id <- clone_summary$clone_id_final
  } else if (!"clone_id" %in% colnames(clone_summary)) {
    clone_summary$clone_id <- paste0("Clone", seq_len(nrow(clone_summary)))
  }
  if (!"n_cells" %in% colnames(clone_summary)) return(NULL)
  total_cells <- sum(clone_summary$n_cells, na.rm = TRUE)
  clone_summary$percent <- if (total_cells > 0) 100 * clone_summary$n_cells / total_cells else NA_real_
  clone_summary
}

.report_extract_clone_assignments <- function(clone_info, clone_out_dir, sample_tag) {
  if (!is.null(clone_info) && is.list(clone_info) && !is.null(clone_info$cell2clone)) {
    vec <- clone_info$cell2clone
    if (length(vec)) {
      return(data.frame(cell_id = names(vec), clone_id = unname(vec), stringsAsFactors = FALSE))
    }
  }
  if (!is.null(clone_out_dir)) {
    path <- file.path(clone_out_dir, paste0("step6_final_clone_assignments_", sample_tag, ".csv"))
    if (file.exists(path)) {
      df <- utils::read.csv(path, stringsAsFactors = FALSE)
      if (all(c("cell_id", "clone_id_final") %in% colnames(df))) {
        return(data.frame(cell_id = df$cell_id, clone_id = df$clone_id_final, stringsAsFactors = FALSE))
      }
    }
  }
  NULL
}

.report_pick_clone_plot <- function(clone_plot_path, clone_out_dir, sample_tag) {
  if (!is.null(clone_plot_path) && file.exists(clone_plot_path)) return(clone_plot_path)
  if (!is.null(clone_out_dir)) {
    png_path <- file.path(clone_out_dir, paste0("step6_circle_plot_", sample_tag, ".png"))
    if (file.exists(png_path)) return(png_path)
    pdf_path <- file.path(clone_out_dir, paste0("step6_circle_plot_", sample_tag, ".pdf"))
    if (file.exists(pdf_path)) return(pdf_path)
  }
  NULL
}

DEFAULT_REPORT_CLASS_COLS <- c("final_label", "cell_classification2", "cell_classification", "tumor_call")

#' @title Render a patient report
#'
#' @description
#'
#' Render a PDF patient report using results already computed by the CellSync pipeline
#' (cell classification, CNV, somatic/LOH, clone inference). The report template
#' mirrors the existing Patient Reports layout but uses pipeline outputs instead
#' of re-running analyses.
#'
#' @param sce SingleCellExperiment with pipeline outputs.
#' @param sample_id character vector of sample IDs to render; defaults to all samples.
#' @param sample_col character vector of candidate sample columns in colData.
#' @param class_col character vector of candidate tumor/reference columns in colData.
#' @param out_dir output directory for rendered reports.
#' @param output_file optional file name for a single-sample report.
#' @param report_template optional path to a custom Rmd template.
#' @param variant_plot_df data.frame from `classify_variants_and_collect()`; used
#'   to build somatic/LOH tables without recomputing.
#' @param clone_info clone info list from `infer_clones()`.
#' @param clone_out_dir directory containing clone outputs (step6 CSVs/plots).
#' @param clone_plot_path explicit path to a clone circle plot.
#' @param clone_assignments optional data.frame with `cell_id` and `clone_id`.
#' @param umap_df optional data.frame with UMAP1/UMAP2 and cell IDs.
#' @param umap_coords optional matrix/data.frame of UMAP coordinates.
#' @param compute_umap logical; compute UMAP if not provided.
#' @param cnv_plot_path optional path to a CNV plot to include.
#' @param cnv_plot_dir optional directory to search for a CNV plot.
#' @param tx_history optional treatment history data.frame for the report.
#' @param verbose logical; whether to emit progress messages.
#' @param render_args named list forwarded to `rmarkdown::render()`.
#' @return Invisibly returns a named list of rendered report paths.
#' @examples
#' \donttest{
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' if (rmarkdown::pandoc_available()) {
#'     out <- render_patient_report(som$sce, variant_plot_df = som$plot.df,
#'                                  out_dir = tempfile(), verbose = FALSE)
#'     file.exists(unlist(out))
#' }
#' }
#' @export
render_patient_report <- function(
  sce,
  sample_id = NULL,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = DEFAULT_REPORT_CLASS_COLS,
  out_dir = "reports",
  output_file = NULL,
  report_template = NULL,
  variant_plot_df = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  clone_plot_path = NULL,
  clone_assignments = NULL,
  umap_df = NULL,
  umap_coords = NULL,
  compute_umap = TRUE,
  cnv_plot_path = NULL,
  cnv_plot_dir = NULL,
  tx_history = NULL,
  verbose = TRUE,
  render_args = list()
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment"))
  .validate_sce(sce, "render_patient_report")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_vec(class_col, "class_col")
  .validate_logical_scalar(compute_umap, "compute_umap")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  sample_col <- .resolve_colname(SummarizedExperiment::colData(sce), sample_col, error_if_missing = TRUE)
  class_col <- .resolve_colname(SummarizedExperiment::colData(sce), class_col, error_if_missing = FALSE)

  if (is.null(sample_id)) {
    sample_id <- unique(na.omit(as.character(SummarizedExperiment::colData(sce)[[sample_col]])))
  }
  if (!length(sample_id)) stop("No samples found to render.", call. = FALSE)

  out_dir <- .ensure_out_dir(out_dir)
  if (is.null(report_template)) {
    report_template <- system.file("report_templates", "patient_report.Rmd", package = "CellSync")
  }
  if (!file.exists(report_template)) {
    stop("Report template not found: ", report_template, call. = FALSE)
  }
  if (!requireNamespace("rmarkdown", quietly = TRUE)) {
    stop("rmarkdown is required to render reports. Please install it.", call. = FALSE)
  }

  if (!is.null(output_file) && length(sample_id) > 1L) {
    stop("output_file can only be used with a single sample_id.", call. = FALSE)
  }

  results <- list()
  for (sid in sample_id) {
    sid <- as.character(sid)
    sample_tag <- .report_sample_tag(sid)
    cell_idx <- which(as.character(SummarizedExperiment::colData(sce)[[sample_col]]) == sid)
    if (!length(cell_idx)) {
      warning("No cells found for sample: ", sid, call. = FALSE)
      next
    }
    sce_sub <- sce[, cell_idx, drop = FALSE]

    umap_base <- .report_get_umap_df(
      sce_sub = sce_sub,
      sample_id = sid,
      class_col = class_col,
      umap_df = umap_df,
      umap_coords = umap_coords,
      compute_umap = compute_umap,
      verbose = verbose
    )

    if (!is.null(umap_base) && nrow(umap_base)) {
      if (!"cell" %in% colnames(umap_base)) {
        umap_base$cell <- colnames(sce_sub)
      }
      if (!"UMAP1" %in% colnames(umap_base) || !"UMAP2" %in% colnames(umap_base)) {
        umap_base <- NULL
      } else {
        cls <- if (!is.null(class_col) && class_col %in% colnames(SummarizedExperiment::colData(sce_sub))) {
          tolower(as.character(SummarizedExperiment::colData(sce_sub)[[class_col]]))
        } else {
          rep(NA_character_, ncol(sce_sub))
        }
        cls[cls %in% c("normal", "reference", "ref")] <- "reference"
        cls[is.na(cls) | cls == ""] <- "reference"
        rt <- ifelse(cls == "tumor", "tumor", "reference")

        clono <- .report_get_clonotype(sce_sub)
        vdj_group <- .report_vdj_group(clono, sid)
        cd38_z <- .report_marker_z(sce_sub, "CD38")

        umap_base$rt <- factor(rt[match(umap_base$cell, colnames(sce_sub))], levels = c("reference", "tumor"))
        umap_base$VDJ <- vdj_group[match(umap_base$cell, colnames(sce_sub))]
        umap_base$CD38_z <- cd38_z[match(umap_base$cell, colnames(sce_sub))]
      }
    }

    variants_df <- .report_build_variant_table(variant_plot_df, sce_sub, sid, verbose = verbose)

    clone_summary <- .report_extract_clone_summary(clone_info, clone_out_dir, sid, sample_tag)
    clone_assign <- if (!is.null(clone_assignments)) clone_assignments else
      .report_extract_clone_assignments(clone_info, clone_out_dir, sample_tag)

    clone_plot <- .report_pick_clone_plot(clone_plot_path, clone_out_dir, sample_tag)

    cnv_plot <- cnv_plot_path
    cnv_search_dirs <- character(0)
    if (!is.null(cnv_plot_dir)) cnv_search_dirs <- c(cnv_search_dirs, cnv_plot_dir)
    if (!is.null(clone_out_dir)) {
      cnv_search_dirs <- c(
        cnv_search_dirs,
        file.path(clone_out_dir, "analysis_out", "CNV", "segmented_profiles"),
        file.path(clone_out_dir, "analysis_out", "CNV"),
        file.path(clone_out_dir, "CNV", "segmented_profiles"),
        file.path(clone_out_dir, "CNV")
      )
    }
    cnv_search_dirs <- unique(cnv_search_dirs)
    if (is.null(cnv_plot) && length(cnv_search_dirs)) {
      pattern <- paste0("^", sample_tag, ".*\\.(png|pdf)$")
      for (dir_path in cnv_search_dirs) {
        if (!dir.exists(dir_path)) next
        candidates <- list.files(dir_path, pattern = pattern, full.names = TRUE)
        if (length(candidates)) {
          pngs <- candidates[grepl("\\.png$", candidates, ignore.case = TRUE)]
          cnv_plot <- if (length(pngs)) pngs[1] else candidates[1]
          break
        }
      }
    }

    short_id <- .short_sample_id(sid)
    if (is.null(short_id) || !nzchar(short_id)) short_id <- sid
    n_cells <- ncol(sce_sub)
    report_title <- sprintf("%s Single Cell Report (%s cells)", short_id, n_cells)

    report_params <- list(
      report_title = report_title,
      patient_id = sid,
      umap_df = umap_base,
      variants_df = variants_df,
      clone_plot_path = clone_plot,
      clone_summary = clone_summary,
      clone_assignments = clone_assign,
      cnv_plot_path = cnv_plot,
      tx_history = tx_history
    )

    out_file <- output_file %||% paste0(sample_tag, "_report.pdf")
    .vmsg(verbose, "Rendering report for ", sid, " -> ", out_file)

    render_call <- c(list(
      input = report_template,
      params = report_params,
      output_file = out_file,
      output_dir = out_dir,
      envir = new.env(parent = globalenv())
    ), render_args)

    do.call(rmarkdown::render, render_call)
    results[[sid]] <- file.path(out_dir, out_file)
  }

  invisible(results)
}

.chip_report_placeholder <- function(title_txt, body_txt = NULL) {
  label <- if (!is.null(body_txt) && nzchar(body_txt)) {
    paste(title_txt, body_txt, sep = "\n\n")
  } else {
    title_txt
  }
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 1, label = label, hjust = 0, vjust = 1, size = 4) +
    ggplot2::xlim(0, 1) +
    ggplot2::ylim(0, 1) +
    ggplot2::theme_void()
}

.chip_report_pathogenic_flag <- function(x) {
  vapply(as.character(x), function(val) {
    if (is.na(val) || !nzchar(trimws(val))) return(FALSE)
    val <- tolower(trimws(val))
    val <- gsub("[ -]+", "_", val)
    toks <- unlist(strsplit(val, "[,;/|]"))
    toks <- trimws(toks)
    any(toks %in% c("pathogenic", "likely_pathogenic"))
  }, logical(1))
}

.chip_report_short_aa <- function(x) {
  vapply(as.character(x), function(val) {
    if (is.na(val) || !nzchar(val)) return(NA_character_)
    val <- strsplit(val, "[,;]")[[1]][1]
    val <- trimws(val)
    hit <- regmatches(val, regexpr("p\\.[A-Za-z0-9*_=><-]+", val))
    if (length(hit) && nzchar(hit)) return(sub("^p\\.", "", hit))
    if (grepl(":", val, fixed = TRUE)) {
      parts <- strsplit(val, ":", fixed = TRUE)[[1]]
      parts <- parts[nzchar(parts)]
      if (length(parts)) return(sub("^p\\.", "", parts[length(parts)]))
    }
    sub("^p\\.", "", val)
  }, character(1))
}

.chip_report_marker_signal <- function(sce_sub, marker) {
  alt_name <- .resolve_altExp_name(sce_sub, c("Protein", "protein"), error_if_missing = FALSE)
  if (is.null(alt_name)) return(rep(NA_real_, ncol(sce_sub)))
  prot <- SingleCellExperiment::altExp(sce_sub, alt_name)
  assay_name <- .resolve_assay_name(prot, c("clr", "dsb", "logcounts", "counts", "Protein"), error_if_missing = FALSE)
  if (is.null(assay_name)) assay_name <- SummarizedExperiment::assayNames(prot)[1]
  if (is.null(assay_name)) return(rep(NA_real_, ncol(sce_sub)))
  mat <- SummarizedExperiment::assay(prot, assay_name)
  rn <- rownames(mat)
  if (is.null(rn) || !length(rn)) rn <- rownames(prot)
  idx <- which(rn == marker)
  if (!length(idx)) {
    idx <- grep(paste0("^", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", marker), "($|\\()"), rn, perl = TRUE)
  }
  if (!length(idx) && "marker_canonical" %in% colnames(SummarizedExperiment::rowData(prot))) {
    canon <- as.character(SummarizedExperiment::rowData(prot)$marker_canonical)
    idx <- which(canon == marker)
  }
  if (!length(idx)) return(rep(NA_real_, ncol(sce_sub)))
  v <- as.numeric(mat[idx[1], ])
  v[!is.finite(v)] <- NA_real_
  v
}

.chip_report_pick_sample_label <- function(sce, sample_label = NULL) {
  if (!is.null(sample_label) && nzchar(sample_label)) return(as.character(sample_label)[1])
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  sample_col <- .resolve_colname(cd, c("Sample", "sample", "Sample_ID", "SampleID"), error_if_missing = FALSE)
  if (!is.null(sample_col)) {
    vals <- unique(na.omit(as.character(cd[[sample_col]])))
    if (length(vals) == 1L && nzchar(vals[1])) return(vals[1])
  }
  "sample"
}

.chip_report_plot_df <- function(sce, sample_label = NULL, verbose = TRUE) {
  md <- S4Vectors::metadata(sce)
  plot_df <- md$variant_plot_df
  if (!is.data.frame(plot_df) || !nrow(plot_df)) return(NULL)
  df <- as.data.frame(plot_df, stringsAsFactors = FALSE)
  if ((is.null(rownames(df)) || !length(rownames(df))) && nrow(df) == nrow(sce)) {
    rownames(df) <- .variant_ids_from_rowdata(sce)
  }
  if (!is.null(sample_label) && "Sample" %in% colnames(df)) {
    sub_df <- df[df$Sample == sample_label, , drop = FALSE]
    if (nrow(sub_df)) df <- sub_df
  }
  df
}

.chip_report_select_variants <- function(sce, sample_label = NULL, output_prefix = NULL,
                                         max_variants = 10L, chip_summary_df = NULL) {
  rd <- as.data.frame(SummarizedExperiment::rowData(sce), stringsAsFactors = FALSE)
  variant_ids <- .variant_ids_from_rowdata(sce)
  if (is.null(variant_ids) || !length(variant_ids)) variant_ids <- rownames(sce)
  if (is.null(variant_ids) || !length(variant_ids)) variant_ids <- as.character(seq_len(nrow(sce)))

  clnsig <- if ("CLNSIG" %in% colnames(rd)) rd$CLNSIG else rep(NA_character_, nrow(rd))
  gene <- if ("Gene.refGene" %in% colnames(rd)) vapply(rd$Gene.refGene, .first_gene, character(1)) else rep(NA_character_, nrow(rd))
  aa <- if ("AAChange.refGene" %in% colnames(rd)) .chip_report_short_aa(rd$AAChange.refGene) else rep(NA_character_, nrow(rd))

  ngt_name <- .resolve_assay_name(sce, c("NGT", "ngt"), error_if_missing = FALSE)
  vaf_name <- .resolve_assay_name(sce, c("VAF", "vaf"), error_if_missing = FALSE)
  dp_name <- .resolve_assay_name(sce, c("DP", "dp"), error_if_missing = FALSE)
  if (is.null(ngt_name) || is.null(vaf_name) || is.null(dp_name)) {
    return(data.frame(
      variant_id = variant_ids[FALSE],
      gene = character(0),
      aa = character(0),
      label = character(0),
      clnsig = character(0),
      mutated_cells = integer(0),
      high_vaf_cells = integer(0),
      high_vaf_depth_cells = integer(0),
      show = logical(0),
      stringsAsFactors = FALSE
    ))
  }

  ngt <- SummarizedExperiment::assay(sce, ngt_name)
  vaf <- SummarizedExperiment::assay(sce, vaf_name)
  dp <- SummarizedExperiment::assay(sce, dp_name)
  vaf_max <- suppressWarnings(max(vaf, na.rm = TRUE))
  vaf_cutoff <- if (is.finite(vaf_max) && vaf_max <= 1) 0.20 else 20
  mutated_cells <- rowSums((ngt == 1) | (ngt == 2), na.rm = TRUE)
  high_vaf_cells <- rowSums(!is.na(vaf) & (vaf > vaf_cutoff), na.rm = TRUE)
  high_vaf_depth_cells <- rowSums(!is.na(vaf) & (vaf > vaf_cutoff) & !is.na(dp) & (dp > 10), na.rm = TRUE)

  summary_rows <- .chip_report_select_summary_rows(
    chip_summary_df = chip_summary_df,
    sce = sce,
    sample_label = sample_label,
    output_prefix = output_prefix
  )
  using_summary <- !is.null(chip_summary_df)
  summary_variant_type <- rep(NA_character_, length(variant_ids))
  summary_clnsig <- rep(NA_character_, length(variant_ids))
  if (!is.null(summary_rows) && nrow(summary_rows)) {
    map_idx <- match(variant_ids, summary_rows$variant_id)
    if ("variant_type" %in% colnames(summary_rows)) {
      summary_variant_type <- as.character(summary_rows$variant_type[map_idx])
    }
    if ("ClinSig_Label" %in% colnames(summary_rows)) {
      summary_clnsig <- as.character(summary_rows$ClinSig_Label[map_idx])
    }
  }
  clnsig_for_keep <- trimws(ifelse(!is.na(summary_clnsig) & nzchar(summary_clnsig), summary_clnsig, as.character(clnsig)))
  summary_is_germline <- !is.na(summary_variant_type) & (tolower(trimws(summary_variant_type)) == "germline")

  if (using_summary) {
    keep <- (variant_ids %in% summary_rows$variant_id) &
      summary_is_germline &
      .chip_report_pathogenic_flag(clnsig_for_keep) &
      (mutated_cells > 10L) &
      (high_vaf_depth_cells > 5L)
    definition_lines <- c(
      "- present in pathogenic_clinsig_variant_summary.csv",
      "- summary variant_type equals Germline",
      "- summary ClinSig_Label or rowData CLNSIG is pathogenic or likely pathogenic",
      "- more than 10 mutated cells",
      "- more than 5 cells with single-cell VAF above 20 and depth above 10"
    )
  } else {
    variant_type <- if ("variant_type" %in% colnames(rd)) tolower(trimws(as.character(rd$variant_type))) else rep("", nrow(rd))
    is_somatic <- variant_type == "somatic"
    is_loh <- rep(FALSE, nrow(rd))
    vtm <- S4Vectors::metadata(sce)$variant_type_matrix
    if (!is.null(vtm)) {
      vtm <- as.matrix(vtm)
      if (nrow(vtm) == nrow(sce) && ncol(vtm) >= 1L) {
        col_idx <- 1L
        if (!is.null(sample_label) && nzchar(sample_label) && !is.null(colnames(vtm))) {
          hit <- match(sample_label, colnames(vtm))
          if (!is.na(hit)) col_idx <- hit
        }
        is_loh <- grepl("^LOH", as.character(vtm[, col_idx]), ignore.case = FALSE)
        is_loh[is.na(is_loh)] <- FALSE
      }
    }

    keep <- .chip_report_pathogenic_flag(clnsig) &
      (mutated_cells > 10L) &
      (high_vaf_depth_cells > 5L) &
      !is_somatic &
      !is_loh
    definition_lines <- c(
      "- CLNSIG pathogenic or likely pathogenic",
      "- more than 10 mutated cells",
      "- more than 5 cells with single-cell VAF above 20 and depth above 10"
    )
  }

  out <- data.frame(
    variant_id = variant_ids,
    gene = gene,
    aa = aa,
    label = ifelse(!is.na(gene) & nzchar(gene) & !is.na(aa) & nzchar(aa),
                   paste(gene, aa),
                   ifelse(!is.na(gene) & nzchar(gene), gene, variant_ids)),
    clnsig = as.character(clnsig),
    mutated_cells = as.integer(mutated_cells),
    high_vaf_cells = as.integer(high_vaf_cells),
    high_vaf_depth_cells = as.integer(high_vaf_depth_cells),
    stringsAsFactors = FALSE
  )
  if (!is.null(summary_rows) && nrow(summary_rows)) {
    map_idx <- match(out$variant_id, summary_rows$variant_id)
    if ("Gene_AA_Change" %in% colnames(summary_rows)) {
      summary_label <- trimws(as.character(summary_rows$Gene_AA_Change[map_idx]))
      hit <- !is.na(summary_label) & nzchar(summary_label)
      out$label[hit] <- summary_label[hit]
    }
    if ("ClinSig_Label" %in% colnames(summary_rows)) {
      summary_clnsig <- as.character(summary_rows$ClinSig_Label[map_idx])
      hit <- !is.na(summary_clnsig) & nzchar(summary_clnsig)
      out$clnsig[hit] <- summary_clnsig[hit]
    }
  }
  out <- out[keep, , drop = FALSE]
  attr(out, "chip_definition_lines") <- definition_lines
  attr(out, "chip_selection_source") <- if (using_summary) "summary_germline" else "sce"
  if (!nrow(out)) {
    out$show <- logical(0)
    return(out)
  }
  ord <- order(out$mutated_cells, out$high_vaf_depth_cells, out$high_vaf_cells, decreasing = TRUE, na.last = TRUE)
  out <- out[ord, , drop = FALSE]
  out$show <- seq_len(nrow(out)) <= as.integer(max_variants)
  rownames(out) <- out$variant_id
  out
}

.chip_report_note_panel <- function(sample_label, chip_tbl, max_variants) {
  definition_lines <- attr(chip_tbl, "chip_definition_lines")
  if (is.null(definition_lines) || !length(definition_lines)) {
    definition_lines <- c(
      "- CLNSIG pathogenic or likely pathogenic",
      "- more than 10 mutated cells",
      "- more than 5 cells with single-cell VAF above 20 and depth above 10"
    )
  }
  if (is.null(chip_tbl) || !nrow(chip_tbl)) {
    txt <- paste(
      "No VUS (variant of undetermined significance) variants detected.",
      "",
      "Definition:",
      definition_lines,
      sep = "\n"
    )
    return(.chip_report_placeholder(paste0(sample_label, " VUS summary"), txt))
  }

  shown <- chip_tbl[chip_tbl$show, , drop = FALSE]
  extra_n <- nrow(chip_tbl) - nrow(shown)
  lines <- c(
    sprintf(
      "Showing top %d of %d VUS (variant of undetermined significance) variants by mutated-cell count.",
      nrow(shown),
      nrow(chip_tbl)
    ),
    if (extra_n > 0L) sprintf("%d additional VUS variants not shown in detail.", extra_n) else NULL,
    "",
    "Definition:",
    definition_lines,
    "",
    "Variants:"
  )
  var_lines <- vapply(seq_len(nrow(shown)), function(i) {
    sprintf("%d. %s | mutated=%d | VAF>20=%d | VAF>20&depth>10=%d",
            i, shown$label[i], shown$mutated_cells[i], shown$high_vaf_cells[i], shown$high_vaf_depth_cells[i])
  }, character(1))
  txt <- paste(c(lines, var_lines), collapse = "\n")
  .chip_report_placeholder(paste0(sample_label, " VUS summary"), txt)
}

.chip_report_discrete_umap <- function(df, color_col, title_txt, colors = NULL, point_size = 0.55) {
  if (is.null(df) || !nrow(df) || !all(c("UMAP1", "UMAP2", color_col) %in% colnames(df))) {
    return(.chip_report_placeholder(title_txt, "UMAP unavailable"))
  }
  plot_df <- df
  plot_df[[color_col]] <- as.character(plot_df[[color_col]])
  plot_df[[color_col]][is.na(plot_df[[color_col]]) | plot_df[[color_col]] == ""] <- "NA"
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = UMAP1, y = UMAP2, color = .data[[color_col]])) +
    ggplot2::geom_point(size = point_size, alpha = 0.9) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 10, face = "bold")
    ) +
    ggplot2::labs(title = title_txt, x = NULL, y = NULL)
  if (!is.null(colors)) {
    p <- p + ggplot2::scale_color_manual(values = colors, drop = FALSE)
  }
  p
}

.chip_report_continuous_umap <- function(df, value_col, title_txt) {
  if (is.null(df) || !nrow(df) || !all(c("UMAP1", "UMAP2", value_col) %in% colnames(df))) {
    return(.chip_report_placeholder(title_txt, "Signal unavailable"))
  }
  ggplot2::ggplot(df, ggplot2::aes(x = UMAP1, y = UMAP2, color = .data[[value_col]])) +
    ggplot2::geom_point(size = 0.55, alpha = 0.85) +
    ggplot2::scale_color_viridis_c(option = "magma") +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(size = 10, face = "bold")
    ) +
    ggplot2::labs(title = title_txt, x = "UMAP1", y = "UMAP2", color = "expr")
}

.chip_report_variant_status <- function(sce, variant_id) {
  ngt_name <- .resolve_assay_name(sce, c("NGT", "ngt"), error_if_missing = FALSE)
  if (is.null(ngt_name)) return(rep("NA", ncol(sce)))
  variant_ids <- .variant_ids_from_rowdata(sce)
  row_idx <- match(variant_id, variant_ids)
  if (is.na(row_idx)) row_idx <- match(variant_id, rownames(sce))
  if (is.na(row_idx)) return(rep("NA", ncol(sce)))
  ngt <- as.numeric(SummarizedExperiment::assay(sce, ngt_name)[row_idx, , drop = TRUE])
  out <- ifelse(is.na(ngt), "No call", ifelse(ngt %in% c(1, 2), "Variant+", "Other"))
  factor(out, levels = c("Other", "Variant+", "No call"))
}

.chip_report_variant_umap <- function(sce, umap_df, variant_id, label_txt) {
  if (is.null(umap_df) || !nrow(umap_df)) return(.chip_report_placeholder(label_txt, "UMAP unavailable"))
  df <- as.data.frame(umap_df, stringsAsFactors = FALSE)
  if (!"cell" %in% colnames(df)) df$cell <- colnames(sce)
  stat <- .chip_report_variant_status(sce, variant_id)
  df$variant_status <- stat[match(df$cell, colnames(sce))]
  ord <- order(df$variant_status == "Variant+", na.last = TRUE)
  df <- df[ord, , drop = FALSE]
  .chip_report_discrete_umap(
    df = df,
    color_col = "variant_status",
    title_txt = paste0("Variant UMAP: ", label_txt),
    colors = c("Other" = "#d0d0d0", "Variant+" = "#d18f00", "No call" = "#4C78A8"),
    point_size = 1.85
  )
}

.chip_report_enrichment_plot <- function(sce, sample_label, chip_tbl, verbose = TRUE) {
  plot_df <- .chip_report_plot_df(sce, sample_label = sample_label, verbose = verbose)
  if (is.null(plot_df) || !nrow(plot_df)) {
    return(.chip_report_placeholder("Somatic enrichment", "variant_plot_df unavailable"))
  }
  if (is.null(rownames(plot_df)) || !length(rownames(plot_df))) {
    rownames(plot_df) <- .variant_ids_from_rowdata(sce)[seq_len(min(nrow(plot_df), nrow(sce)))]
  }
  out <- make_variant_enrichment_plot(plot_df, label_somatic = TRUE, label_loh = TRUE, verbose = FALSE)
  p <- out$plot
  df <- out$data
  if (is.null(rownames(df)) || !length(rownames(df))) rownames(df) <- rownames(plot_df)
  if (!is.null(chip_tbl) && nrow(chip_tbl)) {
    hit <- match(chip_tbl$variant_id[chip_tbl$show], rownames(df))
    hit <- hit[!is.na(hit)]
    if (length(hit)) {
      chip_df <- df[hit, , drop = FALSE]
      chip_df$ChipLabel <- chip_tbl$label[match(rownames(chip_df), chip_tbl$variant_id)]
      p <- p +
        ggplot2::geom_point(
          data = chip_df,
          mapping = ggplot2::aes(x = pct_tumor, y = pct_ref),
          inherit.aes = FALSE,
          shape = 23,
          fill = "#D9A300",
          color = "black",
          stroke = 0.25,
          size = 2.5,
          alpha = 0.95
        ) +
        ggrepel::geom_text_repel(
          data = chip_df,
          mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, label = ChipLabel),
          inherit.aes = FALSE,
          size = 2.6,
          color = "#7A5A00",
          max.overlaps = Inf,
          min.segment.length = 0
        )
    }
  }
  p + ggplot2::labs(title = "Somatic enrichment with VUS labels")
}

.chip_report_single_cell_plots <- function(sce, variant_id, class_col = NULL) {
  variant_ids <- .variant_ids_from_rowdata(sce)
  row_idx <- match(variant_id, variant_ids)
  if (is.na(row_idx)) row_idx <- match(variant_id, rownames(sce))
  if (is.na(row_idx)) {
    return(list(
      vaf = .chip_report_placeholder("Single-Cell VAF", "Variant not found in SCE"),
      depth = .chip_report_placeholder("Single-Cell Depth", "Variant not found in SCE"),
      ngt = .chip_report_placeholder("NGT Matrix Call", "Variant not found in SCE")
    ))
  }

  vaf_name <- .resolve_assay_name(sce, c("VAF", "vaf"), error_if_missing = FALSE)
  dp_name <- .resolve_assay_name(sce, c("DP", "dp"), error_if_missing = FALSE)
  ngt_name <- .resolve_assay_name(sce, c("NGT", "ngt"), error_if_missing = FALSE)
  if (is.null(vaf_name) || is.null(dp_name) || is.null(ngt_name)) {
    return(list(
      vaf = .chip_report_placeholder("Single-Cell VAF", "Assay unavailable"),
      depth = .chip_report_placeholder("Single-Cell Depth", "Assay unavailable"),
      ngt = .chip_report_placeholder("NGT Matrix Call", "Assay unavailable")
    ))
  }

  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  if (is.null(class_col)) {
    class_col <- .resolve_colname(cd, DEFAULT_REPORT_CLASS_COLS, error_if_missing = FALSE)
  }
  cell_group <- rep("other", ncol(sce))
  if (!is.null(class_col)) {
    cls <- tolower(as.character(cd[[class_col]]))
    cls[cls %in% c("normal", "ref")] <- "reference"
    cell_group[cls == "tumor"] <- "tumor"
    cell_group[cls == "reference"] <- "reference"
  }

  vaf_vec <- as.numeric(SummarizedExperiment::assay(sce, vaf_name)[row_idx, , drop = TRUE])
  dp_vec <- as.numeric(SummarizedExperiment::assay(sce, dp_name)[row_idx, , drop = TRUE])
  ngt_vec <- as.numeric(SummarizedExperiment::assay(sce, ngt_name)[row_idx, , drop = TRUE])
  vmax <- suppressWarnings(max(vaf_vec, na.rm = TRUE))
  if (is.finite(vmax) && vmax <= 1) vaf_vec <- vaf_vec * 100

  dat <- data.frame(
    cell_id = colnames(sce),
    group = factor(cell_group, levels = c("tumor", "reference", "other")),
    vaf = vaf_vec,
    depth = dp_vec,
    ngt = ngt_vec,
    stringsAsFactors = FALSE
  )
  dat$ngt_label <- ifelse(is.na(dat$ngt), "NA", as.character(dat$ngt))
  dat$ngt_label <- factor(dat$ngt_label, levels = c("0", "1", "2", "3", "NA"))
  ord <- order(dat$group, -ifelse(is.na(dat$vaf), -Inf, dat$vaf), na.last = TRUE)
  dat <- dat[ord, , drop = FALSE]
  dat$cell_id <- factor(dat$cell_id, levels = dat$cell_id)

  common_theme <- ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(size = 10, face = "bold")
    )

  p_vaf <- ggplot2::ggplot(dat, ggplot2::aes(x = cell_id, y = vaf, fill = group)) +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::scale_fill_manual(values = c("tumor" = "#b22222", "reference" = "#808080", "other" = "#4C78A8"), drop = FALSE) +
    common_theme +
    ggplot2::labs(title = "Single-Cell VAF", x = "Cells", y = "VAF", fill = NULL)

  p_dp <- ggplot2::ggplot(dat, ggplot2::aes(x = cell_id, y = depth, fill = group)) +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::scale_fill_manual(values = c("tumor" = "#b22222", "reference" = "#808080", "other" = "#4C78A8"), drop = FALSE) +
    common_theme +
    ggplot2::labs(title = "Single-Cell Depth", x = "Cells", y = "Depth", fill = NULL)

  p_ngt <- ggplot2::ggplot(dat, ggplot2::aes(x = cell_id, y = "NGT", fill = ngt_label)) +
    ggplot2::geom_tile(height = 0.8) +
    ggplot2::scale_fill_manual(
      values = c("0" = "#d9d9d9", "1" = "#fdae61", "2" = "#d7191c", "3" = "#2c7bb6", "NA" = "#636363"),
      drop = FALSE
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(size = 10, face = "bold")
    ) +
    ggplot2::labs(title = "NGT Matrix Call", x = "Cells", y = "", fill = "NGT")

  list(vaf = p_vaf, depth = p_dp, ngt = p_ngt)
}

.generate_chip_report <- function(
  sce,
  out_dir = ".",
  sample_label = NULL,
  output_prefix = NULL,
  chip_summary_df = NULL,
  max_variants = 10L,
  verbose = TRUE
) {
  .require_pkgs(c("ggplot2", "ggrepel", "patchwork", "SingleCellExperiment", "SummarizedExperiment", "S4Vectors"))
  .validate_sce(sce, "sce")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  out_dir <- .ensure_out_dir(out_dir)
  sample_label <- .chip_report_pick_sample_label(sce, sample_label = sample_label)
  sample_tag <- .report_sample_tag(output_prefix %||% sample_label)
  pdf_path <- file.path(out_dir, paste0("chip_report_", sample_tag, ".pdf"))
  png_path <- file.path(out_dir, paste0("chip_report_", sample_tag, ".png"))

  class_col <- .resolve_colname(SummarizedExperiment::colData(sce), DEFAULT_REPORT_CLASS_COLS, error_if_missing = FALSE)
  celltype_col <- .resolve_colname(
    SummarizedExperiment::colData(sce),
    c("cell_classification", "cluster_label", "seed_label", "final_label"),
    error_if_missing = FALSE
  )

  umap_df <- .report_get_umap_df(
    sce_sub = sce,
    sample_id = sample_label,
    class_col = class_col,
    umap_df = NULL,
    umap_coords = NULL,
    compute_umap = FALSE,
    verbose = verbose
  )
  if (!is.null(umap_df) && nrow(umap_df) && !"cell" %in% colnames(umap_df)) {
    umap_df$cell <- colnames(sce)
  }

  cd <- as.data.frame(SummarizedExperiment::colData(sce), stringsAsFactors = FALSE)
  if (!is.null(umap_df) && nrow(umap_df)) {
    idx <- match(umap_df$cell, colnames(sce))
    tumor_ref <- rep(NA_character_, nrow(umap_df))
    if (!is.null(class_col)) {
      cls <- tolower(as.character(cd[[class_col]]))
      cls[cls %in% c("normal", "ref")] <- "reference"
      tumor_ref <- ifelse(cls[idx] == "tumor", "tumor",
                          ifelse(cls[idx] == "reference", "reference", "other"))
    }
    umap_df$tumor_ref <- factor(tumor_ref, levels = c("reference", "tumor", "other"))
    if (!is.null(celltype_col)) {
      umap_df$cell_type <- as.character(cd[[celltype_col]][idx])
      umap_df$cell_type[is.na(umap_df$cell_type) | umap_df$cell_type == ""] <- "NA"
    } else {
      umap_df$cell_type <- "NA"
    }
    umap_df$CD7 <- .chip_report_marker_signal(sce, "CD7")[idx]
    umap_df$CD3 <- .chip_report_marker_signal(sce, "CD3")[idx]
    umap_df$CD38 <- .chip_report_marker_signal(sce, "CD38")[idx]
    umap_df$CD138 <- .chip_report_marker_signal(sce, "CD138")[idx]
  }

  chip_tbl <- .chip_report_select_variants(
    sce,
    sample_label = sample_label,
    output_prefix = output_prefix,
    max_variants = max_variants,
    chip_summary_df = chip_summary_df
  )
  chip_show <- chip_tbl[chip_tbl$show, , drop = FALSE]

  if (!nrow(chip_tbl)) {
    return(invisible(NULL))
  }

  p_enrich <- .chip_report_enrichment_plot(sce, sample_label = sample_label, chip_tbl = chip_tbl, verbose = verbose)
  p_tr <- .chip_report_discrete_umap(
    umap_df, "tumor_ref", "Tumor / reference UMAP",
    colors = c("reference" = "#808080", "tumor" = "#b22222", "other" = "#4C78A8")
  )
  p_celltype <- .chip_report_discrete_umap(umap_df, "cell_type", "Cell type UMAP")
  p_cd7 <- .chip_report_continuous_umap(umap_df, "CD7", "UMAP: CD7 expression")
  p_cd3 <- .chip_report_continuous_umap(umap_df, "CD3", "UMAP: CD3 expression")
  p_cd38 <- .chip_report_continuous_umap(umap_df, "CD38", "UMAP: CD38 expression")
  p_cd138 <- .chip_report_continuous_umap(umap_df, "CD138", "UMAP: CD138 expression")
  p_note <- .chip_report_note_panel(sample_label, chip_tbl, max_variants = max_variants)

  summary_page <- patchwork::wrap_plots(
    p_enrich, p_tr, p_celltype, p_cd7, p_cd3, p_cd38, p_cd138, p_note,
    ncol = 2,
    byrow = TRUE
  ) + patchwork::plot_annotation(
    title = paste0(sample_label, " VUS report"),
    subtitle = if (nrow(chip_tbl)) {
      sprintf("Top %d VUS variants shown in detail; total VUS variants detected: %d", nrow(chip_show), nrow(chip_tbl))
    } else {
      "No VUS variants detected"
    }
  )

  pages <- list(summary_page)
  if (nrow(chip_show)) {
    for (i in seq_len(nrow(chip_show))) {
      vid <- chip_show$variant_id[i]
      label_txt <- chip_show$label[i]
      p_var_umap <- .chip_report_variant_umap(sce, umap_df, vid, label_txt)
      diag_plots <- .chip_report_single_cell_plots(sce, vid, class_col = class_col)
      pages[[length(pages) + 1L]] <- patchwork::wrap_plots(
        p_var_umap, diag_plots$vaf, diag_plots$depth, diag_plots$ngt,
        ncol = 2,
        byrow = TRUE
      ) + patchwork::plot_annotation(
        title = paste0(sample_label, " | ", label_txt),
        subtitle = sprintf(
          "variant_id=%s | mutated cells=%d | VAF>20 cells=%d | VAF>20 & depth>10 cells=%d | CLNSIG=%s",
          vid,
          chip_show$mutated_cells[i],
          chip_show$high_vaf_cells[i],
          chip_show$high_vaf_depth_cells[i],
          chip_show$clnsig[i] %||% "NA"
        )
      )
    }
  }

  ggplot2::ggsave(filename = png_path, plot = summary_page, width = 14, height = 16, dpi = 220)
  grDevices::pdf(pdf_path, width = 14, height = 16, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (pg in pages) print(pg)
  grDevices::dev.off()
  on.exit(NULL, add = FALSE)

  invisible(list(
    png = png_path,
    pdf = pdf_path,
    chip_table = chip_tbl
  ))
}
