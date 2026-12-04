#' @title Clone-level feature table
#'
#' @description
#'
#' Build a per-clone table with clone fractions, mutation labels, CNV values, and
#' protein marker summaries. Designed to run after `infer_clones()` on a single
#' sample or on per-sample results produced by `cohort_clones()`.
#'
#' @param clone_res list or NULL; output from `infer_clones()` (or a `.clones.rds`)
#'   that contains `sce` and `clone_info`.
#' @param sce SingleCellExperiment or NULL; used if `clone_res` is not provided.
#' @param clone_info list or NULL; clone info list if `clone_res` is not provided.
#' @param clone_out_dir character(1) or NULL; directory with clone outputs
#'   (used to read `step6_clone_variant_labels_*.csv` if present).
#' @param sample_id character(1) or NULL; optional sample ID override.
#' @param tap_id_trim logical(1); if TRUE, extract the numeric portion from
#'   `TAP-####` (default FALSE).
#' @param protein_assay character vector; candidate protein assays to summarize.
#' @param protein_altExp character vector; candidate Protein altExp names.
#' @param cnv_altExp character vector; candidate CNV altExp names.
#' @param cnv_arm_altExp character vector; candidate CNV arm altExp names.
#' @param gene_coords data.frame or NULL; optional gene coordinate overrides
#'   with columns `gene`, `chrom`, `start`, and `end` (hg38). If NULL, gene
#'   positions are inferred from variant rowData when possible.
#' @param mutation_sep character(1); separator for mutation labels.
#' @param include_genotype logical(1); prepend genotype labels (HET/HOM/LOH) when
#'   building mutation strings (default TRUE).
#' @param write_csv logical(1); write the table to `out_path` if TRUE.
#' @param out_path character(1) or NULL; path for CSV output (required if
#'   `write_csv` is TRUE).
#' @param verbose logical(1); whether to emit progress messages.
#' @return data.frame with the requested columns.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
#' feat <- clone_feature_table(clone_res = fit, verbose = FALSE)
#' head(feat)
#' @export
clone_feature_table <- function(
  clone_res = NULL,
  sce = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  sample_id = NULL,
  tap_id_trim = FALSE,
  protein_assay = c("dsb", "clr", "logcounts", "counts", "Protein", "ADT", "adt"),
  protein_altExp = c("Protein", "protein"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_arm_altExp = c("CNV_arm", "cnv_arm"),
  gene_coords = NULL,
  mutation_sep = "; ",
  include_genotype = TRUE,
  write_csv = FALSE,
  out_path = NULL,
  verbose = TRUE
) {
  .validate_logical_scalar(tap_id_trim, "tap_id_trim")
  .validate_character_vec(protein_assay, "protein_assay")
  .validate_character_vec(protein_altExp, "protein_altExp")
  .validate_character_vec(cnv_altExp, "cnv_altExp")
  .validate_character_vec(cnv_arm_altExp, "cnv_arm_altExp")
  if (!is.null(gene_coords) && !is.data.frame(gene_coords)) {
    stop("gene_coords must be a data.frame or NULL.", call. = FALSE)
  }
  if (is.data.frame(gene_coords)) {
    needed <- c("gene", "chrom", "start", "end")
    missing <- setdiff(needed, colnames(gene_coords))
    if (length(missing)) {
      stop("gene_coords missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
    }
  }
  .validate_character_scalar(mutation_sep, "mutation_sep", allow_empty = TRUE)
  .validate_logical_scalar(include_genotype, "include_genotype")
  .validate_logical_scalar(write_csv, "write_csv")
  .validate_logical_scalar(verbose, "verbose")
  if (!is.null(out_path)) .validate_character_scalar(out_path, "out_path")
  if (isTRUE(write_csv) && (is.null(out_path) || !nzchar(out_path))) {
    stop("out_path must be provided when write_csv = TRUE.", call. = FALSE)
  }
  verbose <- .get_verbose(verbose)

  if (!is.null(clone_res)) {
    if (inherits(clone_res, "SingleCellExperiment")) {
      sce <- clone_res
    } else if (is.list(clone_res)) {
      if (is.null(sce) && !is.null(clone_res$sce)) sce <- clone_res$sce
      if (is.null(clone_info) && !is.null(clone_res$clone_info)) clone_info <- clone_res$clone_info
    }
  }

  if (is.null(sce) || !inherits(sce, "SingleCellExperiment")) {
    stop("sce must be provided (directly or via clone_res).", call. = FALSE)
  }
  if (is.null(clone_info) || !is.list(clone_info)) {
    stop("clone_info must be provided (directly or via clone_res).", call. = FALSE)
  }

  clone_summary <- clone_info$clone_summary %||% NULL
  if (is.null(clone_summary) || !nrow(clone_summary)) {
    stop("clone_info$clone_summary is missing or empty.", call. = FALSE)
  }

  clone_id_col <- if ("clone_id_final" %in% colnames(clone_summary)) {
    "clone_id_final"
  } else if ("clone_id" %in% colnames(clone_summary)) {
    "clone_id"
  } else {
    stop("clone_summary must contain clone_id or clone_id_final.", call. = FALSE)
  }

  if (!is.null(sample_id) && !is.na(sample_id) && "sample" %in% colnames(clone_summary)) {
    filtered <- clone_summary[clone_summary$sample == sample_id, , drop = FALSE]
    if (nrow(filtered)) clone_summary <- filtered
  }

  if (is.null(sample_id) || is.na(sample_id) || !nzchar(sample_id)) {
    if ("sample" %in% colnames(clone_summary)) {
      uniq <- unique(as.character(clone_summary$sample))
      uniq <- uniq[!is.na(uniq) & nzchar(uniq)]
      if (length(uniq) == 1L) sample_id <- uniq
    }
  }
  if (is.null(sample_id) || is.na(sample_id) || !nzchar(sample_id)) {
    cd <- SummarizedExperiment::colData(sce)
    sample_col <- .resolve_colname(cd, c("Sample", "sample", "Sample_ID", "SampleID", "SampleID_raw"), error_if_missing = FALSE)
    if (!is.null(sample_col)) {
      vals <- unique(as.character(cd[[sample_col]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (length(vals) == 1L) sample_id <- vals
    }
  }
  if (is.null(sample_id) || is.na(sample_id) || !nzchar(sample_id)) {
    sample_id <- "sample"
  }

  clone_ids <- as.character(clone_summary[[clone_id_col]])
  clone_ids <- clone_ids[!is.na(clone_ids) & nzchar(clone_ids)]
  if (!length(clone_ids)) {
    stop("No clone IDs found in clone_summary.", call. = FALSE)
  }

  n_cells <- if ("n_cells" %in% colnames(clone_summary)) {
    suppressWarnings(as.numeric(clone_summary$n_cells))
  } else {
    rep(NA_real_, length(clone_ids))
  }
  names(n_cells) <- clone_ids
  total_cells <- sum(n_cells, na.rm = TRUE)

  clone_vec <- NULL
  if (!is.null(clone_info$cell2clone)) {
    clone_vec <- clone_info$cell2clone
    if (is.null(names(clone_vec)) && length(clone_vec) == ncol(sce)) {
      names(clone_vec) <- colnames(sce)
    }
  }
  if (is.null(clone_vec) && "clone_id" %in% colnames(SummarizedExperiment::colData(sce))) {
    clone_vec <- as.character(SummarizedExperiment::colData(sce)$clone_id)
    names(clone_vec) <- colnames(sce)
  }
  if (!is.null(clone_vec) && !is.null(names(clone_vec))) {
    clone_vec <- clone_vec[colnames(sce)]
  }

  # CNV arm matrix
  arm_mat <- NULL
  if (!is.null(cnv_arm_altExp)) {
    cnv_arm_name <- .resolve_altExp_name(sce, cnv_arm_altExp, error_if_missing = FALSE)
    if (!is.null(cnv_arm_name)) {
      cnv_arm <- SingleCellExperiment::altExp(sce, cnv_arm_name)
      cn_assay <- .resolve_assay_name(cnv_arm, c("copy_number", "log2ratio", "counts"), error_if_missing = FALSE)
      if (!is.null(cn_assay)) arm_mat <- SummarizedExperiment::assay(cnv_arm, cn_assay)
    }
  }
  if (is.null(arm_mat)) {
    cnv_name <- .resolve_altExp_name(sce, cnv_altExp, error_if_missing = FALSE)
    if (!is.null(cnv_name)) {
      cnv_alt <- SingleCellExperiment::altExp(sce, cnv_name)
      cn_assay <- .resolve_assay_name(cnv_alt, c("copy_number", "log2ratio", "counts"), error_if_missing = FALSE)
      if (!is.null(cn_assay)) {
        cn_mat <- SummarizedExperiment::assay(cnv_alt, cn_assay)
        arm_se <- tryCatch(
          .compute_arm_level_cn(cn_mat, SummarizedExperiment::rowData(cnv_alt), SummarizedExperiment::colData(sce)),
          error = function(e) NULL
        )
        if (!is.null(arm_se)) {
          arm_mat <- SummarizedExperiment::assay(arm_se, "copy_number")
        }
      }
    }
  }
  if (!is.null(arm_mat) && !is.matrix(arm_mat)) arm_mat <- as.matrix(arm_mat)

  # Gene targets for CN columns (segment-level CN)
  gene_targets <- list(
    CN_TP53 = c("TP53"),
    CN_CRBN = c("CRBN"),
    CN_TNFSRF17 = c("TNFRSF17", "TNFSRF17"),
    CN_TRAF3 = c("TRAF3"),
    CN_MYC = c("MYC"),
    CN_CDKN2C = c("CDKN2C"),
    CN_RB1 = c("RB1"),
    CN_GPRC5D = c("GPRC5D"),
    CN_CD38 = c("CD38"),
    CN_RAS = c("NRAS", "KRAS", "HRAS")
  )

  # CNV matrix for gene-level CN
  cnv_mat <- NULL
  cnv_rd <- NULL
  if (!is.null(cnv_altExp)) {
    cnv_name <- .resolve_altExp_name(sce, cnv_altExp, error_if_missing = FALSE)
    if (!is.null(cnv_name)) {
      cnv_alt <- SingleCellExperiment::altExp(sce, cnv_name)
      cn_assay <- .resolve_assay_name(cnv_alt, c("copy_number", "log2ratio", "counts"), error_if_missing = FALSE)
      if (!is.null(cn_assay)) {
        cnv_mat <- SummarizedExperiment::assay(cnv_alt, cn_assay)
        if (!is.matrix(cnv_mat) && !is(cnv_mat, "Matrix")) cnv_mat <- as.matrix(cnv_mat)
        if (cn_assay == "log2ratio") {
          cnv_mat <- 2 * (2^cnv_mat)
        }
        cnv_rd <- as.data.frame(SummarizedExperiment::rowData(cnv_alt))
      }
    }
  }

  # Build gene coordinate map (from provided coords or variant rowData)
  gene_coord_map <- NULL
  if (is.data.frame(gene_coords)) {
    gene_coord_map <- gene_coords
  } else {
    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    gene_col <- .resolve_colname(rd, c("Gene.refGene", "Gene", "gene", "SYMBOL"), error_if_missing = FALSE)
    chr_col <- .resolve_colname(rd, c("Chr", "CHROM", "chrom"), error_if_missing = FALSE)
    start_col <- .resolve_colname(rd, c("Start", "POS", "start", "start_pos"), error_if_missing = FALSE)
    end_col <- .resolve_colname(rd, c("End", "END", "end", "end_pos"), error_if_missing = FALSE)
    if (!is.null(gene_col) && !is.null(chr_col) && !is.null(start_col)) {
      gene_raw <- as.character(rd[[gene_col]])
      chr_raw <- .normalize_chr_name(rd[[chr_col]])
      start_raw <- suppressWarnings(as.numeric(rd[[start_col]]))
      end_raw <- if (!is.null(end_col)) suppressWarnings(as.numeric(rd[[end_col]])) else start_raw
      pos_raw <- ifelse(is.finite(start_raw) & is.finite(end_raw), (start_raw + end_raw) / 2, start_raw)

      rows <- lapply(seq_along(gene_raw), function(i) {
        gtxt <- gene_raw[i]
        if (is.na(gtxt) || gtxt == "") return(NULL)
        tokens <- unlist(strsplit(gtxt, "[,;]"))
        tokens <- trimws(tokens)
        tokens <- tokens[tokens != ""]
        if (!length(tokens)) return(NULL)
        tokens <- sub("\\\\s.*$", "", tokens)
        tokens <- sub("\\\\(.*$", "", tokens)
        data.frame(
          gene = toupper(tokens),
          chrom = chr_raw[i],
          pos = pos_raw[i],
          stringsAsFactors = FALSE
        )
      })
      rows <- rows[!vapply(rows, is.null, logical(1))]
      if (length(rows)) {
        gene_df <- do.call(rbind, rows)
        gene_df <- gene_df[!is.na(gene_df$chrom) & nzchar(gene_df$chrom) & is.finite(gene_df$pos), , drop = FALSE]
        if (nrow(gene_df)) {
          gene_coord_map <- do.call(rbind, lapply(split(gene_df, gene_df$gene), function(df) {
            chrom_counts <- sort(table(df$chrom), decreasing = TRUE)
            chrom_use <- names(chrom_counts)[1]
            pos_med <- stats::median(df$pos[df$chrom == chrom_use], na.rm = TRUE)
            data.frame(gene = unique(df$gene)[1], chrom = chrom_use, start = pos_med, end = pos_med, stringsAsFactors = FALSE)
          }))
        }
      }
    }
  }
  if (is.data.frame(gene_coord_map) && nrow(gene_coord_map)) {
    gene_coord_map$gene <- toupper(as.character(gene_coord_map$gene))
    gene_coord_map$chrom <- .normalize_chr_name(gene_coord_map$chrom)
    gene_coord_map$start <- suppressWarnings(as.numeric(gene_coord_map$start))
    gene_coord_map$end <- suppressWarnings(as.numeric(gene_coord_map$end))
  }

  gene_cn_by_cell <- list()
  if (!is.null(cnv_mat) && !is.null(cnv_rd) && nrow(cnv_rd)) {
    cnv_chr_col <- .resolve_colname(cnv_rd, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
    cnv_start_col <- .resolve_colname(cnv_rd, c("START", "startPos", "start", "start_pos"), error_if_missing = FALSE)
    cnv_end_col <- .resolve_colname(cnv_rd, c("END", "endPos", "end", "end_pos"), error_if_missing = FALSE)
    if (!is.null(cnv_chr_col) && !is.null(cnv_start_col) && !is.null(cnv_end_col)) {
      cnv_chr <- .normalize_chr_name(cnv_rd[[cnv_chr_col]])
      cnv_start <- suppressWarnings(as.numeric(cnv_rd[[cnv_start_col]]))
      cnv_end <- suppressWarnings(as.numeric(cnv_rd[[cnv_end_col]]))
      for (cn_col in names(gene_targets)) {
        cand <- toupper(gene_targets[[cn_col]])
        coord_row <- NULL
        if (is.data.frame(gene_coord_map) && nrow(gene_coord_map)) {
          for (g in cand) {
            hit <- gene_coord_map[gene_coord_map$gene == g, , drop = FALSE]
            if (nrow(hit)) { coord_row <- hit[1, , drop = FALSE]; break }
          }
        }
        if (is.null(coord_row) || !nrow(coord_row)) next
        g_chr <- coord_row$chrom[1]
        g_start <- coord_row$start[1]
        g_end <- coord_row$end[1]
        if (is.na(g_chr) || !is.finite(g_start) || !is.finite(g_end)) next
        idx <- which(cnv_chr == g_chr & cnv_start <= g_end & cnv_end >= g_start)
        if (!length(idx)) next
        sub_mat <- cnv_mat[idx, , drop = FALSE]
        if (is(sub_mat, "Matrix")) sub_mat <- as.matrix(sub_mat)
        vec <- matrixStats::colMedians(sub_mat, na.rm = TRUE)
        names(vec) <- colnames(cnv_mat)
        gene_cn_by_cell[[cn_col]] <- vec
      }
    }
  }

  # Protein markers (output -> candidate rownames)
  protein_marker_map <- list(
    "CD38" = c("CD38"),
    "CD117(c-kit)" = c("CD117", "c-kit", "KIT", "CD117(c-kit)", "CD117(c-Kit)"),
    "CD138(Syndecan-1)" = c("CD138", "Syndecan-1", "SDC1"),
    "CD19" = c("CD19"),
    "CD200(OX2)" = c("CD200", "OX2"),
    "CD22" = c("CD22"),
    "CD269(BCMA)" = c("CD269", "BCMA", "TNFRSF17"),
    "CD28" = c("CD28"),
    "CD3" = c("CD3", "CD3E", "CD3e"),
    "CD307e(FcRL5)" = c("CD307e", "FCRL5", "FcRL5"),
    "CD33" = c("CD33"),
    "CD45" = c("CD45", "PTPRC"),
    "CD47" = c("CD47"),
    "CD56(NCAM)" = c("CD56", "NCAM", "NCAM1"),
    "CD7" = c("CD7"),
    "CD81(TAPA-1)" = c("CD81", "TAPA-1"),
    "CD83" = c("CD83"),
    "GPRC5D_(5026_Custom)" = c("GPRC5D_(5026_Custom)", "GPRC5D_5026_Custom", "GPRC5D"),
    "HLA-DR" = c("HLA-DR", "HLA.DR", "HLADR"),
    "mmIgG" = c("mmIgG", "IgG", "IgG1"),
    "GPRC5D" = c("GPRC5D")
  )

  output_cols <- .clone_feature_output_cols()
  out <- data.frame(matrix(NA_real_, nrow = length(clone_ids), ncol = length(output_cols)),
                    stringsAsFactors = FALSE)
  colnames(out) <- output_cols

  format_tap_id <- function(x) {
    if (is.na(x) || !nzchar(x)) return(NA_character_)
    m <- regexpr("TAP-\\d+", x, ignore.case = TRUE)
    if (m > 0) {
      val <- regmatches(x, m)
      if (isTRUE(tap_id_trim)) val <- sub("(?i)^TAP-", "", val, perl = TRUE)
      return(val)
    }
    if (isTRUE(tap_id_trim)) {
      m2 <- regexpr("\\d+", x)
      if (m2 > 0) return(regmatches(x, m2))
    }
    x
  }

  format_clone_label <- function(cid) {
    if (is.na(cid) || !nzchar(cid)) return(NA_character_)
    base <- cid
    if (grepl("C\\d+$", cid)) {
      base <- sub(".*(C\\d+)$", "\\1", cid)
    }
    if (grepl("^C\\d+$", base)) {
      num <- suppressWarnings(as.integer(sub("^C", "", base)))
      if (is.finite(num)) return(sprintf("Clone %02d", num))
    }
    cid
  }

  # Precompute arm-level CN per clone
  arm_cn_by_clone <- NULL
  if (!is.null(arm_mat) && !is.null(clone_vec)) {
    arm_cn_by_clone <- matrix(NA_real_, nrow = nrow(arm_mat), ncol = length(clone_ids),
                              dimnames = list(rownames(arm_mat), clone_ids))
    for (cid in clone_ids) {
      cell_ids <- names(clone_vec)[clone_vec == cid]
      if (!length(cell_ids)) next
      idx <- match(cell_ids, colnames(arm_mat))
      idx <- idx[!is.na(idx)]
      if (!length(idx)) next
      arm_cn_by_clone[, cid] <- matrixStats::rowMedians(arm_mat[, idx, drop = FALSE], na.rm = TRUE)
    }
  }

  # Protein marker indices
  prot_mat <- NULL
  prot_rows <- NULL
  marker_row_idx <- list()
  protein_name <- .resolve_altExp_name(sce, protein_altExp, error_if_missing = FALSE)
  if (!is.null(protein_name)) {
    prot_alt <- SingleCellExperiment::altExp(sce, protein_name)
    assay_name <- .resolve_assay_name(prot_alt, protein_assay, error_if_missing = FALSE)
    if (!is.null(assay_name)) {
      prot_mat <- SummarizedExperiment::assay(prot_alt, assay_name)
      if (!is.matrix(prot_mat) && !is(prot_mat, "Matrix")) prot_mat <- as.matrix(prot_mat)
      prot_rows <- rownames(prot_mat)
    }
  }

  normalize_marker <- function(x) toupper(gsub("[^A-Za-z0-9]+", "", x))
  if (!is.null(prot_mat) && !is.null(prot_rows)) {
    prot_norm <- normalize_marker(prot_rows)
    for (nm in names(protein_marker_map)) {
      cands <- protein_marker_map[[nm]]
      found <- NA_integer_
      for (cand in cands) {
        cand_norm <- normalize_marker(cand)
        hit <- which(prot_norm == cand_norm)
        if (length(hit)) { found <- hit[1]; break }
      }
      if (is.na(found)) {
        for (cand in cands) {
          cand_norm <- normalize_marker(cand)
          hit <- which(grepl(cand_norm, prot_norm, fixed = TRUE))
          if (length(hit)) { found <- hit[1]; break }
        }
      }
      if (!is.na(found)) marker_row_idx[[nm]] <- found
    }
  }

  # Mutation labels (prefer step6 output if present)
  mutation_df <- NULL
  if (!is.null(clone_out_dir) && nzchar(clone_out_dir)) {
    sample_tag <- NULL
    cd <- SummarizedExperiment::colData(sce)
    sample_col <- .resolve_colname(cd, c("Sample", "sample", "Sample_ID", "SampleID"), error_if_missing = FALSE)
    if (!is.null(sample_col)) {
      vals <- unique(as.character(cd[[sample_col]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (length(vals)) sample_tag <- gsub("[^A-Za-z0-9._-]", "_", paste(vals, collapse = "_"))
    }
    if (is.null(sample_tag) || !nzchar(sample_tag)) {
      sample_tag <- gsub("[^A-Za-z0-9._-]", "_", sample_id)
    }
    cand_path <- file.path(clone_out_dir, paste0("step6_clone_variant_labels_", sample_tag, ".csv"))
    if (file.exists(cand_path)) {
      mutation_df <- tryCatch(utils::read.csv(cand_path, stringsAsFactors = FALSE), error = function(e) NULL)
    }
  }

  build_mutation_string <- function(cid) {
    if (!is.null(mutation_df) && nrow(mutation_df) > 0) {
      clone_col <- if ("clone_id_final" %in% colnames(mutation_df)) {
        "clone_id_final"
      } else if ("clone_id" %in% colnames(mutation_df)) {
        "clone_id"
      } else {
        NA_character_
      }
      if (is.na(clone_col)) return(NA_character_)
      df <- mutation_df[mutation_df[[clone_col]] == cid, , drop = FALSE]
      if (!nrow(df)) {
        alt <- sub(".*(C\\d+)$", "\\1", cid)
        if (alt != cid) {
          df <- mutation_df[mutation_df[[clone_col]] == alt, , drop = FALSE]
        }
      }
      if (!nrow(df)) return(NA_character_)
      if ("final_label" %in% colnames(df)) {
        df <- df[!is.na(df$final_label) & df$final_label != "" & df$final_label != "WT" & df$final_label != "MISSING", , drop = FALSE]
      }
      if (!nrow(df)) return(NA_character_)
      labels <- vapply(seq_len(nrow(df)), function(i) {
        row <- df[i, ]
        gene <- as.character(row$gene %||% NA_character_)
        short <- as.character(row$short_variant %||% NA_character_)
        vid <- as.character(row$variant_id %||% NA_character_)
        base <- if (!is.na(gene) && nzchar(gene)) gene else NA_character_
        if (!is.na(short) && nzchar(short)) {
          base <- if (!is.na(base) && nzchar(base)) paste0(base, ":", short) else short
        }
        if (!is.na(vid) && nzchar(vid)) {
          if (is.na(base) || !nzchar(base)) {
            base <- vid
          } else if (!grepl(vid, base, fixed = TRUE)) {
            base <- paste(base, vid)
          }
        }
        if (is.na(base) || !nzchar(base)) base <- NA_character_
        if (is.na(base)) return(NA_character_)
        lbl <- base
        if (isTRUE(include_genotype) && "final_label" %in% colnames(df)) {
          fl <- as.character(row$final_label)
          if (!is.na(fl) && nzchar(fl)) lbl <- paste0("[", fl, "] ", lbl)
        }
        if ("category" %in% colnames(df)) {
          catg <- as.character(row$category)
          if (!is.na(catg) && nzchar(catg)) lbl <- paste0(lbl, " (", catg, ")")
        }
        lbl
      }, character(1))
      labels <- labels[!is.na(labels) & nzchar(labels)]
      if (!length(labels)) return(NA_character_)
      return(paste(unique(labels), collapse = mutation_sep))
    }

    # Fallback: clone_genotypes matrix
    geno_mat <- clone_info$clone_genotypes %||% NULL
    if (is.null(geno_mat) || !is.matrix(geno_mat)) return(NA_character_)
    if (!cid %in% colnames(geno_mat)) {
      alt <- sub(".*(C\\d+)$", "\\1", cid)
      if (!alt %in% colnames(geno_mat)) return(NA_character_)
      cid <- alt
    }
    geno_vec <- geno_mat[, cid]
    if (is.null(geno_vec)) return(NA_character_)
    mut_idx <- which(!is.na(geno_vec) & geno_vec %in% c(1, 2))
    if (!length(mut_idx)) return(NA_character_)

    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    gene_col <- .resolve_colname(rd, c("Gene.refGene", "Gene", "gene", "SYMBOL"), error_if_missing = FALSE)
    gene_map <- NULL
    if (!is.null(gene_col)) {
      if ("variant_id" %in% colnames(rd)) {
        gene_map <- setNames(as.character(rd[[gene_col]]), as.character(rd$variant_id))
      } else if (!is.null(rownames(rd))) {
        gene_map <- setNames(as.character(rd[[gene_col]]), rownames(rd))
      }
    }
    parse_protein_change <- function(x) {
      if (is.na(x) || x == "") return(NA_character_)
      parts <- unlist(strsplit(x, ","))
      for (p in parts) {
        fields <- unlist(strsplit(p, ":"))
        p_field <- fields[grep("^p\\.", fields)]
        if (length(p_field) > 0) return(sub("^p\\.", "", p_field[1]))
      }
      NA_character_
    }
    prot_col <- .resolve_colname(rd, c("Protein", "AAChange.refGene", "HGVSp"), error_if_missing = FALSE)
    prot_map <- NULL
    if (!is.null(prot_col)) {
      if ("variant_id" %in% colnames(rd)) {
        prot_map <- setNames(as.character(rd[[prot_col]]), as.character(rd$variant_id))
      } else if (!is.null(rownames(rd))) {
        prot_map <- setNames(as.character(rd[[prot_col]]), rownames(rd))
      }
    }

    vids <- rownames(geno_mat)[mut_idx]
    labels <- vapply(vids, function(vid) {
      gene <- if (!is.null(gene_map)) gene_map[[vid]] else NA_character_
      if (is.na(gene) || !nzchar(gene)) gene <- vid
      short <- if (!is.null(prot_map)) parse_protein_change(prot_map[[vid]]) else NA_character_
      base <- gene
      if (!is.na(short) && nzchar(short)) base <- paste0(base, ":", short)
      if (!is.na(vid) && nzchar(vid) && !grepl(vid, base, fixed = TRUE)) {
        base <- paste(base, vid)
      }
      lbl <- base
      if (isTRUE(include_genotype)) {
        g <- geno_vec[vid]
        g_lbl <- ifelse(g == 2, "HOM", ifelse(g == 1, "HET", NA_character_))
        if (!is.na(g_lbl)) lbl <- paste0("[", g_lbl, "] ", lbl)
      }
      lbl
    }, character(1))
    labels <- labels[!is.na(labels) & nzchar(labels)]
    if (!length(labels)) return(NA_character_)
    paste(unique(labels), collapse = mutation_sep)
  }

  # Fill output
  arm_cols <- as.vector(rbind(paste0("CN_chr", 1:22, "p"), paste0("CN_chr", 1:22, "q")))
  for (i in seq_along(clone_ids)) {
    cid <- clone_ids[[i]]
    out$TAP_ID[i] <- format_tap_id(sample_id)
    out$Clone[i] <- format_clone_label(cid)
    if (is.finite(n_cells[[cid]]) && is.finite(total_cells) && total_cells > 0) {
      out$Fraction[i] <- n_cells[[cid]] / total_cells
    } else {
      out$Fraction[i] <- NA_real_
    }
    out$Mutations[i] <- build_mutation_string(cid)

    # Gene-level CN (segment-based)
    if (length(gene_cn_by_cell) && !is.null(clone_vec)) {
      cell_ids <- names(clone_vec)[clone_vec == cid]
      if (length(cell_ids)) {
        for (cn_col in names(gene_targets)) {
          vec <- gene_cn_by_cell[[cn_col]] %||% NULL
          if (is.null(vec)) next
          if (is.null(names(vec)) && !is.null(colnames(cnv_mat))) names(vec) <- colnames(cnv_mat)
          idx <- match(cell_ids, names(vec))
          idx <- idx[!is.na(idx)]
          if (!length(idx)) next
          out[[cn_col]][i] <- stats::median(vec[idx], na.rm = TRUE)
        }
      }
    }
    # Arm CNs
    if (!is.null(arm_cn_by_clone)) {
      for (ac in arm_cols) {
        arm_label <- sub("^CN_", "", ac)
        if (arm_label %in% rownames(arm_cn_by_clone)) {
          out[[ac]][i] <- arm_cn_by_clone[arm_label, cid]
        }
      }
    }

    # Protein markers
    if (!is.null(prot_mat) && !is.null(clone_vec) && length(marker_row_idx)) {
      cell_ids <- names(clone_vec)[clone_vec == cid]
      if (length(cell_ids)) {
        idx <- match(cell_ids, colnames(prot_mat))
        idx <- idx[!is.na(idx)]
        if (length(idx)) {
          rows_needed <- unique(unlist(marker_row_idx, use.names = FALSE))
          sub_mat <- prot_mat[rows_needed, idx, drop = FALSE]
          if (is(sub_mat, "Matrix")) {
            row_means <- Matrix::rowMeans(sub_mat, na.rm = TRUE)
          } else {
            row_means <- rowMeans(sub_mat, na.rm = TRUE)
          }
          row_means <- setNames(row_means, rows_needed)
          for (nm in names(marker_row_idx)) {
            rid <- marker_row_idx[[nm]]
            if (!is.null(rid) && !is.na(rid)) {
              out[[nm]][i] <- row_means[as.character(rid)]
            }
          }
        }
      }
    }
  }

  if (isTRUE(write_csv)) {
    utils::write.csv(out, out_path, row.names = FALSE, quote = TRUE)
  }
  out
}

#' @title Write TAP clone summary CSV
#'
#' @description
#'
#' Build a clone-level summary table and write `<TAP-ID>_summary.csv` with:
#' TAP ID, clone number, clone fraction, somatic mutation labels (HET/HOM),
#' LOH labels, focal copy number for key genes, chromosome-arm copy number
#' (chr1-22 p/q), and normalized protein expression per clone
#' (z-scored by default).
#'
#' @param clone_res list or NULL; output from `infer_clones()` containing `sce`
#'   and `clone_info`.
#' @param sce SingleCellExperiment or NULL; used if `clone_res` is not provided.
#' @param clone_info list or NULL; clone info list if `clone_res` is not provided.
#' @param clone_out_dir character(1) or NULL; clone output directory containing
#'   `step6_clone_variant_labels_*.csv`.
#' @param sample_id character(1) or NULL; sample override for selecting clone rows.
#' @param tap_id character(1) or NULL; TAP ID override (for output filename and
#'   `TAP_ID` column). If NULL, parsed from `sample_id`.
#' @param protein_assay character vector; candidate protein assays to summarize.
#' @param protein_scale character(1); protein summary scale: `"zscore"` (default)
#'   or `"raw"` to return clone-level normalized protein means without z-scoring.
#' @param protein_altExp character vector; candidate Protein altExp names.
#' @param cnv_altExp character vector; candidate CNV altExp names.
#' @param cnv_arm_altExp character vector; candidate CNV arm altExp names.
#' @param cnv_assay character vector; candidate CNV assays for copy-number values.
#' @param out_dir character(1); output directory when `out_path` is NULL.
#' @param write_csv logical(1); whether to write CSV output.
#' @param out_path character(1) or NULL; explicit output CSV path.
#' @param mutation_sep character(1); separator for somatic mutation labels.
#' @param loh_sep character(1); separator for LOH labels.
#' @param verbose logical(1); whether to emit progress messages.
#' @return data.frame summary table. When `write_csv = TRUE`, an `out_path`
#'   attribute is attached.
#' @examples
#' sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
#' som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#' fit <- infer_clones(som$sce, out_dir = tempfile(), verbose = FALSE)
#' out <- write_tap_clone_summary(clone_res = fit, out_dir = tempfile(),
#'                                verbose = FALSE)
#' out
#' @export
write_tap_clone_summary <- function(
  clone_res = NULL,
  sce = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  sample_id = NULL,
  tap_id = NULL,
  protein_assay = c("clr", "dsb", "logcounts", "counts", "Protein", "ADT", "adt"),
  protein_scale = c("zscore", "raw"),
  protein_altExp = c("Protein", "protein"),
  cnv_altExp = c("CNV", "cnv"),
  cnv_arm_altExp = c("CNV_arm", "cnv_arm"),
  cnv_assay = c("copy_number", "centered", "cn_centered", "log2ratio", "counts"),
  out_dir = ".",
  write_csv = TRUE,
  out_path = NULL,
  mutation_sep = ", ",
  loh_sep = ", ",
  verbose = TRUE
) {
  protein_scale <- match.arg(protein_scale)
  .validate_character_vec(protein_assay, "protein_assay")
  .validate_character_vec(protein_altExp, "protein_altExp")
  .validate_character_vec(cnv_altExp, "cnv_altExp")
  .validate_character_vec(cnv_arm_altExp, "cnv_arm_altExp")
  .validate_character_vec(cnv_assay, "cnv_assay")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_logical_scalar(write_csv, "write_csv")
  .validate_character_scalar(mutation_sep, "mutation_sep", allow_empty = TRUE)
  .validate_character_scalar(loh_sep, "loh_sep", allow_empty = TRUE)
  .validate_logical_scalar(verbose, "verbose")
  if (!is.null(sample_id)) .validate_character_scalar(sample_id, "sample_id")
  if (!is.null(tap_id)) .validate_character_scalar(tap_id, "tap_id")
  if (!is.null(clone_out_dir)) .validate_character_scalar(clone_out_dir, "clone_out_dir")
  if (!is.null(out_path)) .validate_character_scalar(out_path, "out_path")
  verbose <- .get_verbose(verbose)

  if (!is.null(clone_res)) {
    if (inherits(clone_res, "SingleCellExperiment")) {
      sce <- clone_res
    } else if (is.list(clone_res)) {
      if (is.null(sce) && !is.null(clone_res$sce)) sce <- clone_res$sce
      if (is.null(clone_info) && !is.null(clone_res$clone_info)) clone_info <- clone_res$clone_info
    }
  }
  if (is.null(sce) || !inherits(sce, "SingleCellExperiment")) {
    stop("sce must be provided (directly or via clone_res).", call. = FALSE)
  }
  if (is.null(clone_info) || !is.list(clone_info)) {
    stop("clone_info must be provided (directly or via clone_res).", call. = FALSE)
  }

  sanitize_tag <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)
  extract_tap_id <- function(x) {
    if (is.na(x) || !nzchar(x)) return(NA_character_)
    m <- regexpr("TAP-\\d+", x, ignore.case = TRUE)
    if (m <= 0) return(NA_character_)
    toupper(regmatches(x, m))
  }
  normalize_tap_id <- function(x) {
    if (is.na(x) || !nzchar(x)) return(NA_character_)
    x <- toupper(trimws(x))
    if (!grepl("^TAP-", x)) x <- paste0("TAP-", x)
    x
  }
  first_gene <- function(x) {
    if (is.na(x) || !nzchar(x)) return(NA_character_)
    tok <- unlist(strsplit(as.character(x), "[,;]"))
    tok <- trimws(tok)
    tok <- tok[nzchar(tok)]
    if (!length(tok)) return(NA_character_)
    toupper(tok[1])
  }
  format_short_variant <- function(short_variant, variant_id = NA_character_) {
    short_variant <- trimws(as.character(short_variant))
    if (is.na(short_variant) || !nzchar(short_variant)) return(NA_character_)
    if (!is.na(variant_id) && nzchar(variant_id) && identical(short_variant, as.character(variant_id))) {
      return(NA_character_)
    }
    if (grepl("^chr[0-9XYM]+:", short_variant, ignore.case = TRUE)) return(NA_character_)
    if (grepl("^p\\.", short_variant, ignore.case = TRUE)) {
      return(sub("^p\\.", "p.", short_variant, ignore.case = TRUE))
    }
    if (grepl("^[A-Za-z*][0-9]+[A-Za-z*]+$", short_variant) && !grepl("\\s", short_variant)) {
      return(paste0("p.", short_variant))
    }
    NA_character_
  }
  format_variant_coordinate <- function(variant_id) {
    variant_id <- trimws(as.character(variant_id))
    if (is.na(variant_id) || !nzchar(variant_id)) return(NA_character_)
    parts <- unlist(strsplit(variant_id, ":", fixed = TRUE))
    if (length(parts) < 3) return(NA_character_)
    chrom <- trimws(parts[1])
    pos_raw <- gsub(",", "", trimws(parts[2]), fixed = TRUE)
    pos_num <- suppressWarnings(as.numeric(pos_raw))
    pos_fmt <- if (is.finite(pos_num)) {
      format(pos_num, scientific = FALSE, big.mark = ",", trim = TRUE)
    } else {
      trimws(parts[2])
    }
    ref_alt <- paste(parts[3:length(parts)], collapse = ":")
    if (!nzchar(chrom) || !nzchar(ref_alt)) return(NA_character_)
    paste0(chrom, ":", pos_fmt, ":", ref_alt)
  }
  extract_clone_number <- function(clone_id) {
    if (is.na(clone_id) || !nzchar(clone_id)) return(NA_integer_)
    m <- regexpr("C0*[0-9]+$", clone_id, ignore.case = TRUE)
    if (m <= 0) return(NA_integer_)
    hit <- regmatches(clone_id, m)
    suppressWarnings(as.integer(sub("^C0*", "", toupper(hit))))
  }

  clone_summary <- clone_info$clone_summary %||% NULL
  if (is.null(clone_summary) || !nrow(clone_summary)) {
    stop("clone_info$clone_summary is missing or empty.", call. = FALSE)
  }
  clone_id_col <- if ("clone_id_final" %in% colnames(clone_summary)) {
    "clone_id_final"
  } else if ("clone_id" %in% colnames(clone_summary)) {
    "clone_id"
  } else {
    stop("clone_summary must contain clone_id or clone_id_final.", call. = FALSE)
  }

  if ((is.null(sample_id) || is.na(sample_id) || !nzchar(sample_id)) && "sample" %in% colnames(clone_summary)) {
    sample_vals <- unique(as.character(clone_summary$sample))
    sample_vals <- sample_vals[!is.na(sample_vals) & nzchar(sample_vals)]
    if (length(sample_vals) == 1L) sample_id <- sample_vals[1]
  }
  if ((is.null(sample_id) || is.na(sample_id) || !nzchar(sample_id))) {
    cd <- SummarizedExperiment::colData(sce)
    sample_col_cd <- .resolve_colname(cd, c("Sample", "sample", "Sample_ID", "SampleID", "SampleID_raw"), error_if_missing = FALSE)
    if (!is.null(sample_col_cd)) {
      vals <- unique(as.character(cd[[sample_col_cd]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (length(vals) == 1L) sample_id <- vals[1]
    }
  }
  if (!is.null(sample_id) && !is.na(sample_id) && nzchar(sample_id) && "sample" %in% colnames(clone_summary)) {
    keep <- clone_summary$sample == sample_id
    if (any(keep, na.rm = TRUE)) clone_summary <- clone_summary[keep, , drop = FALSE]
  }
  if (!nrow(clone_summary)) {
    stop("No clone_summary rows remain after sample filtering.", call. = FALSE)
  }

  if (is.null(tap_id) || is.na(tap_id) || !nzchar(tap_id)) tap_id <- extract_tap_id(sample_id %||% "")
  if ((is.null(tap_id) || is.na(tap_id) || !nzchar(tap_id)) && "sample" %in% colnames(clone_summary)) {
    tap_id <- extract_tap_id(as.character(clone_summary$sample[1]))
  }
  if (is.null(tap_id) || is.na(tap_id) || !nzchar(tap_id)) {
    stop("Could not determine TAP ID. Provide tap_id explicitly.", call. = FALSE)
  }
  tap_id <- normalize_tap_id(tap_id)

  clone_ids <- as.character(clone_summary[[clone_id_col]])
  clone_ids <- clone_ids[!is.na(clone_ids) & nzchar(clone_ids)]
  clone_ids <- unique(clone_ids)
  if (!length(clone_ids)) stop("No clone IDs found in clone_summary.", call. = FALSE)

  clone_numbers <- vapply(clone_ids, extract_clone_number, integer(1))
  ord <- order(ifelse(is.na(clone_numbers), Inf, clone_numbers), clone_ids)
  clone_ids <- clone_ids[ord]
  clone_numbers <- clone_numbers[ord]

  clone_vec <- NULL
  if (!is.null(clone_info$cell2clone)) {
    clone_vec <- clone_info$cell2clone
    if (is.null(names(clone_vec)) && length(clone_vec) == ncol(sce)) names(clone_vec) <- colnames(sce)
  }
  if (is.null(clone_vec) && "clone_id" %in% colnames(SummarizedExperiment::colData(sce))) {
    clone_vec <- as.character(SummarizedExperiment::colData(sce)$clone_id)
    names(clone_vec) <- colnames(sce)
  }
  if (!is.null(clone_vec) && !is.null(names(clone_vec))) clone_vec <- clone_vec[colnames(sce)]

  sample_cells <- colnames(sce)
  if (!is.null(sample_id) && !is.na(sample_id) && nzchar(sample_id)) {
    cd <- SummarizedExperiment::colData(sce)
    sample_col_cd <- .resolve_colname(cd, c("Sample", "sample", "Sample_ID", "SampleID", "SampleID_raw"), error_if_missing = FALSE)
    if (!is.null(sample_col_cd)) {
      sample_cells <- rownames(cd)[as.character(cd[[sample_col_cd]]) == sample_id]
      sample_cells <- sample_cells[!is.na(sample_cells) & nzchar(sample_cells)]
      if (!length(sample_cells)) sample_cells <- colnames(sce)
    }
  }

  cells_for_clone <- function(cid) {
    if (is.null(clone_vec) || is.null(names(clone_vec))) return(character(0))
    vals <- as.character(clone_vec)
    ids <- names(clone_vec)
    hit <- vals == cid
    if (!any(hit, na.rm = TRUE)) {
      cid_short <- sub(".*(C\\d+)$", "\\1", cid)
      hit <- vals == cid_short | grepl(paste0("(^|_)", cid_short, "$"), vals)
    }
    out_cells <- ids[which(hit)]
    intersect(out_cells, sample_cells)
  }

  n_cells <- rep(NA_real_, length(clone_ids))
  names(n_cells) <- clone_ids
  if ("n_cells" %in% colnames(clone_summary)) {
    n_vec <- suppressWarnings(as.numeric(clone_summary$n_cells))
    names(n_vec) <- as.character(clone_summary[[clone_id_col]])
    n_cells[names(n_vec)] <- n_vec
  }
  for (cid in clone_ids) {
    if (!is.finite(n_cells[[cid]])) n_cells[[cid]] <- length(cells_for_clone(cid))
  }
  total_tumor_cells <- sum(n_cells, na.rm = TRUE)
  clone_fraction <- if (is.finite(total_tumor_cells) && total_tumor_cells > 0) {
    as.numeric(n_cells / total_tumor_cells)
  } else {
    rep(NA_real_, length(clone_ids))
  }

  # Mutation/LOH labels from step6 CSV when available.
  if (is.null(clone_out_dir)) clone_out_dir <- out_dir
  find_clone_label_csv <- function(dir_path) {
    if (is.null(dir_path) || is.na(dir_path) || !nzchar(dir_path) || !dir.exists(dir_path)) return(NULL)
    candidates <- character(0)
    if (!is.null(sample_id) && !is.na(sample_id) && nzchar(sample_id)) {
      candidates <- c(candidates, file.path(dir_path, paste0("step6_clone_variant_labels_", sanitize_tag(sample_id), ".csv")))
    }
    if (!is.null(tap_id) && !is.na(tap_id) && nzchar(tap_id)) {
      candidates <- c(candidates, file.path(dir_path, paste0("step6_clone_variant_labels_", sanitize_tag(tap_id), ".csv")))
    }
    candidates <- unique(candidates)
    for (cand in candidates) if (file.exists(cand)) return(cand)

    files <- list.files(dir_path, pattern = "^step6_clone_variant_labels_.*\\.csv$", full.names = TRUE)
    if (!length(files)) return(NULL)
    if (!is.null(sample_id) && !is.na(sample_id) && nzchar(sample_id)) {
      tag <- sanitize_tag(sample_id)
      hit <- files[grepl(tag, basename(files), fixed = TRUE)]
      if (length(hit)) return(hit[1])
    }
    if (!is.null(tap_id) && !is.na(tap_id) && nzchar(tap_id)) {
      hit <- files[grepl(toupper(tap_id), toupper(basename(files)), fixed = TRUE)]
      if (length(hit)) return(hit[1])
      tap_num <- sub("(?i)^TAP-", "", tap_id, perl = TRUE)
      hit <- files[grepl(tap_num, basename(files), fixed = TRUE)]
      if (length(hit)) return(hit[1])
    }
    if (length(files) == 1L) return(files[1])
    NULL
  }

  mutation_df <- NULL
  clone_labels_path <- find_clone_label_csv(clone_out_dir)
  if (!is.null(clone_labels_path) && file.exists(clone_labels_path)) {
    mutation_df <- tryCatch(utils::read.csv(clone_labels_path, stringsAsFactors = FALSE), error = function(e) NULL)
  }

  mutation_clone_col <- NULL
  if (!is.null(mutation_df) && nrow(mutation_df)) {
    mutation_clone_col <- if ("clone_id_final" %in% colnames(mutation_df)) {
      "clone_id_final"
    } else if ("clone_id" %in% colnames(mutation_df)) {
      "clone_id"
    } else {
      NULL
    }
  }

  subset_mutation_rows <- function(cid) {
    if (is.null(mutation_df) || !nrow(mutation_df) || is.null(mutation_clone_col)) return(mutation_df[0, , drop = FALSE])
    vals <- as.character(mutation_df[[mutation_clone_col]])
    hit <- vals == cid
    if (!any(hit, na.rm = TRUE)) {
      cid_short <- sub(".*(C\\d+)$", "\\1", cid)
      hit <- vals == cid_short | grepl(paste0("(^|_)", cid_short, "$"), vals)
    }
    mutation_df[which(hit), , drop = FALSE]
  }

  # Fallback maps from clone_genotypes when step6 labels are unavailable.
  geno_mat <- clone_info$clone_genotypes %||% NULL
  rd <- as.data.frame(SummarizedExperiment::rowData(sce))
  rd_key <- if ("variant_id" %in% colnames(rd)) as.character(rd$variant_id) else rownames(rd)
  rd_key <- as.character(rd_key)
  gene_col_rd <- .resolve_colname(rd, c("Gene.refGene", "Gene", "gene", "SYMBOL"), error_if_missing = FALSE)
  prot_col_rd <- .resolve_colname(rd, c("Protein", "AAChange.refGene", "HGVSp"), error_if_missing = FALSE)
  gene_map <- if (!is.null(gene_col_rd)) setNames(as.character(rd[[gene_col_rd]]), rd_key) else NULL
  prot_map <- if (!is.null(prot_col_rd)) setNames(as.character(rd[[prot_col_rd]]), rd_key) else NULL
  parse_protein_change <- function(x) {
    if (is.na(x) || !nzchar(x)) return(NA_character_)
    parts <- unlist(strsplit(x, ","))
    for (p in parts) {
      fields <- unlist(strsplit(p, ":"))
      p_field <- fields[grep("^p\\.", fields)]
      if (length(p_field)) return(sub("^p\\.", "p.", p_field[1]))
    }
    NA_character_
  }

  build_somatic_string <- function(cid) {
    if (!is.null(mutation_df) && nrow(mutation_df) && !is.null(mutation_clone_col)) {
      df <- subset_mutation_rows(cid)
      if (!nrow(df)) return(NA_character_)
      gt <- rep(NA_character_, nrow(df))
      if ("final_label" %in% colnames(df)) {
        gt <- toupper(trimws(as.character(df$final_label)))
      } else if ("genotype" %in% colnames(df)) {
        gt <- toupper(trimws(as.character(df$genotype)))
      }
      has_category <- "category" %in% colnames(df)
      if (isTRUE(has_category)) {
        catg <- toupper(trimws(as.character(df$category)))
        keep <- catg == "SOMATIC"
      } else {
        keep <- rep(TRUE, nrow(df))
      }
      keep <- keep & gt %in% c("HET", "HOM")
      df <- df[keep, , drop = FALSE]
      gt <- gt[keep]
      if (!nrow(df)) return(NA_character_)

      labels <- vapply(seq_len(nrow(df)), function(i) {
        gene <- if ("gene" %in% colnames(df)) first_gene(df$gene[i]) else NA_character_
        vid <- if ("variant_id" %in% colnames(df)) as.character(df$variant_id[i]) else NA_character_
        short <- if ("short_variant" %in% colnames(df)) format_short_variant(df$short_variant[i], vid) else NA_character_
        coord <- format_variant_coordinate(vid)
        base <- gene
        if (!is.na(short) && nzchar(short)) {
          if (is.na(base) || !nzchar(base)) {
            base <- short
          } else {
            base <- paste0(base, ":", short)
          }
        }
        if (!is.na(coord) && nzchar(coord)) {
          if (is.na(base) || !nzchar(base)) {
            base <- coord
          } else {
            base <- paste(base, coord)
          }
        }
        if (is.na(base) || !nzchar(base)) base <- vid
        if (is.na(base) || !nzchar(base)) return(NA_character_)
        paste(base, gt[i])
      }, character(1))
      labels <- labels[!is.na(labels) & nzchar(labels)]
      if (!length(labels)) return(NA_character_)
      return(paste(unique(labels), collapse = mutation_sep))
    }

    if (is.null(geno_mat) || !is.matrix(geno_mat) || !ncol(geno_mat)) return(NA_character_)
    cid_use <- cid
    if (!cid_use %in% colnames(geno_mat)) {
      cid_short <- sub(".*(C\\d+)$", "\\1", cid_use)
      alt <- colnames(geno_mat)[grepl(paste0("(^|_)", cid_short, "$"), colnames(geno_mat))]
      if (!length(alt)) return(NA_character_)
      cid_use <- alt[1]
    }
    gvec <- geno_mat[, cid_use, drop = TRUE]
    keep <- which(!is.na(gvec) & gvec %in% c(1, 2))
    if (!length(keep)) return(NA_character_)
    vids <- rownames(geno_mat)[keep]
    labels <- vapply(vids, function(vid) {
      gene <- if (!is.null(gene_map)) first_gene(gene_map[[vid]]) else NA_character_
      short <- if (!is.null(prot_map)) parse_protein_change(prot_map[[vid]]) else NA_character_
      coord <- format_variant_coordinate(vid)
      base <- gene
      if (!is.na(short) && nzchar(short)) {
        if (is.na(base) || !nzchar(base)) {
          base <- short
        } else {
          base <- paste0(base, ":", short)
        }
      }
      if (!is.na(coord) && nzchar(coord)) {
        if (is.na(base) || !nzchar(base)) {
          base <- coord
        } else {
          base <- paste(base, coord)
        }
      }
      if (is.na(base) || !nzchar(base)) base <- vid
      gt <- ifelse(gvec[vid] == 2, "HOM", "HET")
      paste(base, gt)
    }, character(1))
    labels <- labels[!is.na(labels) & nzchar(labels)]
    if (!length(labels)) return(NA_character_)
    paste(unique(labels), collapse = mutation_sep)
  }

  build_loh_string <- function(cid) {
    if (is.null(mutation_df) || !nrow(mutation_df) || is.null(mutation_clone_col)) return(NA_character_)
    df <- subset_mutation_rows(cid)
    if (!nrow(df)) return(NA_character_)
    catg <- if ("category" %in% colnames(df)) toupper(trimws(as.character(df$category))) else rep(NA_character_, nrow(df))
    fl <- if ("final_label" %in% colnames(df)) toupper(trimws(as.character(df$final_label))) else rep(NA_character_, nrow(df))
    keep <- grepl("^LOH", catg) | grepl("^LOH", fl)
    df <- df[keep, , drop = FALSE]
    catg <- catg[keep]
    fl <- fl[keep]
    if (!nrow(df)) return(NA_character_)
    labels <- vapply(seq_len(nrow(df)), function(i) {
      gene <- if ("gene" %in% colnames(df)) first_gene(df$gene[i]) else NA_character_
      lbl <- fl[i]
      if (is.na(lbl) || !nzchar(lbl) || !grepl("^LOH", lbl)) lbl <- catg[i]
      if (is.na(lbl) || !nzchar(lbl) || !grepl("^LOH", lbl)) lbl <- "LOH"
      lbl <- gsub("_", " ", toupper(lbl), fixed = TRUE)
      if (!is.na(gene) && nzchar(gene)) {
        paste(lbl, gene)
      } else {
        lbl
      }
    }, character(1))
    labels <- labels[!is.na(labels) & nzchar(labels)]
    if (!length(labels)) return(NA_character_)
    paste(unique(labels), collapse = loh_sep)
  }

  # CNV matrices.
  cnv_name <- .resolve_altExp_name(sce, cnv_altExp, error_if_missing = FALSE)
  if (is.null(cnv_name)) stop("CNV altExp not found; cannot compute copy-number summary.", call. = FALSE)
  cnv_alt <- SingleCellExperiment::altExp(sce, cnv_name)
  cn_assay_name <- .resolve_assay_name(cnv_alt, cnv_assay, error_if_missing = FALSE)
  if (is.null(cn_assay_name)) {
    stop("No requested CNV assay found in CNV altExp.", call. = FALSE)
  }
  cnv_mat <- SummarizedExperiment::assay(cnv_alt, cn_assay_name)
  if (cn_assay_name == "log2ratio") cnv_mat <- 2 * (2^cnv_mat)
  cnv_rd <- as.data.frame(SummarizedExperiment::rowData(cnv_alt))
  cnv_chr_col <- .resolve_colname(cnv_rd, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
  cnv_start_col <- .resolve_colname(cnv_rd, c("START", "startPos", "start", "start_pos"), error_if_missing = FALSE)
  cnv_end_col <- .resolve_colname(cnv_rd, c("END", "endPos", "end", "end_pos"), error_if_missing = FALSE)
  if (is.null(cnv_chr_col) || is.null(cnv_start_col) || is.null(cnv_end_col)) {
    stop("CNV rowData must include chromosome/start/end columns.", call. = FALSE)
  }
  cnv_chr <- .normalize_chr_name(cnv_rd[[cnv_chr_col]])
  cnv_start <- suppressWarnings(as.numeric(cnv_rd[[cnv_start_col]]))
  cnv_end <- suppressWarnings(as.numeric(cnv_rd[[cnv_end_col]]))

  # Focal gene copy-number targets.
  gene_targets <- list(
    CN_TP53 = c("TP53"),
    CN_CRBN = c("CRBN"),
    CN_TNFSRF17 = c("TNFRSF17", "TNFSRF17"),
    CN_TRAF3 = c("TRAF3"),
    CN_MYC = c("MYC"),
    CN_CDKN2C = c("CDKN2C"),
    CN_RB1 = c("RB1"),
    CN_GPRC5D = c("GPRC5D")
  )
  target_genes <- unique(toupper(unlist(gene_targets, use.names = FALSE)))

  rd_gene_col <- .resolve_colname(rd, c("Gene.refGene", "Gene", "gene", "SYMBOL"), error_if_missing = FALSE)
  rd_chr_col <- .resolve_colname(rd, c("Chr", "CHROM", "chrom"), error_if_missing = FALSE)
  rd_start_col <- .resolve_colname(rd, c("Start", "POS", "start", "start_pos"), error_if_missing = FALSE)
  rd_end_col <- .resolve_colname(rd, c("End", "END", "end", "end_pos"), error_if_missing = FALSE)

  gene_coord_map <- NULL
  if (!is.null(rd_gene_col) && !is.null(rd_chr_col) && !is.null(rd_start_col)) {
    gene_raw <- as.character(rd[[rd_gene_col]])
    chr_raw <- .normalize_chr_name(rd[[rd_chr_col]])
    start_raw <- suppressWarnings(as.numeric(rd[[rd_start_col]]))
    end_raw <- if (!is.null(rd_end_col)) suppressWarnings(as.numeric(rd[[rd_end_col]])) else start_raw
    pos_raw <- ifelse(is.finite(start_raw) & is.finite(end_raw), (start_raw + end_raw) / 2, start_raw)

    rows <- lapply(seq_along(gene_raw), function(i) {
      if (is.na(gene_raw[i]) || !nzchar(gene_raw[i])) return(NULL)
      tok <- unlist(strsplit(gene_raw[i], "[,;]"))
      tok <- toupper(trimws(tok))
      tok <- tok[nzchar(tok)]
      tok <- tok[tok %in% target_genes]
      if (!length(tok)) return(NULL)
      data.frame(gene = tok, chrom = chr_raw[i], pos = pos_raw[i], stringsAsFactors = FALSE)
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows)) {
      gene_df <- do.call(rbind, rows)
      gene_df <- gene_df[!is.na(gene_df$chrom) & nzchar(gene_df$chrom) & is.finite(gene_df$pos), , drop = FALSE]
      if (nrow(gene_df)) {
        gene_coord_map <- do.call(rbind, lapply(split(gene_df, gene_df$gene), function(df0) {
          chrom_counts <- sort(table(df0$chrom), decreasing = TRUE)
          chrom_use <- names(chrom_counts)[1]
          pos_med <- stats::median(df0$pos[df0$chrom == chrom_use], na.rm = TRUE)
          data.frame(gene = unique(df0$gene)[1], chrom = chrom_use, start = pos_med, end = pos_med, stringsAsFactors = FALSE)
        }))
      }
    }
  }

  gene_cn_by_cell <- list()
  if (!is.null(gene_coord_map) && nrow(gene_coord_map)) {
    for (cn_col in names(gene_targets)) {
      cand <- toupper(gene_targets[[cn_col]])
      coord_row <- NULL
      for (g in cand) {
        hit <- gene_coord_map[gene_coord_map$gene == g, , drop = FALSE]
        if (nrow(hit)) {
          coord_row <- hit[1, , drop = FALSE]
          break
        }
      }
      if (is.null(coord_row) || !nrow(coord_row)) next
      g_chr <- coord_row$chrom[1]
      g_start <- suppressWarnings(as.numeric(coord_row$start[1]))
      g_end <- suppressWarnings(as.numeric(coord_row$end[1]))
      if (is.na(g_chr) || !is.finite(g_start) || !is.finite(g_end)) next
      idx <- which(cnv_chr == g_chr & cnv_start <= g_end & cnv_end >= g_start)
      if (!length(idx)) next
      sub_mat <- cnv_mat[idx, , drop = FALSE]
      if (is(sub_mat, "Matrix")) sub_mat <- as.matrix(sub_mat)
      vec <- matrixStats::colMedians(sub_mat, na.rm = TRUE)
      names(vec) <- colnames(cnv_mat)
      gene_cn_by_cell[[cn_col]] <- vec
    }
  }

  # Arm-level CN.
  arm_mat <- NULL
  cnv_arm_name <- .resolve_altExp_name(sce, cnv_arm_altExp, error_if_missing = FALSE)
  if (!is.null(cnv_arm_name)) {
    cnv_arm <- SingleCellExperiment::altExp(sce, cnv_arm_name)
    arm_assay <- .resolve_assay_name(cnv_arm, unique(c(cnv_assay, "copy_number", "log2ratio", "counts")), error_if_missing = FALSE)
    if (!is.null(arm_assay)) {
      arm_mat <- SummarizedExperiment::assay(cnv_arm, arm_assay)
      if (arm_assay == "log2ratio") arm_mat <- 2 * (2^arm_mat)
    }
  }
  if (is.null(arm_mat)) {
    arm_se <- tryCatch(
      .compute_arm_level_cn(cnv_mat, SummarizedExperiment::rowData(cnv_alt), SummarizedExperiment::colData(sce)),
      error = function(e) NULL
    )
    if (!is.null(arm_se)) arm_mat <- SummarizedExperiment::assay(arm_se, "copy_number")
  }
  if (is.null(arm_mat)) stop("Could not compute chromosome-arm copy number.", call. = FALSE)
  if (!is.matrix(arm_mat) && !is(arm_mat, "Matrix")) arm_mat <- as.matrix(arm_mat)

  arm_cn_by_clone <- matrix(
    NA_real_,
    nrow = nrow(arm_mat),
    ncol = length(clone_ids),
    dimnames = list(rownames(arm_mat), clone_ids)
  )
  for (cid in clone_ids) {
    cc <- cells_for_clone(cid)
    idx <- match(cc, colnames(arm_mat))
    idx <- idx[!is.na(idx)]
    if (!length(idx)) next
    if (is(arm_mat, "Matrix")) {
      arm_cn_by_clone[, cid] <- matrixStats::rowMedians(as.matrix(arm_mat[, idx, drop = FALSE]), na.rm = TRUE)
    } else {
      arm_cn_by_clone[, cid] <- matrixStats::rowMedians(arm_mat[, idx, drop = FALSE], na.rm = TRUE)
    }
  }

  # Protein matrix by clone (z-scored by default).
  protein_name <- .resolve_altExp_name(sce, protein_altExp, error_if_missing = FALSE)
  if (is.null(protein_name)) stop("Protein altExp not found; cannot compute protein summary.", call. = FALSE)
  prot_alt <- SingleCellExperiment::altExp(sce, protein_name)
  protein_assay_name <- .resolve_assay_name(prot_alt, protein_assay, error_if_missing = FALSE)
  if (is.null(protein_assay_name)) {
    stop("No requested protein assay found in Protein altExp.", call. = FALSE)
  }
  prot_mat <- SummarizedExperiment::assay(prot_alt, protein_assay_name)
  if (!is.matrix(prot_mat) && !is(prot_mat, "Matrix")) prot_mat <- as.matrix(prot_mat)
  if (is.null(rownames(prot_mat))) stop("Protein assay is missing feature names.", call. = FALSE)

  protein_cols <- make.unique(as.character(rownames(prot_mat)))
  protein_means <- matrix(
    NA_real_,
    nrow = length(clone_ids),
    ncol = nrow(prot_mat),
    dimnames = list(clone_ids, protein_cols)
  )
  for (cid in clone_ids) {
    cc <- cells_for_clone(cid)
    idx <- match(cc, colnames(prot_mat))
    idx <- idx[!is.na(idx)]
    if (!length(idx)) next
    sub_mat <- prot_mat[, idx, drop = FALSE]
    if (is(sub_mat, "Matrix")) {
      protein_means[cid, ] <- Matrix::rowMeans(sub_mat, na.rm = TRUE)
    } else {
      protein_means[cid, ] <- rowMeans(sub_mat, na.rm = TRUE)
    }
  }
  protein_out <- protein_means
  if (identical(protein_scale, "zscore")) {
    for (j in seq_len(ncol(protein_out))) {
      vals <- protein_means[, j]
      idx <- which(is.finite(vals))
      if (length(idx) == 0) next
      if (length(idx) == 1L) {
        protein_out[idx, j] <- 0
        next
      }
      mu <- mean(vals[idx], na.rm = TRUE)
      sigma <- stats::sd(vals[idx], na.rm = TRUE)
      if (!is.finite(sigma) || sigma == 0) {
        protein_out[idx, j] <- 0
      } else {
        protein_out[idx, j] <- (vals[idx] - mu) / sigma
      }
    }
  }

  gene_cols <- names(gene_targets)
  arm_cols <- as.vector(rbind(paste0("CN_chr", 1:22, "p"), paste0("CN_chr", 1:22, "q")))
  out <- data.frame(
    TAP_ID = rep(tap_id, length(clone_ids)),
    Clone_number = clone_numbers,
    Fraction = clone_fraction,
    Somatic_coding_nonsynonymous_mutations = rep(NA_character_, length(clone_ids)),
    LOH_genes = rep(NA_character_, length(clone_ids)),
    stringsAsFactors = FALSE
  )
  for (nm in gene_cols) out[[nm]] <- NA_real_
  for (nm in arm_cols) out[[nm]] <- NA_real_
  for (nm in protein_cols) out[[nm]] <- NA_real_

  for (i in seq_along(clone_ids)) {
    cid <- clone_ids[i]
    cc <- cells_for_clone(cid)
    out$Somatic_coding_nonsynonymous_mutations[i] <- build_somatic_string(cid)
    out$LOH_genes[i] <- build_loh_string(cid)

    for (cn_col in gene_cols) {
      vec <- gene_cn_by_cell[[cn_col]] %||% NULL
      if (is.null(vec)) next
      idx <- match(cc, names(vec))
      idx <- idx[!is.na(idx)]
      if (!length(idx)) next
      out[[cn_col]][i] <- stats::median(vec[idx], na.rm = TRUE)
    }

    if (cid %in% colnames(arm_cn_by_clone)) {
      for (ac in arm_cols) {
        arm_label <- sub("^CN_", "", ac)
        if (grepl("^chrX", arm_label, ignore.case = TRUE)) next
        if (arm_label %in% rownames(arm_cn_by_clone)) {
          out[[ac]][i] <- arm_cn_by_clone[arm_label, cid]
        }
      }
    }

    if (cid %in% rownames(protein_out)) {
      out[i, protein_cols] <- protein_out[cid, protein_cols, drop = TRUE]
    }
  }

  if (isTRUE(write_csv)) {
    if (is.null(out_path) || is.na(out_path) || !nzchar(out_path)) {
      out_dir <- .ensure_out_dir(out_dir)
      out_path <- file.path(out_dir, paste0(tap_id, "_summary.csv"))
    } else {
      .ensure_out_dir(dirname(out_path))
    }
    utils::write.csv(out, out_path, row.names = FALSE, quote = TRUE)
    attr(out, "out_path") <- out_path
    .vmsg(verbose, "Wrote TAP summary CSV: ", out_path)
  }

  out
}

#' @title Cohort clone feature table
#'
#' @description
#'
#' Build clone feature tables for every `.clones.rds` file in a cohort directory.
#' Writes one CSV per sample and a combined CSV across all samples.
#'
#' @param clones_dir character(1); directory containing `.clones.rds` files.
#' @param out_dir character(1); output directory for clone feature CSVs.
#' @param combined_name character(1); filename for the combined CSV.
#' @param overwrite logical(1); whether to overwrite existing outputs.
#' @param verbose logical(1); whether to emit progress messages.
#' @param ... forwarded to `clone_feature_table()`.
#' @return list with `per_sample_paths`, `combined_path`, and `combined_table`.
#' @examples
#' res_dir <- tempfile("results_")
#' dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
#' invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
#'           file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
#' cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
#'                out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#' cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
#'               out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#' tab <- cohort_clone_feature_table(clones_dir = file.path(res_dir, "05_clones"),
#'                                   verbose = FALSE)
#' head(tab$combined_table)
#' @export
cohort_clone_feature_table <- function(
  clones_dir = file.path(.default_results_dir(), "05_clones"),
  out_dir = file.path(clones_dir, "clone_tables"),
  combined_name = "clone_features_all_samples.csv",
  overwrite = FALSE,
  verbose = TRUE,
  ...
) {
  .validate_character_scalar(clones_dir, "clones_dir")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_scalar(combined_name, "combined_name")
  .validate_logical_scalar(overwrite, "overwrite")
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)

  if (!dir.exists(clones_dir)) {
    stop("clones_dir not found: ", clones_dir, call. = FALSE)
  }
  out_dir <- .ensure_out_dir(out_dir)

  rds_files <- list.files(clones_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rds_files)) {
    .vmsg(verbose, "No RDS files found in ", clones_dir)
  }

  per_sample_paths <- character(0)
  combined_rows <- list()
  for (rds_path in rds_files) {
    sample_id <- .cohort_sample_id(rds_path)
    out_path <- file.path(out_dir, paste0("clone_features_", sample_id, ".csv"))

    if (!overwrite && file.exists(out_path)) {
      .vmsg(verbose, "Skipping existing output: ", out_path)
      per_sample_paths <- c(per_sample_paths, out_path)
      next
    }

    .vmsg(verbose, "Building clone table for ", sample_id)
    clone_res <- readRDS(rds_path)
    df <- clone_feature_table(
      clone_res = clone_res,
      clone_out_dir = clones_dir,
      sample_id = sample_id,
      write_csv = TRUE,
      out_path = out_path,
      verbose = verbose,
      ...
    )
    per_sample_paths <- c(per_sample_paths, out_path)
    if (!is.null(df) && nrow(df)) combined_rows[[length(combined_rows) + 1]] <- df
  }

  combined_table <- if (length(combined_rows)) {
    do.call(rbind, combined_rows)
  } else {
    data.frame()
  }

  combined_path <- file.path(out_dir, combined_name)
  if (nrow(combined_table)) {
    utils::write.csv(combined_table, combined_path, row.names = FALSE, quote = TRUE)
  }

  list(
    per_sample_paths = per_sample_paths,
    combined_path = combined_path,
    combined_table = combined_table
  )
}

.clone_feature_output_cols <- function() {
  gene_cols <- c(
    "CN_TP53", "CN_CRBN", "CN_TNFSRF17", "CN_TRAF3", "CN_MYC",
    "CN_CDKN2C", "CN_RB1", "CN_GPRC5D", "CN_CD38", "CN_RAS"
  )
  arm_cols <- as.vector(rbind(paste0("CN_chr", 1:22, "p"), paste0("CN_chr", 1:22, "q")))
  protein_cols <- c(
    "CD38", "CD117(c-kit)", "CD138(Syndecan-1)", "CD19", "CD200(OX2)",
    "CD22", "CD269(BCMA)", "CD28", "CD3", "CD307e(FcRL5)", "CD33",
    "CD45", "CD47", "CD56(NCAM)", "CD7", "CD81(TAPA-1)", "CD83",
    "GPRC5D_(5026_Custom)", "HLA-DR", "mmIgG", "GPRC5D"
  )
  c("TAP_ID", "Clone", "Fraction", "Mutations", gene_cols, arm_cols, protein_cols)
}
