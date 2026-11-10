# Define somatic variants per sample
# David coffey-- adapted version by ava amidei
# February 24, 2025
# REVISED: June 23, 2025 -- Ratio filter added
# REVISED: November 
## install.packages("scales") 

#' @title Normalize chromosome labels
#'
#' @description
#'
#' Ensure chromosome strings are prefixed with "chr".
#'
#' @param x character vector (any length).
#' @return character vector with "chr" prefix.
#' @examples
#' .normalize_chr(c("1", "chr2", "X"))
#' @export
.normalize_chr <- function(x) {
  if (is.null(x)) stop("x must be provided.", call. = FALSE)
  x <- as.character(x)
  ifelse(grepl("^chr", x, ignore.case = TRUE), x, paste0("chr", x))
}

#' @title Build variant keys from rowData
#'
#' @description
#'
#' Create `chr:pos:ref/alt` keys from available rowData columns.
#'
#' @param sce_obj SingleCellExperiment; rowData should contain CHROM/POS/REF/ALT
#'   or Chr/Start/Ref/Alt, or variant ID columns.
#' @return character vector of variant keys (length = nrow(sce_obj)).
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = matrix(1, 1, 1)),
#'     rowData = S4Vectors::DataFrame(CHROM = "1", POS = 10, REF = "A", ALT = "T")
#'   )
#'   .variant_key_from_rowdata(sce)
#' }
#' @export
.variant_key_from_rowdata <- function(sce_obj) {
  .validate_sce(sce_obj, ".variant_key_from_rowdata")
  rd <- SummarizedExperiment::rowData(sce_obj)
  key <- rep(NA_character_, nrow(rd))

  if (all(c("CHROM", "POS", "REF", "ALT") %in% colnames(rd))) {
    key <- paste0(.normalize_chr(rd$CHROM), ":", rd$POS, ":", rd$REF, "/", rd$ALT)
    return(key)
  }
  if (all(c("Chr", "Start", "Ref", "Alt") %in% colnames(rd))) {
    key <- paste0(.normalize_chr(rd$Chr), ":", rd$Start, ":", rd$Ref, "/", rd$Alt)
    return(key)
  }

  id_vec <- NULL
  if ("variant_id" %in% colnames(rd)) id_vec <- as.character(rd$variant_id)
  if (is.null(id_vec) && "ID" %in% colnames(rd)) id_vec <- as.character(rd$ID)
  if (is.null(id_vec)) id_vec <- rownames(rd)
  if (is.null(id_vec)) return(key)

  key <- ifelse(grepl(":", id_vec) & grepl("/", id_vec), id_vec, NA_character_)

  unders <- grepl("_", id_vec) & is.na(key)
  if (any(unders)) {
    parts <- strsplit(id_vec[unders], "_", fixed = TRUE)
    parsed <- lapply(parts, function(p) {
      if (length(p) < 5) return(NA_character_)
      paste0(.normalize_chr(p[1]), ":", p[2], ":", p[4], "/", p[5])
    })
    key[unders] <- unlist(parsed)
  }
  key
}

#' @title Safely extract a rowData column
#'
#' @description
#'
#' Return a character vector for the first matching column name, or a default.
#'
#' @param sce_obj SingleCellExperiment; object containing rowData.
#' @param candidates character vector; candidate column names.
#' @param default character(1); default value used when missing.
#' @param use_rownames logical(1); use rownames when no column is found.
#' @return character vector (length = nrow(sce_obj)).
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 1, 1)))
#'   .safe_rowdata_vec(sce, c("missing"), default = "NA")
#' }
#' @export
.safe_rowdata_vec <- function(sce_obj, candidates, default = NA_character_, use_rownames = FALSE) {
  .validate_sce(sce_obj, ".safe_rowdata_vec")
  rd <- SummarizedExperiment::rowData(sce_obj)
  n <- nrow(rd)
  col <- .resolve_colname(rd, candidates, error_if_missing = FALSE)
  if (!is.null(col)) {
    v <- rd[[col]]
    if (inherits(v, "DataFrame")) v <- as.data.frame(v)[[1]]
    v <- as.character(v)
    if (length(v) == 1L) v <- rep(v, n)
    if (length(v) == n) return(v)
  }
  if (isTRUE(use_rownames)) {
    rn <- rownames(rd)
    if (length(rn) == n) return(rn)
  }
  rep(default, n)
}

#' @title Derive beta-binomial parameters from an error table
#'
#' @description
#'
#' Map error-model parameters to variant keys, filling missing with defaults.
#'
#' @param error_df data.frame or NULL; must include `variant_key`,
#'   `beta-binomial_a`, `beta-binomial_b`, and `Mean error` columns.
#' @param keys character vector; variant keys to match.
#' @return list with numeric vectors `a` and `b` aligned to `keys`.
#' @examples
#' err <- data.frame(variant_key = "chr1:1:A/T",
#'                   `beta-binomial_a` = 1, `beta-binomial_b` = 10,
#'                   `Mean error` = 0.01,
#'                   check.names = FALSE)
#' .bb_params_from_error(err, c("chr1:1:A/T", "chr1:2:G/C"))
#' @export
.bb_params_from_error <- function(error_df, keys) {
  if (is.null(error_df)) {
    return(list(a = rep(NA_real_, length(keys)), b = rep(NA_real_, length(keys))))
  }
  .validate_data_frame(error_df, "error_df", allow_empty = TRUE)
  .validate_character_vec(keys, "keys", allow_null = TRUE, allow_empty = TRUE)
  error_df$variant_key <- as.character(error_df$variant_key)
  a_vec <- error_df$`beta-binomial_a`
  b_vec <- error_df$`beta-binomial_b`
  mean_err <- error_df$`Mean error`

  strength_default <- median(a_vec + b_vec, na.rm = TRUE)
  if (!is.finite(strength_default) || strength_default <= 0) strength_default <- 20000
  mean_default <- median(mean_err, na.rm = TRUE)
  if (!is.finite(mean_default) || mean_default <= 0) mean_default <- 1e-6

  idx <- match(keys, error_df$variant_key)
  a <- a_vec[idx]
  b <- b_vec[idx]

  missing <- is.na(a) | is.na(b)
  if (any(missing)) {
    err <- mean_err[idx]
    err[!is.finite(err)] <- mean_default
    a[missing] <- err[missing] * strength_default
    b[missing] <- (1 - err[missing]) * strength_default
  }
  list(a = a, b = b)
}

#' @title Beta-binomial upper-tail p-value
#'
#' @description
#'
#' Compute P(X >= k) for a beta-binomial distribution.
#'
#' @param k numeric(1); number of successes.
#' @param n numeric(1); number of trials.
#' @param a numeric(1); beta-binomial alpha parameter.
#' @param b numeric(1); beta-binomial beta parameter.
#' @return numeric(1) p-value.
#' @examples
#' bb_tail_p(3, 10, 1, 20)
#' @export
bb_tail_p <- function(k, n, a, b) {
  .validate_numeric_scalar(k, "k")
  .validate_numeric_scalar(n, "n")
  .validate_numeric_scalar(a, "a")
  .validate_numeric_scalar(b, "b")
  if (!is.finite(a) || !is.finite(b) || n <= 0) return(NA_real_)
  k <- as.integer(k); n <- as.integer(n)
  if (k <= 0) return(1)
  if (k > n) return(0)
  ks <- k:n
  logp <- lchoose(n, ks) + lbeta(ks + a, n - ks + b) - lbeta(a, b)
  m <- max(logp)
  sum(exp(logp - m)) * exp(m)
}

#' @title Vectorized beta-binomial upper-tail p-values
#'
#' @description
#' Vectorized beta-binomial upper-tail p-values
#'
#' @param k_vec numeric vector; successes.
#' @param n_vec numeric vector; trials.
#' @param a_vec numeric vector; alpha parameters.
#' @param b_vec numeric vector; beta parameters.
#' @return numeric vector of p-values.
#' @examples
#' bb_tail_p_vec(c(1, 2), c(10, 10), c(1, 1), c(10, 10))
#' @export
bb_tail_p_vec <- function(k_vec, n_vec, a_vec, b_vec) {
  if (!is.numeric(k_vec) || !is.numeric(n_vec) || !is.numeric(a_vec) || !is.numeric(b_vec)) {
    stop("k_vec/n_vec/a_vec/b_vec must be numeric vectors.", call. = FALSE)
  }
  if (!(length(k_vec) == length(n_vec) && length(n_vec) == length(a_vec) && length(a_vec) == length(b_vec))) {
    stop("k_vec/n_vec/a_vec/b_vec must have equal lengths.", call. = FALSE)
  }
  vapply(seq_along(k_vec), function(i) bb_tail_p(k_vec[i], n_vec[i], a_vec[i], b_vec[i]), numeric(1))
}

#' @title Wilcoxon p-value helper
#'
#' @description
#'
#' Compute a Wilcoxon rank-sum p-value for two numeric vectors.
#'
#' @param x numeric vector; group 1 values.
#' @param y numeric vector; group 2 values.
#' @return numeric(1) p-value (returns 1 when insufficient data).
#' @examples
#' wilcox_p(c(1, 2, 3), c(1, 1, 1))
#' @export
wilcox_p <- function(x, y) {
  if (!is.numeric(x) || !is.numeric(y)) stop("x and y must be numeric.", call. = FALSE)
  x <- as.numeric(x); y <- as.numeric(y)
  if (sum(!is.na(x)) < 2 || sum(!is.na(y)) < 2) return(1)
  out <- try(wilcox.test(x, y, exact = FALSE)$p.value, silent = TRUE)
  if (inherits(out, "try-error") || is.na(out)) 1 else out
}
# ----------------------------
# Panel configuration helpers
# ----------------------------
#' @title Default somatic gene panel
#'
#' @description
#' Default somatic gene panel
#'
#' @return character vector of gene symbols.
#' @examples
#' head(.default_panel(), 3)
#' @export
.default_panel <- function() {
  c(
    "EZH2","IDH1","IDH2","FRG1","FRMPD3","TRAPPC8","UNC13","MAST2","STAT5B","LINC00473",
    "DTX1","PIM1","MYD88","TNFAIP3","KLHL6","ZNF292","DDX3X","KDM6A","PRKD2","UBR5","RIPK1",
    "FAF1","CDKN2C","EVI5","RPL5","FAM69A","NRAS","MAN1A2","FAM46C","FCRL5","SLAMF7","SF3B1",
    "SP140","CRBN","FGFR3","CD38","EGR1","NR3C1","IRF4","LTB","CCND3","PRDM1","IKZF1","BRAF",
    "MYC","PVT1","MTAP","RP11-145E5.5","CDKN2A","CDKN2B-AS1","TRAF2","CCND1","YAP1","TMEM123",
    "RP11-315O6.2","ACAT1","NPAT","ATM","CREBL2","CDKN1B","APOLD1","GPRC5D","RP11-392P7.6",
    "HEBP1","KIAA1467","KRAS","PTPN11","RB1","DIS3","NFKBIA","MAX","TRAF3","RSL1D1","GSPT1",
    "RP11-166B2.1","TNFRSF17","SNX29","CYLD","MAF","TNFSF12","FXR2","TP53","WRAP53","RARA",
    "ACTG1","XBP1","OGT","CUL4B"
  )
}

#' @title Default LOH gene panel
#'
#' @description
#' Default LOH gene panel
#'
#' @return character vector of gene symbols used for LOH labeling.
#' @examples
#' head(.default_loh_panel(), 3)
#' @export
.default_loh_panel <- function() {
  c(
    "TP53","CDKN2A","CDKN2C","RB1","DIS3","CYLD","PRDM1","KDM6A","ATM","CDKN1B",
    "TRAF3","NFKBIA","MAX",
    "FAM46C","TNFAIP3","EZH2","DDX3X","EGR1",
    "CD38","SLAMF7","TNFRSF17","GPRC5D",
    "CRBN","IKZF1"
  )
}

#' @title Clean panel gene symbols
#'
#' @description
#'
#' Uppercase, trim, drop empty values, and remove duplicates.
#'
#' @param x atomic vector (any length) or NULL; gene symbols.
#' @return character vector of cleaned gene symbols.
#' @examples
#' .clean_panel_genes(c(" TP53 ", "tp53", NA, ""))
#' @export
.clean_panel_genes <- function(x) {
  if (is.null(x)) return(NULL)
  if (!is.atomic(x)) stop("panel genes must be an atomic vector.", call. = FALSE)
  x <- toupper(trimws(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  unique(x)
}

#' @title Load panel configuration from CSV
#'
#' @description
#'
#' Read panel and LOH panel definitions from a CSV file.
#'
#' @param path character(1); path to a CSV file.
#' @return list with elements `panel` and `loh_panel` (character vectors).
#' @examples
#' cfg <- tempfile(fileext = ".csv")
#' write.csv(data.frame(PANEL = c("TP53"), LOH_PANEL = c("TP53")), cfg, row.names = FALSE)
#' .load_panel_config(cfg)
#' @export
.load_panel_config <- function(path) {
  if (is.null(path) || !nzchar(path)) return(NULL)
  .validate_character_scalar(path, "panel_config_path")
  if (!file.exists(path)) stop("panel_config_path not found: ", path)
  df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(df)) stop("panel_config_path is empty.")

  panel_vec <- NULL
  loh_vec <- NULL

  if (all(c("PANEL", "LOH_PANEL") %in% colnames(df))) {
    panel_vec <- df[["PANEL"]]
    loh_vec <- df[["LOH_PANEL"]]
  } else {
    gene_col <- .resolve_colname(df, c("gene", "symbol", "Gene", "GeneSymbol"), error_if_missing = FALSE)
    panel_col <- .resolve_colname(df, c("panel", "set", "group", "Panel", "panel_type"), error_if_missing = FALSE)
    if (is.null(gene_col) || is.null(panel_col)) {
      stop("panel_config_path must have columns PANEL/LOH_PANEL or gene + panel.")
    }
    genes <- df[[gene_col]]
    panels <- tolower(trimws(as.character(df[[panel_col]])))
    panel_vec <- genes[panels %in% c("panel", "somatic", "main", "default")]
    loh_vec <- genes[panels %in% c("loh", "loh_panel", "loss")]
    if (!length(panel_vec) && length(genes)) {
      panel_vec <- genes
    }
  }

  list(
    panel = .clean_panel_genes(panel_vec),
    loh_panel = .clean_panel_genes(loh_vec)
  )
}

#' @title Resolve panel and LOH panel definitions
#'
#' @description
#'
#' Combine explicit inputs with a panel config file or defaults.
#'
#' @param panel character vector or NULL; panel gene symbols.
#' @param loh_panel character vector or NULL; LOH panel gene symbols.
#' @param panel_config_path character(1) or NULL; path to config CSV.
#' @return list with `panel` and `loh_panel` character vectors.
#' @examples
#' .resolve_panels(panel = c("TP53"), loh_panel = c("TP53"))
#' @export
.resolve_panels <- function(panel = NULL, loh_panel = NULL, panel_config_path = NULL) {
  if (!is.null(panel)) .validate_character_vec(panel, "panel", allow_empty = TRUE)
  if (!is.null(loh_panel)) .validate_character_vec(loh_panel, "loh_panel", allow_empty = TRUE)
  panel_use <- panel
  loh_use <- loh_panel

  if (!is.null(panel_config_path) && nzchar(panel_config_path)) {
    cfg <- .load_panel_config(panel_config_path)
    if (!is.null(cfg$panel)) panel_use <- cfg$panel
    if (!is.null(cfg$loh_panel)) loh_use <- cfg$loh_panel
  }

  if (is.null(panel_use)) {
    if (!is.null(panel_config_path) && nzchar(panel_config_path)) {
      stop("panel_config_path did not provide PANEL genes and no panel argument supplied.")
    }
    panel_use <- .default_panel()
  }
  if (is.null(loh_use)) {
    if (!is.null(panel_config_path) && nzchar(panel_config_path)) {
      warning("panel_config_path did not provide LOH genes; LOH labeling will be disabled.", call. = FALSE)
      loh_use <- character(0)
    } else {
      loh_use <- .default_loh_panel()
    }
  }

  list(
    panel = .clean_panel_genes(panel_use),
    loh_panel = .clean_panel_genes(loh_use)
  )
}

#' @title Test LOH panel membership
#'
#' @description
#' Test LOH panel membership
#'
#' @param sym_str character(1); gene symbol string (may contain delimiters).
#' @param loh_panel character vector; LOH panel gene symbols.
#' @return logical(1) indicating whether any symbol is in the LOH panel.
#' @examples
#' .in_loh_panel("TP53", c("TP53", "RB1"))
#' @export
.in_loh_panel <- function(sym_str, loh_panel) {
  if (is.null(loh_panel) || !length(loh_panel)) return(FALSE)
  if (is.na(sym_str) || sym_str == "") return(FALSE)
  syms <- toupper(trimws(unlist(strsplit(sym_str, "[;,]"))))
  any(syms %in% loh_panel)
}

#' @title Get first LOH panel gene in a string
#'
#' @description
#' Get first LOH panel gene in a string
#'
#' @param sym_str character(1); gene symbol string (may contain delimiters).
#' @param loh_panel character vector; LOH panel gene symbols.
#' @return character(1) first matching gene or NA.
#' @examples
#' .first_loh_gene("TP53;RB1", c("RB1", "TP53"))
#' @export
.first_loh_gene <- function(sym_str, loh_panel) {
  if (!is.null(loh_panel)) .validate_character_vec(loh_panel, "loh_panel", allow_empty = TRUE)
  if (is.null(loh_panel) || !length(loh_panel)) return(NA_character_)
  if (is.na(sym_str) || sym_str == "") return(NA_character_)
  syms <- toupper(trimws(unlist(strsplit(sym_str, "[;,]"))))
  hit <- syms[syms %in% loh_panel]
  if (length(hit)) hit[1] else NA_character_
}

.first_gene <- function(sym_str) {
  if (is.na(sym_str) || sym_str == "") return(NA_character_)
  syms <- trimws(unlist(strsplit(sym_str, "[;,]")))
  syms <- syms[nzchar(syms)]
  if (!length(syms)) return(NA_character_)
  syms[1]
}

#' @title Test panel membership
#'
#' @description
#' Test panel membership
#'
#' @param sym_str character(1); gene symbol string (may contain delimiters).
#' @param panel character vector; panel gene symbols.
#' @return logical(1) indicating whether any symbol is in the panel.
#' @examples
#' .in_panel("TP53", c("TP53", "RB1"))
#' @export
.in_panel <- function(sym_str, panel) {
  if (!is.null(panel)) .validate_character_vec(panel, "panel", allow_empty = TRUE)
  if (is.null(panel) || !length(panel)) return(FALSE)
  if (is.na(sym_str) || sym_str == "") return(FALSE)
  syms <- toupper(trimws(unlist(strsplit(sym_str, "[;,]"))))
  any(syms %in% panel)
}

#' @title Get first panel gene in a string
#'
#' @description
#' Get first panel gene in a string
#'
#' @param sym_str character(1); gene symbol string (may contain delimiters).
#' @param panel character vector; panel gene symbols.
#' @return character(1) first matching gene or NA.
#' @examples
#' .first_panel_gene("TP53;RB1", c("RB1", "TP53"))
#' @export
.first_panel_gene <- function(sym_str, panel) {
  if (!is.null(panel)) .validate_character_vec(panel, "panel", allow_empty = TRUE)
  if (is.null(panel) || !length(panel)) return(NA_character_)
  if (is.na(sym_str) || sym_str == "") return(NA_character_)
  syms <- toupper(trimws(unlist(strsplit(sym_str, "[;,]"))))
  hit <- syms[syms %in% panel]
  if (length(hit)) hit[1] else NA_character_
}

#' @title Proportion with one-cell pseudocount
#'
#' @description
#'
#' Compute mutation proportion with a one-cell pseudocount when the count is zero.
#'
#' @param ngt_group_mat matrix-like; NGT values for a group of cells.
#' @return numeric vector of proportions (length = nrow(ngt_group_mat)).
#' @examples
#' prop_with_one_cell(matrix(c(0, 1, 2, NA), nrow = 2))
#' @export
prop_with_one_cell <- function(ngt_group_mat) {
  .validate_matrixlike(ngt_group_mat, "ngt_group_mat", allow_empty = TRUE)
  X <- as.matrix(ngt_group_mat)            # force base matrix
  if (ncol(X) == 0) return(rep(0, nrow(X)))# no cells in group -> 0 proportion
  suppressWarnings(storage.mode(X) <- "numeric")
  is_mut <- (X == 1) | (X == 2)            # avoid `%in%` -> no match()
  n_mut  <- rowSums(is_mut, na.rm = TRUE)
  n_tot  <- rowSums(!is.na(X), na.rm = TRUE)
  n_mut_adj <- ifelse(n_mut == 0 & n_tot > 0, 1, n_mut)
  ifelse(n_tot > 0, n_mut_adj / n_tot, 0)
}

#' @title Classify somatic variants and collect metrics
#'
#' @description
#'
#' Compare tumor vs reference cells within each sample to label variants and
#' compute per-variant metrics used for enrichment plotting.
#'
#' @param sce SingleCellExperiment; must contain assays `VAF`, `DP`, `GQ`, `NGT`
#'   (case-insensitive via `*_assay` args) and colData columns for sample IDs and
#'   cell classification ("tumor"/"reference").
#' @param sample_col character vector; candidate colData column names for sample IDs.
#' @param class_col character vector; candidate colData column names for cell class.
#' @param vaf_assay character vector; candidate assay names for VAF.
#' @param dp_assay character vector; candidate assay names for DP.
#' @param gq_assay character vector; candidate assay names for GQ.
#' @param ngt_assay character vector; candidate assay names for NGT.
#' @param dp.threshold numeric(1); default DP threshold.
#' @param gq.threshold numeric(1); default GQ threshold.
#' @param vaf.threshold numeric(1); default VAF threshold.
#' @param malignant.prop.threshold numeric(1); minimum tumor mutation proportion.
#' @param non.malignant.prop.threshold numeric(1); maximum reference mutation proportion.
#' @param somatic_ratio_threshold numeric(1); tumor/reference proportion ratio cutoff.
#' @param diff.threshold numeric(1); minimum tumor-minus-reference proportion.
#' @param min_mut_cells_tumor integer(1); minimum mutated tumor cells required for somatic calls.
#' @param min_mut_cells_ref integer(1); minimum heterozygous reference cells required for LOH calls.
#' @param dp.tumor.min numeric(1) or NULL; tumor DP threshold override.
#' @param dp.ref.min numeric(1) or NULL; reference DP threshold override.
#' @param n_min_per_group integer(1); minimum cells per group for powered tests.
#' @param q_main numeric(1); significance cutoff for powered tests (applied to
#'   the selected `statistic`).
#' @param q_relaxed numeric(1); significance cutoff for underpowered tests
#'   (applied to the selected `statistic`).
#' @param pvalue_method character(1); p-value test to use ("wilcox" or "fisher").
#'   When `"fisher"`, the test uses all tumor/reference cells with observed
#'   genotype calls for each variant, excluding missing/unknown NGT calls but
#'   ignoring DP/GQ thresholds. DP/GQ thresholds still apply to somatic gating.
#' @param statistic character(1); significance metric for somatic gating:
#'   `"q"` (default, uses `p_adj`) or `"p"` (uses raw `p_value`).
#' @param germline_barrier numeric(1); half-width of the germline band around
#'   the Y = X line (default 0.05). Variants with reference proportion below
#'   tumor proportion minus this value are somatic candidates; those above
#'   tumor proportion plus this value are LOH candidates.
#' @param bb_error_df data.frame or NULL; beta-binomial error model table with
#'   columns `variant_key`, `beta-binomial_a`, `beta-binomial_b`, and `Mean error`.
#'   If NULL, the beta-binomial filter is disabled.
#' @param bb_q_cutoff numeric(1); FDR cutoff for beta-binomial error filter.
#' @param het_vaf_threshold numeric(1) in [0, 1]; VAF (as a fraction) at or above
#'   which a tumor cell counts as het-like in the descriptive `CellsAtHetVAF` and
#'   `AltConcentration` columns. Not used for calling.
#' @param panel character vector or NULL; optional gene list to restrict calls.
#' @param restrict_to_panel logical(1); if TRUE, restrict analysis to `panel` genes.
#' @param loh_panel character vector or NULL; ignored (kept for backwards compatibility).
#' @param panel_config_path character(1) or NULL; ignored (no external panels used).
#' @param amp_artifact_filter logical(1); when TRUE, demote somatic calls in
#'   amplified regions with low high-VAF support.
#' @param amp_artifact_cn_threshold numeric(1); amplified-region threshold on
#'   tumor median copy number at the variant-overlap CNV bin.
#' @param amp_artifact_vaf_threshold numeric(1); high-VAF threshold used to
#'   count supporting cells (supports both 0-1 and 0-100 VAF scales).
#' @param amp_artifact_min_cells integer(1); minimum number of cells with
#'   VAF >= `amp_artifact_vaf_threshold` required to retain somatic status in
#'   amplified regions.
#' @param artifact_gene_filter logical(1); when TRUE, demote weak somatic calls
#'   in genes with more than `noise_gene_threshold` near-threshold noise variants.
#' @param noise_prop_ratio_min numeric(1); minimum tumor/reference proportion
#'   ratio for a failed variant to count toward gene-level noise burden.
#' @param noise_p_value_max numeric(1); maximum p-value for a failed variant to
#'   count toward gene-level noise burden.
#' @param noise_min_mut_cells_tumor integer(1); minimum tumor mutated cells for
#'   a failed variant to count toward gene-level noise burden.
#' @param noise_min_tumor_dp numeric(1); minimum tumor mean DP for a failed
#'   variant to count toward gene-level noise burden.
#' @param noise_min_ref_dp numeric(1); minimum reference mean DP for a failed
#'   variant to count toward gene-level noise burden.
#' @param noise_gene_threshold integer(1); genes with more than this many noise
#'   variants are marked artifact-prone.
#' @param strong_somatic_min_mut_cells_tumor integer(1); tumor mutated cell count
#'   sufficient to preserve a somatic call in an artifact-prone gene.
#' @param strong_somatic_p_value_max numeric(1); p-value sufficient to preserve a
#'   somatic call in an artifact-prone gene.
#' @param strong_somatic_prop_ratio_min numeric(1); tumor/reference ratio
#'   sufficient to preserve a somatic call in an artifact-prone gene.
#' @param exclude_intronic logical(1); drop variants labeled intronic.
#' @param exclude_synonymous logical(1); drop synonymous variants (default TRUE).
#' @param protein_coding_only logical(1); keep only exonic/splicing variants (default TRUE).
#' @param annotation_action character(1); what to do with variants that fail
#'   `exclude_intronic`, `protein_coding_only` or `exclude_synonymous`. `"label"`
#'   (default) keeps them in the output, with the reason in `anno_filter_reason`, but
#'   excludes them from multiple-testing correction and from somatic and LOH calls;
#'   `"filter"` removes them before testing; `"call"` treats them like any other variant.
#' @param store_plot_df_in_metadata logical(1); store `plot.df` in `sce` metadata
#'   (default TRUE). Set FALSE to reduce memory use.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce` (updated with `rowData$variant_type` and
#'   `metadata$variant_type_matrix`), `variant.type.mat` (character matrix:
#'   variants x samples), and `plot.df` (data.frame of per-variant metrics).
#' @details Uses rowData columns such as `Gene.refGene`, `Func.refGene`,
#'   `ExonicFunc.refGene`, and `AAChange.refGene` when present for filtering and
#'   labeling. By default, synonymous variants are excluded and only
#'   exonic/splicing variants are retained (`exclude_synonymous = TRUE`,
#'   `protein_coding_only = TRUE`). LOH labels are assigned for variants with
#'   LFC <= -3 and at least `min_mut_cells_ref` heterozygous reference cells
#'   (no external panels required). When CNV copy-number data are available,
#'   LOH labels are suffixed as `LOH_DEL:` (CN < 1.8) or `LOH_CN:` (CN 1.8-2.5);
#'   otherwise labels remain `LOH:`.
#'   When `amp_artifact_filter = TRUE`, somatic calls in amplified regions
#'   (`tumor CN > amp_artifact_cn_threshold`) are demoted to germline when
#'   fewer than `amp_artifact_min_cells` cells in the sample meet
#'   `VAF >= amp_artifact_vaf_threshold`.
#'   If `restrict_to_panel = TRUE`, only variants matching `panel` genes are analyzed.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   vaf <- matrix(c(50, 50, 0, 0, 10, 10, 0, 0), nrow = 2, byrow = TRUE)
#'   dp <- matrix(20, nrow = 2, ncol = 4)
#'   gq <- matrix(40, nrow = 2, ncol = 4)
#'   ngt <- matrix(c(1, 1, 0, 0, 0, 0, 0, 0), nrow = 2, byrow = TRUE)
#'   coldata <- S4Vectors::DataFrame(
#'     sample = rep("S1", 4),
#'     cell_classification = c("tumor", "tumor", "reference", "reference")
#'   )
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
#'     rowData = S4Vectors::DataFrame(Gene.refGene = c("TP53", "KRAS")),
#'     colData = coldata
#'   )
#'   classify_variants_and_collect(
#'     sce,
#'     n_min_per_group = 1,
#'     dp.threshold = 0, gq.threshold = 0, vaf.threshold = 0,
#'     malignant.prop.threshold = 0, non.malignant.prop.threshold = 1,
#'     somatic_ratio_threshold = 1, diff.threshold = 0,
#'     dp.tumor.min = 0, dp.ref.min = 0
#'   )
#' }
#' @export
classify_variants_and_collect <- function(
  sce,
  sample_col                    = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col                     = c("cell_classification", "final_label", "cell_classification2", "tumor_call"),
  vaf_assay                     = c("VAF", "vaf"),
  dp_assay                      = c("DP", "dp"),
  gq_assay                      = c("GQ", "gq"),
  ngt_assay                     = c("NGT", "ngt"),
  # thresholds (originals)
  dp.threshold                  = 0,
  gq.threshold                  = 0,
  vaf.threshold                 = 0,
  malignant.prop.threshold      = 0.01,
  non.malignant.prop.threshold  = 0.30,
  somatic_ratio_threshold       = 3,
  diff.threshold                = 0.01,
  min_mut_cells_tumor           = 5,
  min_mut_cells_ref             = 5,
  # NEW: separate DP thresholds for both groups
  dp.tumor.min                  = NULL,
  dp.ref.min                    = NULL,
  # NEW: stats power & FDR controls
  n_min_per_group               = 10,
  q_main                        = 0.05,
  q_relaxed                     = 0.10,
  pvalue_method                 = "wilcox",
  statistic                     = "q",
  germline_barrier              = 0.05,
  # NEW: beta-binomial background error filter
  bb_error_df                   = NULL,
  bb_q_cutoff                   = 0.01,
  # Read-level diagnostics reported alongside each variant. These are descriptive only --
  # see the note on read pooling above bb_pass below for why they must not be used as a
  # calling rule.
  het_vaf_threshold             = 0.20,
  # NEW: panel configuration
  panel                         = NULL,
  restrict_to_panel             = FALSE,
  loh_panel                     = NULL,
  panel_config_path             = NULL,
  amp_artifact_filter           = TRUE,
  amp_artifact_cn_threshold     = 3,
  amp_artifact_vaf_threshold    = 20,
  amp_artifact_min_cells        = 5,
  artifact_gene_filter          = TRUE,
  noise_prop_ratio_min          = 2,
  noise_p_value_max             = 0.20,
  noise_min_mut_cells_tumor     = 2,
  noise_min_tumor_dp            = 40,
  noise_min_ref_dp              = 30,
  noise_gene_threshold          = 3,
  strong_somatic_min_mut_cells_tumor = 8,
  strong_somatic_p_value_max    = 0.01,
  strong_somatic_prop_ratio_min = 8,
  exclude_intronic              = FALSE,
  exclude_synonymous            = TRUE,
  protein_coding_only           = TRUE,
  # What the three switches above DO to a variant that fails them:
  #   "label"  -- (DEFAULT) keep it, record why it failed in rowData, compute all its
  #               statistics, but still do not call it somatic. Call-identical to "filter";
  #               the difference is that the rejected variants remain visible and
  #               inspectable instead of disappearing.
  #   "filter" -- remove it from the SCE before any statistic is computed (the historical
  #               behaviour). The variant vanishes: absent from plot.df and from the
  #               returned object, so afterwards there is no way to tell it was ever there.
  #   "call"   -- keep it and allow it to be called.
  #
  # Why "label" is the default. Measured on TAP-0117, "filter" discards ~85% of the
  # variants Mission Bio genotyped, including intronic variants in panel genes that bulk
  # calls. Bulk applies no equivalent filter, so under "filter" every such variant is an
  # automatic false negative that leaves no trace. Verified on TAP-0012 rebuilt from its
  # h5: "filter" and "label" make the identical 3 calls, so switching the default changes
  # no result -- it only stops the loss being silent. The cost is memory and output size,
  # since ~2.25x as many variants are carried through.
  #
  # "call" is NOT the default. It recovers two genuine XBP1 intronic variants in TAP-0012
  # (p ~ 1e-12, zero shuffled-label false positives), but that is one sample; it needs the
  # cohort-wide shuffled-label control before being promoted.
  annotation_action             = c("label", "filter", "call"),
  store_plot_df_in_metadata     = TRUE,
  verbose                       = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "SummarizedExperiment", "S4Vectors"), attach = TRUE)

  .validate_sce(sce, "classify_variants_and_collect")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_vec(class_col, "class_col")
  .validate_character_vec(vaf_assay, "vaf_assay")
  .validate_character_vec(dp_assay, "dp_assay")
  .validate_character_vec(gq_assay, "gq_assay")
  .validate_character_vec(ngt_assay, "ngt_assay")
  .validate_numeric_scalar(dp.threshold, "dp.threshold", min = 0)
  .validate_numeric_scalar(gq.threshold, "gq.threshold", min = 0)
  .validate_numeric_scalar(vaf.threshold, "vaf.threshold", min = 0)
  .validate_numeric_scalar(malignant.prop.threshold, "malignant.prop.threshold", min = 0, max = 1)
  .validate_numeric_scalar(non.malignant.prop.threshold, "non.malignant.prop.threshold", min = 0, max = 1)
  .validate_numeric_scalar(somatic_ratio_threshold, "somatic_ratio_threshold", min = 0)
  .validate_numeric_scalar(diff.threshold, "diff.threshold", min = 0)
  .validate_integer_scalar(min_mut_cells_tumor, "min_mut_cells_tumor", min = 0)
  .validate_integer_scalar(min_mut_cells_ref, "min_mut_cells_ref", min = 0)
  .validate_integer_scalar(n_min_per_group, "n_min_per_group", min = 0)
  .validate_numeric_scalar(q_main, "q_main", min = 0, max = 1)
  .validate_numeric_scalar(q_relaxed, "q_relaxed", min = 0, max = 1)
  .validate_character_scalar(pvalue_method, "pvalue_method")
  .validate_character_scalar(statistic, "statistic")
  .validate_numeric_scalar(germline_barrier, "germline_barrier", min = 0, max = 1)
  if (!is.null(bb_error_df)) .validate_data_frame(bb_error_df, "bb_error_df", allow_empty = TRUE)
  .validate_numeric_scalar(bb_q_cutoff, "bb_q_cutoff", min = 0, max = 1)
  if (!is.null(panel)) .validate_character_vec(panel, "panel", allow_empty = TRUE)
  .validate_logical_scalar(restrict_to_panel, "restrict_to_panel")
  if (!is.null(loh_panel)) .validate_character_vec(loh_panel, "loh_panel", allow_empty = TRUE)
  if (!is.null(panel_config_path)) .validate_character_scalar(panel_config_path, "panel_config_path")
  .validate_logical_scalar(amp_artifact_filter, "amp_artifact_filter")
  .validate_numeric_scalar(amp_artifact_cn_threshold, "amp_artifact_cn_threshold", min = 0)
  .validate_numeric_scalar(amp_artifact_vaf_threshold, "amp_artifact_vaf_threshold", min = 0)
  .validate_integer_scalar(amp_artifact_min_cells, "amp_artifact_min_cells", min = 0)
  .validate_logical_scalar(artifact_gene_filter, "artifact_gene_filter")
  .validate_numeric_scalar(noise_prop_ratio_min, "noise_prop_ratio_min", min = 0)
  .validate_numeric_scalar(noise_p_value_max, "noise_p_value_max", min = 0, max = 1)
  .validate_integer_scalar(noise_min_mut_cells_tumor, "noise_min_mut_cells_tumor", min = 0)
  .validate_numeric_scalar(noise_min_tumor_dp, "noise_min_tumor_dp", min = 0)
  .validate_numeric_scalar(noise_min_ref_dp, "noise_min_ref_dp", min = 0)
  .validate_integer_scalar(noise_gene_threshold, "noise_gene_threshold", min = 0)
  .validate_integer_scalar(strong_somatic_min_mut_cells_tumor, "strong_somatic_min_mut_cells_tumor", min = 0)
  .validate_numeric_scalar(strong_somatic_p_value_max, "strong_somatic_p_value_max", min = 0, max = 1)
  .validate_numeric_scalar(strong_somatic_prop_ratio_min, "strong_somatic_prop_ratio_min", min = 0)
  .validate_logical_scalar(exclude_intronic, "exclude_intronic")
  .validate_logical_scalar(exclude_synonymous, "exclude_synonymous")
  .validate_logical_scalar(protein_coding_only, "protein_coding_only")
  .validate_logical_scalar(store_plot_df_in_metadata, "store_plot_df_in_metadata")
  .validate_logical_scalar(verbose, "verbose")
  pvalue_method <- match.arg(pvalue_method, choices = c("wilcox", "fisher"))
  statistic <- match.arg(tolower(statistic), choices = c("q", "p"))
  .validate_numeric_scalar(het_vaf_threshold, "het_vaf_threshold", min = 0, max = 1)
  # choices must be listed in the same order as the formal default, or match.arg() rejects
  # the unmodified default vector with "'arg' must be of length 1"
  annotation_action <- match.arg(tolower(annotation_action),
                                choices = c("label", "filter", "call"))
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Classifying variants and collecting metrics...")

  is_pathogenic_clinsig <- function(x) {
    x <- trimws(as.character(x))
    x[is.na(x)] <- ""
    x <- gsub("[[:space:]]+", "_", tolower(x))
    vapply(
      x,
      function(value) {
        if (!nzchar(value) || value == ".") return(FALSE)
        tokens <- unlist(strsplit(value, "[|/;,]"))
        tokens <- trimws(tokens)
        any(tokens %in% c("pathogenic", "likely_pathogenic"))
      },
      logical(1)
    )
  }

  likely_chip_min_depth <- 10
  likely_chip_min_high_vaf_cells <- 10L
  likely_chip_vaf_threshold_pct <- 25

  sample_col <- .resolve_colname(SummarizedExperiment::colData(sce), sample_col)
  class_col  <- .resolve_colname(SummarizedExperiment::colData(sce), class_col)
  vaf_assay  <- .resolve_assay_name(sce, vaf_assay)
  dp_assay   <- .resolve_assay_name(sce, dp_assay)
  gq_assay   <- .resolve_assay_name(sce, gq_assay)
  ngt_assay  <- .resolve_assay_name(sce, ngt_assay)

  if (is.null(dp.tumor.min)) dp.tumor.min <- dp.threshold
  if (is.null(dp.ref.min))   dp.ref.min   <- dp.threshold

  # Save the FULL (unfiltered) NGT matrix so the regression can be fit on all
  # variants (including intronic/synonymous) to capture the germline baseline.
  ngt_full <- as.matrix(SummarizedExperiment::assay(sce, ngt_assay))

  if (isTRUE(exclude_intronic) || isTRUE(exclude_synonymous) || isTRUE(protein_coding_only)) {
    func_vec <- .safe_rowdata_vec(sce, c("Func.refGene", "Func.refGene_annovar", "Func", "region"))
    exonic_vec <- .safe_rowdata_vec(sce, c("ExonicFunc.refGene", "ExonicFunc.refGene_annovar", "ExonicFunc"))
    is_exonic_vec <- .safe_rowdata_vec(sce, c("is_exonic"))
    aa_vec <- .safe_rowdata_vec(sce, c("aa_change", "aa_short", "AAChange.refGene", "AAChange.refGene_annovar", "AAChange"))
    basic_is_exonic <- tolower(is_exonic_vec) %in% c("true", "t", "1")
    basic_has_aa <- !is.na(aa_vec) & nzchar(aa_vec)
    keep <- rep(TRUE, nrow(sce))

    if (isTRUE(exclude_intronic)) {
      if (!any(!is.na(func_vec) & func_vec != "")) {
        warning("exclude_intronic=TRUE but no functional annotation column found; skipping intronic filter.", call. = FALSE)
      } else {
        keep <- keep & !grepl("intronic|intron", tolower(func_vec))
      }
    }

    if (isTRUE(protein_coding_only)) {
      if (any(!is.na(func_vec) & func_vec != "")) {
        keep <- keep & grepl("exonic|splicing|coding", tolower(func_vec))
      } else if (any(!is.na(exonic_vec) & exonic_vec != "")) {
        keep <- keep & !is.na(exonic_vec) & exonic_vec != ""
      } else if (any(!is.na(is_exonic_vec) & is_exonic_vec != "")) {
        keep <- keep & basic_is_exonic
      } else {
        warning("protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.", call. = FALSE)
      }
    }

    if (isTRUE(exclude_synonymous)) {
      if (!any(!is.na(exonic_vec) & exonic_vec != "")) {
        if (any(!is.na(is_exonic_vec) & is_exonic_vec != "") || any(basic_has_aa)) {
          warning(
            "exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter to avoid dropping all coding variants.",
            call. = FALSE
          )
        } else {
          warning("exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.", call. = FALSE)
        }
      } else {
        exonic_lower <- tolower(exonic_vec)
        is_synonymous <- !is.na(exonic_lower) & grepl("\\bsynonymous\\b", exonic_lower)
        is_non_synonymous <- !is.na(exonic_lower) & grepl("\\bnon\\s*-?\\s*synonymous\\b", exonic_lower)
        keep <- keep & (!is_synonymous | is_non_synonymous)
      }
    }

    # Record the verdict and its reason on every variant BEFORE anything is removed, so
    # that under annotation_action != "filter" the loss is inspectable rather than silent.
    anno_reason <- rep(NA_character_, nrow(sce))
    if (isTRUE(exclude_intronic)) {
      hit <- grepl("intronic|intron", tolower(func_vec))
      anno_reason[hit] <- paste0(ifelse(is.na(anno_reason[hit]), "", paste0(anno_reason[hit], ";")),
                                 "intronic")
    }
    if (isTRUE(protein_coding_only)) {
      hit <- !grepl("exonic|splicing|coding", tolower(func_vec))
      anno_reason[hit] <- paste0(ifelse(is.na(anno_reason[hit]), "", paste0(anno_reason[hit], ";")),
                                 "not_protein_coding")
    }
    if (isTRUE(exclude_synonymous) && any(!is.na(exonic_vec) & exonic_vec != "")) {
      el <- tolower(exonic_vec)
      hit <- !is.na(el) & grepl("\\bsynonymous\\b", el) & !grepl("\\bnon\\s*-?\\s*synonymous\\b", el)
      anno_reason[hit] <- paste0(ifelse(is.na(anno_reason[hit]), "", paste0(anno_reason[hit], ";")),
                                 "synonymous")
    }
    SummarizedExperiment::rowData(sce)$anno_filter_pass <- keep
    SummarizedExperiment::rowData(sce)$anno_filter_reason <- anno_reason
    SummarizedExperiment::rowData(sce)$anno_func <- func_vec
    SummarizedExperiment::rowData(sce)$anno_exonic_func <- exonic_vec

    if (!any(keep) && identical(annotation_action, "filter")) {
      warning("Variant filtering removed all variants; returning empty results.", call. = FALSE)
      sce <- sce[keep, , drop = FALSE]
      samples <- unique(na.omit(as.character(SummarizedExperiment::colData(sce)[[sample_col]])))
      variant.type.mat <- matrix("germline", nrow = 0, ncol = length(samples),
                                 dimnames = list(character(0), samples))
      SummarizedExperiment::rowData(sce)$variant_type <- character(0)
      S4Vectors::metadata(sce)$variant_type_matrix <- variant.type.mat
      return(list(sce = sce, variant.type.mat = variant.type.mat, plot.df = data.frame()))
    }

    if (identical(annotation_action, "filter")) {
      if (sum(!keep) > 0) {
        .vmsg(verbose, sprintf("Filtered %d variants; %d retained.", sum(!keep), sum(keep)))
      }
      sce <- sce[keep, , drop = FALSE]
    } else {
      # Keep the failures. The panel subsetting a few lines below still bounds peak RAM,
      # so the working set grows only to the on-panel variants rather than to everything.
      .vmsg(verbose, sprintf(
        "annotation_action='%s': keeping %d annotation-failing variants alongside %d passing (nothing removed).",
        annotation_action, sum(!keep), sum(keep)))
    }
  }

  classes_all <- tolower(as.character(SummarizedExperiment::colData(sce)[[class_col]]))
  SummarizedExperiment::colData(sce)[[class_col]] <- classes_all

  if (!is.null(loh_panel) || (!is.null(panel_config_path) && nzchar(panel_config_path))) {
    .vmsg(verbose, "LOH panel inputs ignored; LOH calling uses all genes.")
  }

  # ---- precompute per-variant gene label ----
  gene_vec <- .safe_rowdata_vec(sce, c("Gene.refGene", "Gene.refGene_annovar", "Gene", "gene", "gene_name"))
  gene_on_panel_all <- rep(TRUE, nrow(sce))
  if (isTRUE(restrict_to_panel)) {
    panel_use <- panel
    if (is.null(panel_use) || !length(panel_use)) {
      panel_use <- .default_panel()
      .vmsg(verbose, "restrict_to_panel=TRUE and panel is NULL/empty; using default panel.")
    }
    panel_use <- .clean_panel_genes(panel_use)
    gene_on_panel_all <- vapply(gene_vec, .in_panel, logical(1), panel = panel_use)
    if (!any(gene_on_panel_all)) {
      warning("No variants matched the provided panel; no Somatic/LOH calls will be assigned.", call. = FALSE)
    } else if (sum(!gene_on_panel_all) > 0) {
      .vmsg(verbose, sprintf("Panel restriction: %d variants eligible for Somatic/LOH calls (of %d total).",
                             sum(gene_on_panel_all), length(gene_on_panel_all)))
    }
  }

  # Subset rows to on-panel variants for the matrix steps.
  #
  # NOTE ON WHAT IS NOT RETURNED: off-panel variants are dropped here and are NOT put back,
  # so the returned object holds only the on-panel set. That is deliberate and long-standing
  # behaviour. A restore was implemented and then reverted: it is structurally sound (row
  # counts, variant.type.mat alignment and rownames all verified on a fresh h5 run) but it
  # grows the returned object roughly six- to sevenfold -- TAP-0463 30k -> 191k rows,
  # TAP-0117 40k -> 273k -- which inflates every saved .sce.rda and every downstream step
  # for variants that restrict_to_panel = TRUE makes ineligible for a call anyway.
  # If you ever want the full set back, the variants are recoverable from the h5.
  if (isTRUE(restrict_to_panel) && !all(gene_on_panel_all)) {
    sce <- sce[gene_on_panel_all, , drop = FALSE]
    gene_vec <- gene_vec[gene_on_panel_all]
    gene_on_panel_all <- rep(TRUE, nrow(sce))
    gc(verbose = FALSE)
  }

  # The annotation restriction, as a gate rather than a deletion. Under "filter" every
  # surviving variant passed by construction, so this is all TRUE and nothing changes.
  annotation_gate <- rep(TRUE, nrow(sce))
  if (identical(annotation_action, "label")) {
    ap <- SummarizedExperiment::rowData(sce)$anno_filter_pass
    if (!is.null(ap)) annotation_gate <- as.logical(ap)
    annotation_gate[is.na(annotation_gate)] <- TRUE
  }

  loh_label_first <- vapply(gene_vec, .first_gene, character(1))
  cnv_seg_idx <- NULL
  cnv_cn <- NULL
  cnv_colnames <- NULL
  if (requireNamespace("GenomicRanges", quietly = TRUE) &&
      requireNamespace("IRanges", quietly = TRUE)) {
    cnv_name <- .resolve_altExp_name(sce, c("CNV", "cnv"), error_if_missing = FALSE)
    if (!is.null(cnv_name)) {
      cnv_sce <- SingleCellExperiment::altExp(sce, cnv_name)
      cnv_assay <- .resolve_assay_name(cnv_sce, "copy_number", error_if_missing = FALSE)
      cnv_rd <- as.data.frame(SummarizedExperiment::rowData(cnv_sce))
      cnv_chr_col <- .resolve_colname(cnv_rd, c("CHROM", "chr", "chrom"), error_if_missing = FALSE)
      cnv_start_col <- .resolve_colname(cnv_rd, c("START", "startPos", "start", "start_pos"), error_if_missing = FALSE)
      cnv_end_col <- .resolve_colname(cnv_rd, c("END", "endPos", "end", "end_pos"), error_if_missing = FALSE)
      rd <- as.data.frame(SummarizedExperiment::rowData(sce))
      var_chr_col <- .resolve_colname(rd, c("CHROM", "Chr", "chr", "chrom"), error_if_missing = FALSE)
      var_pos_col <- .resolve_colname(rd, c("POS", "Start", "start", "start_pos"), error_if_missing = FALSE)
      var_end_col <- .resolve_colname(rd, c("End", "END", "end", "end_pos"), error_if_missing = FALSE)
      var_ref_col <- .resolve_colname(rd, c("REF", "Ref", "ref"), error_if_missing = FALSE)
      if (!is.null(cnv_assay) && !is.null(cnv_chr_col) && !is.null(cnv_start_col) &&
          !is.null(cnv_end_col) && !is.null(var_chr_col) && !is.null(var_pos_col)) {
        cnv_cn <- SummarizedExperiment::assay(cnv_sce, cnv_assay)
        cnv_colnames <- colnames(cnv_cn)
        var_chr <- rd[[var_chr_col]]
        var_start <- suppressWarnings(as.numeric(rd[[var_pos_col]]))
        if (!is.null(var_end_col)) {
          var_end <- suppressWarnings(as.numeric(rd[[var_end_col]]))
        } else if (!is.null(var_ref_col)) {
          var_end <- var_start + nchar(as.character(rd[[var_ref_col]])) - 1L
        } else {
          var_end <- var_start
        }
        keep_var <- !is.na(var_start) & !is.na(var_end) &
          !is.na(var_chr) & nzchar(as.character(var_chr))
        if (any(keep_var)) {
          var_gr <- GenomicRanges::GRanges(
            seqnames = var_chr[keep_var],
            ranges = IRanges::IRanges(start = var_start[keep_var], end = var_end[keep_var])
          )
          cnv_gr <- GenomicRanges::GRanges(
            seqnames = cnv_rd[[cnv_chr_col]],
            ranges = IRanges::IRanges(start = cnv_rd[[cnv_start_col]], end = cnv_rd[[cnv_end_col]])
          )
          seg_idx_sub <- GenomicRanges::findOverlaps(var_gr, cnv_gr, select = "first")
          cnv_seg_idx <- rep(NA_integer_, nrow(sce))
          cnv_seg_idx[keep_var] <- seg_idx_sub
        }
      }
    }
  }
  error_key_all <- .variant_key_from_rowdata(sce)
  bb_params <- .bb_params_from_error(bb_error_df, error_key_all)
  bb_a_all <- bb_params$a
  bb_b_all <- bb_params$b
  use_bb_filter <- !is.null(bb_error_df)
  clnsig_pathogenic <- is_pathogenic_clinsig(
    .safe_rowdata_vec(sce, c("CLNSIG", "ClinSig", "clinsig"))
  )
  if (!use_bb_filter) {
    .vmsg(verbose, "Optional per-variant background-error filter disabled.")
  }

  samples <- unique(na.omit(as.character(SummarizedExperiment::colData(sce)[[sample_col]])))
  variant.type.mat <- matrix("germline", nrow = nrow(sce), ncol = length(samples),
                             dimnames = list(rownames(sce), samples))
  plot.df <- data.frame()
  eps <- 1e-6

  for (s in samples) {
    sample.idx <- which(as.character(SummarizedExperiment::colData(sce)[[sample_col]]) == s)
    if (length(sample.idx) == 0) next

    classes <- tolower(as.character(SummarizedExperiment::colData(sce)[[class_col]][sample.idx]))
    malignant.cells     <- which(classes == "tumor")
    non.malignant.cells <- which(classes == "reference")

    if (length(malignant.cells) == 0 || length(non.malignant.cells) == 0) {
      warning(sprintf("Sample %s skipped: lacks tumor or reference cells.", s))
      next
    }

    vaf.mat.sample <- as.matrix(SummarizedExperiment::assay(sce, vaf_assay)[, sample.idx, drop = FALSE])
    dp.mat.sample  <- as.matrix(SummarizedExperiment::assay(sce, dp_assay)[,  sample.idx, drop = FALSE])
    gq.mat.sample  <- as.matrix(SummarizedExperiment::assay(sce, gq_assay)[,  sample.idx, drop = FALSE])
    ngt.mat.sample <- as.matrix(SummarizedExperiment::assay(sce, ngt_assay)[, sample.idx, drop = FALSE])
    tumor_cell_idx <- sample.idx[malignant.cells]

    prop.mut.malignant     <- prop_with_one_cell(ngt.mat.sample[, malignant.cells,     drop = FALSE])
    prop.mut.non.malignant <- prop_with_one_cell(ngt.mat.sample[, non.malignant.cells, drop = FALSE])

    is_mut <- (ngt.mat.sample == 1) | (ngt.mat.sample == 2)
    is_het <- (ngt.mat.sample == 1)
    n_mut_tumor <- if (length(malignant.cells)) {
      rowSums(is_mut[, malignant.cells, drop = FALSE], na.rm = TRUE)
    } else {
      rep(0L, nrow(sce))
    }
    n_mut_ref <- if (length(non.malignant.cells)) {
      rowSums(is_mut[, non.malignant.cells, drop = FALSE], na.rm = TRUE)
    } else {
      rep(0L, nrow(sce))
    }
    n_het_ref <- if (length(non.malignant.cells)) {
      rowSums(is_het[, non.malignant.cells, drop = FALSE], na.rm = TRUE)
    } else {
      rep(0L, nrow(sce))
    }

    dp.malignant  <- rowMeans(dp.mat.sample[, malignant.cells,     drop = FALSE], na.rm = TRUE)
    dp.non.malignant <- rowMeans(dp.mat.sample[, non.malignant.cells, drop = FALSE], na.rm = TRUE)

    gq.malignant  <- rowMeans(gq.mat.sample[, malignant.cells,     drop = FALSE], na.rm = TRUE)
    vaf.malignant <- rowMeans(vaf.mat.sample[, malignant.cells,    drop = FALSE], na.rm = TRUE)

    vaf_tumor_mat <- vaf.mat.sample[, malignant.cells,     drop = FALSE]
    vaf_ref_mat   <- vaf.mat.sample[, non.malignant.cells, drop = FALSE]

    # Tumor median CN at variant-overlap CNV bin (shared by artifact and LOH logic).
    cnv_tumor_median_by_variant <- rep(NA_real_, nrow(sce))
    cnv_support_available <- FALSE
    if (!is.null(cnv_seg_idx) && !is.null(cnv_cn) && length(tumor_cell_idx)) {
      tumor_cell_names <- colnames(sce)[tumor_cell_idx]
      cnv_cols <- if (!is.null(cnv_colnames) && length(cnv_colnames)) {
        match(tumor_cell_names, cnv_colnames)
      } else {
        tumor_cell_idx
      }
      cnv_cols <- cnv_cols[!is.na(cnv_cols) & cnv_cols >= 1 & cnv_cols <= ncol(cnv_cn)]
      if (length(cnv_cols)) {
        cnv_tumor <- cnv_cn[, cnv_cols, drop = FALSE]
        if (!is.matrix(cnv_tumor)) cnv_tumor <- as.matrix(cnv_tumor)
        cnv_tumor_median <- matrixStats::rowMedians(cnv_tumor, na.rm = TRUE)
        cnv_tumor_median_by_variant <- cnv_tumor_median[cnv_seg_idx]
        cnv_support_available <- any(is.finite(cnv_tumor_median_by_variant))
      }
    }

    call_tumor <- (dp.mat.sample[, malignant.cells, drop = FALSE] >= dp.tumor.min) &
      (gq.mat.sample[, malignant.cells, drop = FALSE] >= gq.threshold)
    call_ref <- (dp.mat.sample[, non.malignant.cells, drop = FALSE] >= dp.ref.min) &
      (gq.mat.sample[, non.malignant.cells, drop = FALSE] >= gq.threshold)
    if (!is.null(ngt.mat.sample)) {
      call_tumor <- call_tumor & (ngt.mat.sample[, malignant.cells, drop = FALSE] != 3)
      call_ref <- call_ref & (ngt.mat.sample[, non.malignant.cells, drop = FALSE] != 3)
    }
    call_tumor[is.na(call_tumor)] <- FALSE
    call_ref[is.na(call_ref)] <- FALSE

    # MEDIAN DEPTH AMONG COVERED CELLS -- the depth descriptive to read.
    # dp.malignant / dp.non.malignant above are MEANS over every cell in the arm, and cells
    # with no coverage at a locus contribute 0, so those means measure what fraction of
    # cells are covered rather than how deep the coverage is where it exists. On TAP-0117
    # chr3:3156213 that gave a tumour mean of 2.6 across 3,770 cells while 681 cells carried
    # the variant and 676 were at high VAF -- the variant was rejected on a number that
    # described coverage breadth, not depth. These medians are taken over the cells that
    # actually passed DP/GQ/called-genotype, so they say what they appear to say.
    dp_t_cov <- dp.mat.sample[, malignant.cells,     drop = FALSE]
    dp_r_cov <- dp.mat.sample[, non.malignant.cells, drop = FALSE]
    dp_t_cov[!call_tumor] <- NA_real_
    dp_r_cov[!call_ref]   <- NA_real_
    dp.malignant.covered     <- suppressWarnings(matrixStats::rowMedians(dp_t_cov, na.rm = TRUE))
    dp.non.malignant.covered <- suppressWarnings(matrixStats::rowMedians(dp_r_cov, na.rm = TRUE))
    dp.malignant.covered[!is.finite(dp.malignant.covered)]         <- NA_real_
    dp.non.malignant.covered[!is.finite(dp.non.malignant.covered)] <- NA_real_
    rm(dp_t_cov, dp_r_cov)

    n_vaf_tumor <- rowSums(call_tumor)
    n_vaf_ref   <- rowSums(call_ref)

    vaf_max <- suppressWarnings(max(vaf.mat.sample, na.rm = TRUE))
    vaf_max <- if (is.finite(vaf_max)) vaf_max else NA_real_
    single_cell_vaf_threshold <- if (!is.na(vaf_max) && vaf_max <= 1) 0.30 else 30
    tumor_sc_vaf_high <- call_tumor & (vaf_tumor_mat >= single_cell_vaf_threshold)
    tumor_sc_vaf_high[is.na(tumor_sc_vaf_high)] <- FALSE
    n_sc_vaf_tumor <- rowSums(tumor_sc_vaf_high, na.rm = TRUE)
    likely_chip_vaf_threshold <- if (!is.na(vaf_max) && vaf_max <= 1) {
      likely_chip_vaf_threshold_pct / 100
    } else {
      likely_chip_vaf_threshold_pct
    }
    positive_dp <- dp.mat.sample
    positive_dp[!is_mut] <- NA_real_
    likely_chip_median_dp <- matrixStats::rowMedians(positive_dp, na.rm = TRUE)
    likely_chip_sc_vaf_high <- is_mut & !is.na(vaf.mat.sample) & (vaf.mat.sample > likely_chip_vaf_threshold)
    likely_chip_sc_vaf_high[is.na(likely_chip_sc_vaf_high)] <- FALSE
    likely_chip_high_vaf_cells <- rowSums(likely_chip_sc_vaf_high, na.rm = TRUE)

    p_vals <- if (identical(pvalue_method, "fisher")) {
      ngt_tumor <- ngt.mat.sample[, malignant.cells, drop = FALSE]
      ngt_ref <- ngt.mat.sample[, non.malignant.cells, drop = FALSE]
      fisher_tumor_observed <- !is.na(ngt_tumor) & (ngt_tumor != 3)
      fisher_ref_observed <- !is.na(ngt_ref) & (ngt_ref != 3)
      fisher_tumor_observed[is.na(fisher_tumor_observed)] <- FALSE
      fisher_ref_observed[is.na(fisher_ref_observed)] <- FALSE
      n_tot_tumor <- rowSums(fisher_tumor_observed)
      n_tot_ref <- rowSums(fisher_ref_observed)
      n_mut_tumor_test <- rowSums(is_mut[, malignant.cells, drop = FALSE] & fisher_tumor_observed, na.rm = TRUE)
      n_mut_ref_test <- rowSums(is_mut[, non.malignant.cells, drop = FALSE] & fisher_ref_observed, na.rm = TRUE)
      fisher_p <- function(mut_t, tot_t, mut_r, tot_r) {
        if (!is.finite(mut_t) || !is.finite(tot_t) || !is.finite(mut_r) || !is.finite(tot_r)) return(1)
        if (tot_t <= 0 || tot_r <= 0) return(1)
        a <- as.integer(mut_t)
        b <- as.integer(tot_t - mut_t)
        c <- as.integer(mut_r)
        d <- as.integer(tot_r - mut_r)
        if (any(c(a, b, c, d) < 0)) return(1)
        out <- try(stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE),
                                      alternative = "greater")$p.value, silent = TRUE)
        if (inherits(out, "try-error") || is.na(out)) 1 else out
      }
      vapply(seq_len(nrow(ngt.mat.sample)), function(i) {
        fisher_p(n_mut_tumor_test[i], n_tot_tumor[i], n_mut_ref_test[i], n_tot_ref[i])
      }, numeric(1))
    } else {
      vapply(seq_len(nrow(vaf_tumor_mat)), function(i) {
        wilcox_p(vaf_tumor_mat[i, ], vaf_ref_mat[i, ])
      }, numeric(1))
    }
    neglog10p <- -log10(p_vals + 1e-300)

    prop_ratio <- (prop.mut.malignant + eps) / (prop.mut.non.malignant + eps)
    LFC <- log2(prop_ratio)

    # -----------------------
    # REGRESSION + GERMLINE BARRIER THRESHOLD
    # (regression is fit on ALL variants, not just filtered ones)
    # -----------------------
    x_ref <- prop.mut.non.malignant
    y_tum <- prop.mut.malignant
    regression_lower_bound <- rep(NA_real_, length(y_tum))
    regression_upper_bound <- rep(NA_real_, length(y_tum))
    regression_pass <- prop_ratio >= somatic_ratio_threshold

    # Compute proportions on ALL (unfiltered) variants for regression fitting
    ngt_full_sample <- ngt_full[, sample.idx, drop = FALSE]
    prop_tum_full <- prop_with_one_cell(ngt_full_sample[, malignant.cells, drop = FALSE])
    prop_ref_full <- prop_with_one_cell(ngt_full_sample[, non.malignant.cells, drop = FALSE])

    fit_idx_full <- is.finite(prop_ref_full) & is.finite(prop_tum_full)
    reg_fit <- NULL
    if (sum(fit_idx_full) > 2 && length(unique(prop_tum_full[fit_idx_full])) > 1) {
      fit_dat_full <- data.frame(
        x_ref = prop_ref_full[fit_idx_full],
        y_tum = prop_tum_full[fit_idx_full]
      )
      reg_fit <- tryCatch(
        stats::lm(x_ref ~ y_tum, data = fit_dat_full),
        error = function(e) NULL
      )
    }

    # Predict fitted values at the FILTERED variants' tumor proportions
    fit_idx <- is.finite(x_ref) & is.finite(y_tum)
    if (!is.null(reg_fit)) {
      fitted_vals <- tryCatch(
        suppressWarnings(stats::predict(
          reg_fit,
          newdata = data.frame(y_tum = y_tum[fit_idx])
        )),
        error = function(e) NULL
      )
      if (!is.null(fitted_vals) && length(fitted_vals) == sum(fit_idx)) {
        regression_lower_bound[fit_idx] <- as.numeric(fitted_vals) - germline_barrier
        regression_upper_bound[fit_idx] <- as.numeric(fitted_vals) + germline_barrier
        # Somatic outliers are below the lower barrier around the regression line.
        regression_pass[fit_idx] <- x_ref[fit_idx] < regression_lower_bound[fit_idx]
      }
    }

    candidate_for_adj <- fit_idx &
      !is.na(regression_pass) &
      regression_pass &
      (prop_ratio >= somatic_ratio_threshold) &
      (n_mut_tumor >= min_mut_cells_tumor) &
      (if (isTRUE(restrict_to_panel)) gene_on_panel_all else TRUE) &
      annotation_gate
    p_adj <- rep(1, length(p_vals))
    if (any(candidate_for_adj)) {
      p_adj[candidate_for_adj] <- p.adjust(p_vals[candidate_for_adj], method = "BH")
    }

    is_powered <- (n_vaf_tumor >= n_min_per_group) & (n_vaf_ref >= n_min_per_group)
    stat_cutoff_used <- ifelse(is_powered, q_main, q_relaxed)
    stat_value <- if (identical(statistic, "q")) p_adj else p_vals
    is_statsig <- stat_value <= stat_cutoff_used

    # -----------------------
    # SOMATIC CALL (BASE)
    # -----------------------
    # Somatic call
    is_somatic_base <-
      (n_mut_tumor       >= min_mut_cells_tumor) &
      (dp.malignant      >= dp.tumor.min) &
      (dp.non.malignant  >= dp.ref.min) &
      (gq.malignant      >= gq.threshold) &
      (vaf.malignant     >= vaf.threshold) &
      (prop.mut.non.malignant <  non.malignant.prop.threshold) &
      (prop.mut.malignant     >= malignant.prop.threshold) &
      ((prop.mut.malignant - prop.mut.non.malignant) >= diff.threshold) &
      (prop_ratio >= somatic_ratio_threshold) &
      regression_pass &
      is_statsig &
      (if (isTRUE(restrict_to_panel)) gene_on_panel_all else TRUE) &
      annotation_gate

    # ---- beta-binomial background error gate ----
    bb_pval <- rep(NA_real_, nrow(sce))
    bb_qval <- rep(NA_real_, nrow(sce))
    bb_pass <- rep(TRUE, nrow(sce))
    n_cells_het_vaf <- rep(NA_integer_, nrow(sce))
    alt_concentration <- rep(NA_real_, nrow(sce))
    ref_read_vaf <- rep(NA_real_, nrow(sce))
    tumor_read_vaf <- rep(NA_real_, nrow(sce))

    if (use_bb_filter) {
      vaf_scale <- ifelse(max(vaf.mat.sample, na.rm = TRUE) <= 1, 1, 100)
      alt_mat <- round((vaf.mat.sample / vaf_scale) * dp.mat.sample)
      alt_mat[is.na(alt_mat)] <- 0
      dp_mat <- dp.mat.sample
      dp_mat[is.na(dp_mat)] <- 0

      alt_sum_tumor <- rowSums(alt_mat[, malignant.cells, drop = FALSE], na.rm = TRUE)
      dp_sum_tumor  <- rowSums(dp_mat[, malignant.cells, drop = FALSE], na.rm = TRUE)
      alt_sum_ref   <- rowSums(alt_mat[, non.malignant.cells, drop = FALSE], na.rm = TRUE)
      dp_sum_ref    <- rowSums(dp_mat[, non.malignant.cells, drop = FALSE], na.rm = TRUE)
      tumor_read_vaf <- ifelse(dp_sum_tumor > 0, alt_sum_tumor / dp_sum_tumor, NA_real_)
      ref_read_vaf   <- ifelse(dp_sum_ref   > 0, alt_sum_ref   / dp_sum_ref,   NA_real_)

      # Per-cell concentration of the alt reads -- descriptive only. Kept because it is
      # useful when inspecting a call (a real variant puts its alt reads in a minority of
      # cells at het-like VAF; a smeared artifact does not), but see below.
      vaf_thr_assay <- if (vaf_scale == 1) het_vaf_threshold else het_vaf_threshold * 100
      vaf_t <- vaf.mat.sample[, malignant.cells, drop = FALSE]
      dp_t  <- dp.mat.sample[,  malignant.cells, drop = FALSE]
      het_like <- !is.na(vaf_t) & !is.na(dp_t) & (dp_t >= dp.tumor.min) & (vaf_t >= vaf_thr_assay)
      n_cells_het_vaf <- rowSums(het_like)
      alt_in_het <- rowSums(alt_mat[, malignant.cells, drop = FALSE] * het_like, na.rm = TRUE)
      alt_concentration <- ifelse(alt_sum_tumor > 0, alt_in_het / alt_sum_tumor, NA_real_)

      # DO NOT BUILD A CALLING RULE ON POOLED READS.
      # Two attempts were made to let read-level evidence admit a somatic call, on the
      # grounds that pooled tumour depth (10^5-10^6 reads) carries far more information
      # than the 66-150 reference cells the cell-level Fisher test is limited by. Both
      # failed outright against a shuffled-label control (tumour/reference labels permuted,
      # so every call is false by construction):
      #
      #   rule tested against global sequencing error : 9,547 real calls / 9,692 shuffled
      #   rule tested against locus reference reads   : 8,044 real calls / 8,283 shuffled
      #
      # The reason is pseudo-replication: the unit of independence is the CELL, not the
      # read. One cell contributes ~100 correlated reads, so 3,770 tumour cells look like
      # 377,000 observations while carrying at most 3,770. Any test that pools reads and
      # treats them as exchangeable is anti-conservative by about that factor. The extra
      # power was never real. The reference arm being small is a genuine information limit.
      #
      # The beta-binomial gate below is therefore a VETO on cell-level calls -- which is
      # how it was originally wired, and it is correct there.
      bb_pval <- rep(1, nrow(sce))
      bb_idx <- which(is_somatic_base & is.finite(bb_a_all) & is.finite(bb_b_all) & dp_sum_tumor > 0)
      if (length(bb_idx)) {
        bb_pval[bb_idx] <- bb_tail_p_vec(
          alt_sum_tumor[bb_idx],
          dp_sum_tumor[bb_idx],
          bb_a_all[bb_idx],
          bb_b_all[bb_idx]
        )
      }
      bb_pval[!is.finite(bb_pval)] <- 1
      # BH-adjust within the tested set only; untested variants carry
      # a placeholder p of 1 and are not part of this family of tests.
      bb_qval <- rep(1, nrow(sce))
      if (length(bb_idx)) bb_qval[bb_idx] <- p.adjust(bb_pval[bb_idx], method = "BH")
      bb_pass <- bb_qval <= bb_q_cutoff

    }

    is_somatic <- is_somatic_base & bb_pass

    # -----------------------
    # GENE-LEVEL NOISE BURDEN DEMOTION (POST-SOMATIC)
    # -----------------------
    noise_variant <- !is_somatic &
      regression_pass &
      is.finite(prop_ratio) &
      (prop_ratio >= noise_prop_ratio_min) &
      (n_mut_tumor >= noise_min_mut_cells_tumor) &
      (dp.malignant >= noise_min_tumor_dp) &
      (dp.non.malignant >= noise_min_ref_dp) &
      is.finite(p_vals) &
      (p_vals <= noise_p_value_max) &
      (if (isTRUE(restrict_to_panel)) gene_on_panel_all else TRUE) &
      annotation_gate
    noise_variant[is.na(noise_variant)] <- FALSE

    artifact_gene <- rep(FALSE, nrow(sce))
    noise_gene_count <- rep(0L, nrow(sce))
    gene_for_artifact <- vapply(gene_vec, .first_gene, character(1))
    valid_noise_gene <- !is.na(gene_for_artifact) & nzchar(gene_for_artifact)
    if (any(valid_noise_gene)) {
      noise_counts <- rowsum(
        as.integer(noise_variant[valid_noise_gene]),
        group = gene_for_artifact[valid_noise_gene],
        reorder = FALSE
      )
      noise_counts_vec <- as.integer(noise_counts[, 1])
      names(noise_counts_vec) <- rownames(noise_counts)
      noise_gene_count[valid_noise_gene] <- noise_counts_vec[gene_for_artifact[valid_noise_gene]]
      artifact_gene <- valid_noise_gene & (noise_gene_count > noise_gene_threshold)
    }

    strong_somatic <- is_somatic &
      (
        (n_mut_tumor >= strong_somatic_min_mut_cells_tumor) |
          (is.finite(p_vals) & (p_vals <= strong_somatic_p_value_max)) |
          (is.finite(prop_ratio) & (prop_ratio >= strong_somatic_prop_ratio_min))
      )
    strong_somatic[is.na(strong_somatic)] <- FALSE

    artifact_gene_demoted <- rep(FALSE, nrow(sce))
    if (isTRUE(artifact_gene_filter)) {
      artifact_gene_demoted <- is_somatic & artifact_gene & !strong_somatic
      artifact_gene_demoted[is.na(artifact_gene_demoted)] <- FALSE
      if (any(artifact_gene_demoted)) is_somatic[artifact_gene_demoted] <- FALSE
    }

    # -----------------------
    # AMPLIFICATION ARTIFACT DEMOTION (POST-SOMATIC)
    # -----------------------
    high_vaf_threshold <- if (!is.na(vaf_max) && vaf_max <= 1) {
      amp_artifact_vaf_threshold / 100
    } else {
      amp_artifact_vaf_threshold
    }
    n_cells_vaf_high <- rowSums(vaf.mat.sample >= high_vaf_threshold, na.rm = TRUE)
    is_amp_region <- is.finite(cnv_tumor_median_by_variant) &
      (cnv_tumor_median_by_variant > amp_artifact_cn_threshold)
    amp_artifact_eligible <- is_somatic & is_amp_region
    amp_artifact_call <- rep(FALSE, nrow(sce))
    if (isTRUE(amp_artifact_filter)) {
      if (!isTRUE(cnv_support_available)) {
        warning(
          sprintf(
            "Sample %s: amplification artifact filter enabled but CNV overlap/copy-number data unavailable; skipping artifact demotion.",
            s
          ),
          call. = FALSE
        )
      } else {
        amp_artifact_call <- amp_artifact_eligible & (n_cells_vaf_high < amp_artifact_min_cells)
        if (any(amp_artifact_call)) is_somatic[amp_artifact_call] <- FALSE
      }
    }
    amp_artifact_reason <- ifelse(amp_artifact_call, "amp_cn_and_low_vaf_support", "")

    somatic.idx <- which(is_somatic)
    if (length(somatic.idx) > 0) variant.type.mat[somatic.idx, s] <- "somatic"

    # -----------------------
    # LOH LABEL (ADDED)
    # -----------------------
    loh_call <- (n_het_ref >= min_mut_cells_ref) & 
      (!is.na(regression_upper_bound) & (x_ref > regression_upper_bound)) &
      is.finite(LFC) & (LFC <= -3) &
      (if (isTRUE(restrict_to_panel)) gene_on_panel_all else TRUE) &
      annotation_gate
    loh_cn_tumor <- cnv_tumor_median_by_variant
    loh.idx <- which(loh_call)
    if (length(loh.idx) > 0) {
      loh_gene <- loh_label_first[loh.idx]
      valid <- !is.na(loh_gene) & nzchar(loh_gene)
      if (any(valid)) {
        loh_prefix <- rep("LOH", length(loh.idx))
        if (!is.null(loh_cn_tumor)) {
          cn_vals <- loh_cn_tumor[loh.idx]
          cn_ok <- is.finite(cn_vals)
          loh_prefix[cn_ok & cn_vals < 1.8] <- "LOH_DEL"
          loh_prefix[cn_ok & cn_vals >= 1.8 & cn_vals <= 2.5] <- "LOH_CN"
        }
        variant.type.mat[loh.idx[valid], s] <- paste0(loh_prefix[valid], ":", loh_gene[valid])
      }
    }
    likely_chip_call <- clnsig_pathogenic &
      !is_somatic &
      !loh_call &
      is.finite(likely_chip_median_dp) &
      (likely_chip_median_dp > likely_chip_min_depth) &
      (likely_chip_high_vaf_cells > likely_chip_min_high_vaf_cells)
    likely_chip.idx <- which(likely_chip_call)
    if (length(likely_chip.idx) > 0) variant.type.mat[likely_chip.idx, s] <- "vus"

    # Per-sample plotting/export DF (UNCHANGED)
    gene_name_vec <- .safe_rowdata_vec(sce, c("gene_name", "Gene.refGene", "Gene.refGene_annovar", "Gene", "gene"))
    aa_change_vec <- .safe_rowdata_vec(sce, c("aa_change", "AAChange.refGene", "AAChange.refGene_annovar", "AAChange"))
    aa_short_vec <- .safe_rowdata_vec(sce, c("aa_short", "aa_change", "AAChange.refGene", "AAChange.refGene_annovar", "AAChange"))
    mutation_label_vec <- .safe_rowdata_vec(sce, c("mutation_label"))
    prop.mut.df <- data.frame(
      malignant_proportion     = prop.mut.malignant,
      non_malignant_proportion = prop.mut.non.malignant,
      malignant_vaf            = vaf.malignant,
      # depth: read the *_covered medians. They are the median over cells that actually
      # passed DP/GQ and got a genotype called. malignant_dp / reference_dp are the older
      # means over EVERY cell in the arm, retained because the depth gate still uses them
      # and removing them would change results -- but as a description of depth they are
      # misleading, because uncovered cells enter the mean as zeros.
      malignant_dp_covered     = dp.malignant.covered,
      reference_dp_covered     = dp.non.malignant.covered,
      n_covered_tumor          = as.integer(n_vaf_tumor),
      n_covered_ref            = as.integer(n_vaf_ref),
      malignant_dp             = dp.malignant,
      reference_dp             = dp.non.malignant,
      malignant_gq             = gq.malignant,
      LFC                      = LFC,
      prop_ratio               = prop_ratio,
      regression_lwr           = regression_lower_bound,
      regression_upr           = regression_upper_bound,
      regression_pass          = regression_pass,
      germline_barrier         = germline_barrier,
      reg_intercept            = if (!is.null(reg_fit)) coef(reg_fit)[1] else NA_real_,
      reg_slope                = if (!is.null(reg_fit)) coef(reg_fit)[2] else NA_real_,
      n_mut_tumor              = n_mut_tumor,
      n_sc_vaf_tumor           = n_sc_vaf_tumor,
      single_cell_vaf_pass     = (n_sc_vaf_tumor >= min_mut_cells_tumor),
      single_cell_vaf_cutoff   = single_cell_vaf_threshold,
      n_mut_ref                = n_mut_ref,
      n_het_ref                = n_het_ref,
      SomaticCandidate         = candidate_for_adj,
      n_vaf_tumor              = n_vaf_tumor,
      n_vaf_ref                = n_vaf_ref,
      p_value                  = p_vals,
      p_adj                    = p_adj,
      statistic_used           = statistic,
      stat_value               = stat_value,
      stat_cutoff_used         = stat_cutoff_used,
      stat_pass                = is_statsig,
      q_cutoff_used            = stat_cutoff_used,
      neglog10p                = pmin(neglog10p, 7),
      Type                     = ifelse(is_somatic, "Somatic", ifelse(likely_chip_call, "VUS", "Germline")),
      SomaticCall              = is_somatic,
      VUSCall                  = likely_chip_call,
      VUSMedianDepth           = likely_chip_median_dp,
      VUSVAFThreshold          = likely_chip_vaf_threshold,
      VUSHighVAFCells          = as.integer(likely_chip_high_vaf_cells),
      AmpArtifactEligible      = amp_artifact_eligible,
      AmpArtifactCall          = amp_artifact_call,
      AmpArtifactCN            = cnv_tumor_median_by_variant,
      AmpArtifactVAFHighCells  = as.integer(n_cells_vaf_high),
      AmpArtifactReason        = amp_artifact_reason,
      LOHCall                  = loh_call,
      CLNSIG                   = .safe_rowdata_vec(sce, c("CLNSIG", "ClinSig", "clinsig")),
      bb_pval                  = bb_pval,
      bb_qval                  = bb_qval,
      bb_pass                  = bb_pass,
      # ---- why a variant was rejected -------------------------------------------------
      # These were computed but never reported, which made rejections untraceable: a
      # variant could fail the germline-regression barrier or a depth gate and the output
      # gave no way to tell which. Diagnosing TAP-0117 chr3:3156213 (681/3770 tumour cells,
      # p = 3.8e-10, not called) needed all of them.
      regression_lower_bound   = regression_lower_bound,
      regression_upper_bound   = regression_upper_bound,
      regression_pass          = regression_pass,
      # the depth gates use the MEAN depth over EVERY cell in the arm, including cells with
      # no coverage at this locus. A variant covered well in 700 of 3,770 cells therefore
      # gets a low mean and is rejected -- the gate measures what fraction of cells have
      # coverage, not whether the coverage is adequate where it exists. Reported so the
      # distinction is visible; n_vaf_tumor / n_vaf_ref count the adequately-covered cells.
      gate_dp_tumor_pass       = dp.malignant >= dp.tumor.min,
      gate_dp_ref_pass         = dp.non.malignant >= dp.ref.min,
      dp_tumor_min_used        = dp.tumor.min,
      dp_ref_min_used          = dp.ref.min,
      # annotation verdict, carried through so a variant the switches rejected is visible
      # in the output instead of having silently vanished from the object
      annotation_action        = annotation_action,
      anno_filter_pass         = .safe_rowdata_vec(sce, c("anno_filter_pass"), default = NA_character_),
      anno_filter_reason       = .safe_rowdata_vec(sce, c("anno_filter_reason"), default = NA_character_),
      anno_func                = .safe_rowdata_vec(sce, c("anno_func"), default = NA_character_),
      anno_exonic_func         = .safe_rowdata_vec(sce, c("anno_exonic_func"), default = NA_character_),
      # read-level descriptors, for inspecting a call -- never a calling rule, see the
      # pseudo-replication note in the bb block above
      tumor_read_vaf           = tumor_read_vaf,
      ref_read_vaf             = ref_read_vaf,
      bg_error_rate            = bb_a_all / (bb_a_all + bb_b_all),
      CellsAtHetVAF            = as.integer(n_cells_het_vaf),
      AltConcentration         = alt_concentration,
      NoiseVariant             = noise_variant,
      NoiseGeneCount           = as.integer(noise_gene_count),
      ArtifactGene             = artifact_gene,
      StrongSomatic            = strong_somatic,
      ArtifactGeneDemoted      = artifact_gene_demoted,
      Gene.refGene             = gene_vec,
      gene_name                = gene_name_vec,
      ID.hg38                  = .safe_rowdata_vec(sce, c("ID.hg38", "ID", "ID_annovar"), use_rownames = TRUE),
      Func.refGene             = .safe_rowdata_vec(sce, c("Func.refGene", "Func.refGene_annovar", "Func")),
      ExonicFunc.refGene       = .safe_rowdata_vec(sce, c("ExonicFunc.refGene", "ExonicFunc.refGene_annovar", "ExonicFunc")),
      AAChange.refGene         = .safe_rowdata_vec(sce, c("AAChange.refGene", "AAChange.refGene_annovar", "AAChange")),
      aa_change                = aa_change_vec,
      aa_short                 = aa_short_vec,
      mutation_label           = mutation_label_vec,
      Sample                   = s,
      row.names                = rownames(sce)
    )

    plot.df <- rbind(plot.df, prop.mut.df)
  }

  has_somatic <- apply(variant.type.mat, 1, function(x) any(tolower(x) == "somatic", na.rm = TRUE))
  has_loh <- apply(variant.type.mat, 1, function(x) any(grepl("^LOH(_[A-Z]+)?:", x), na.rm = TRUE))
  has_likely_chip <- apply(variant.type.mat, 1, function(x) any(tolower(x) %in% c("vus", "likely_chip"), na.rm = TRUE))
  variant_type <- rep("Germline", nrow(sce))
  variant_type[has_somatic] <- "Somatic"
  variant_type[!has_somatic & !has_loh & has_likely_chip] <- "VUS"
  SummarizedExperiment::rowData(sce)$variant_type <- variant_type
  S4Vectors::metadata(sce)$variant_type_matrix <- variant.type.mat
  S4Vectors::metadata(sce)$somatic_p_adjust_method <- "BH"
  if (isTRUE(store_plot_df_in_metadata)) {
    S4Vectors::metadata(sce)$variant_plot_df <- plot.df
  }

  .vmsg(verbose, "Variant classification complete.")
  list(sce = sce, variant.type.mat = variant.type.mat, plot.df = plot.df)
}

#' @title Make a variant enrichment plot
#'
#' @description
#'
#' Plot tumor vs reference mutation proportions with optional labels. If
#' `plot.df` includes `SomaticCall`/`LOHCall` (from
#' `classify_variants_and_collect()`), those flags drive highlighting and labels.
#'
#' @param plot.df data.frame; output from `classify_variants_and_collect()`.
#' @param somatic_ratio_threshold numeric(1); tumor/reference proportion threshold.
#' @param label_somatic logical(1); label somatic variants.
#' @param label_loh logical(1); label LOH variants.
#' @param facet_ncol integer(1); number of facet columns.
#' @param label_cols character vector; fallback label columns to use.
#' @param label_prefer_gene_aachange logical(1); prefer gene+AAChange labels.
#' @param outline_somatic logical(1); outline somatic points.
#' @param label_max_overlaps integer(1) or Inf; ggrepel max overlaps.
#' @param loh_panel character vector or NULL; ignored (kept for backwards compatibility).
#' @param panel_config_path character(1) or NULL; ignored (no external panels used).
#' @param germline_barrier numeric(1) or NULL; half-width of the germline band
#'   around the Y = X line. If NULL, uses `plot.df$germline_barrier` when
#'   available, otherwise defaults to 0.05.
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `plot` (ggplot object) and `data` (augmented data.frame).
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'     requireNamespace("ggrepel", quietly = TRUE) &&
#'     requireNamespace("scales", quietly = TRUE)) {
#'   df <- data.frame(
#'     malignant_proportion = c(0.5, 0.1),
#'     non_malignant_proportion = c(0.01, 0.05),
#'     LFC = c(2, -1),
#'     Sample = c("S1", "S1"),
#'     Gene.refGene = c("TP53", "RB1"),
#'     row.names = c("v1", "v2")
#'   )
#'   make_variant_enrichment_plot(df)
#' }
#' @export
make_variant_enrichment_plot <- function(
  plot.df,
  somatic_ratio_threshold = 3,
  label_somatic = TRUE,
  label_loh = TRUE,                  # keep ability to label LOH, but no special shape
  facet_ncol = 6,
  label_cols = c("mutation_label", "gene_name", "Gene.refGene", "ID.hg38"),
  label_prefer_gene_aachange = TRUE,
  outline_somatic = TRUE,
  label_max_overlaps = Inf,
  loh_panel = NULL,
  panel_config_path = NULL,
  germline_barrier = NULL,
  verbose = TRUE
) {
  .require_pkgs(c("ggplot2", "ggrepel", "scales"), attach = TRUE)

  .validate_data_frame(plot.df, "plot.df")
  .validate_numeric_scalar(somatic_ratio_threshold, "somatic_ratio_threshold", min = 0)
  .validate_logical_scalar(label_somatic, "label_somatic")
  .validate_logical_scalar(label_loh, "label_loh")
  .validate_integer_scalar(facet_ncol, "facet_ncol", min = 1)
  .validate_character_vec(label_cols, "label_cols", allow_empty = TRUE)
  .validate_logical_scalar(label_prefer_gene_aachange, "label_prefer_gene_aachange")
  .validate_logical_scalar(outline_somatic, "outline_somatic")
  if (!is.null(label_max_overlaps) && !is.infinite(label_max_overlaps)) {
    .validate_integer_scalar(label_max_overlaps, "label_max_overlaps", min = 0)
  }
  if (!is.null(loh_panel)) .validate_character_vec(loh_panel, "loh_panel", allow_empty = TRUE)
  if (!is.null(panel_config_path)) .validate_character_scalar(panel_config_path, "panel_config_path")
  if (!is.null(germline_barrier)) {
    .validate_numeric_scalar(germline_barrier, "germline_barrier", min = 0, max = 1)
  }
  .validate_logical_scalar(verbose, "verbose")
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Generating variant enrichment plot...")

  req <- c("malignant_proportion","non_malignant_proportion","LFC","Sample")
  stopifnot(all(req %in% colnames(plot.df)))
  df <- as.data.frame(plot.df)

  if (!"neglog10p" %in% names(df)) {
    if ("p_value" %in% names(df)) df$neglog10p <- -log10(pmax(df$p_value, 1e-300)) else df$neglog10p <- 0
  }
  df$neglog10p <- pmin(df$neglog10p, 10)

  to_pct <- function(v) if (isTRUE(max(v, na.rm = TRUE) <= 1)) v * 100 else v
  df$pct_tumor <- to_pct(df$malignant_proportion)
  df$pct_ref   <- to_pct(df$non_malignant_proportion)

  eps <- 1e-6
  tumor_prop <- ifelse(is.na(df$pct_tumor), NA_real_, df$pct_tumor/100)
  ref_prop   <- ifelse(is.na(df$pct_ref),   NA_real_, df$pct_ref/100)
  ratio_tr   <- (tumor_prop + eps) / (ref_prop + eps)

  # Somatic (tumor-enriched) - prefer calling flags if present
  if ("SomaticCall" %in% names(df)) {
    df$SomaticFlag <- as.logical(df$SomaticCall)
  } else if ("Type" %in% names(df)) {
    df$SomaticFlag <- tolower(as.character(df$Type)) == "somatic"
  } else {
    df$SomaticFlag <- !is.na(ratio_tr) &
                      (ratio_tr >= somatic_ratio_threshold) &
                      is.finite(tumor_prop) & is.finite(ref_prop) &
                      (tumor_prop > 0)
  }

  # Label column
  df$Label <- NA_character_
  if (isTRUE(label_prefer_gene_aachange)) {
    gene_vec <- if ("Gene.refGene" %in% names(df)) {
      as.character(df$Gene.refGene)
    } else if ("Gene.refGene_annovar" %in% names(df)) {
      as.character(df$Gene.refGene_annovar)
    } else if ("Gene" %in% names(df)) {
      as.character(df$Gene)
    } else if ("gene" %in% names(df)) {
      as.character(df$gene)
    } else if ("gene_name" %in% names(df)) {
      as.character(df$gene_name)
    } else {
      NA_character_
    }
    aa_vec <- if ("AAChange.refGene" %in% names(df)) {
      as.character(df$AAChange.refGene)
    } else if ("AAChange.refGene_annovar" %in% names(df)) {
      as.character(df$AAChange.refGene_annovar)
    } else if ("AAChange" %in% names(df)) {
      as.character(df$AAChange)
    } else if ("aa_change" %in% names(df)) {
      as.character(df$aa_change)
    } else if ("aa_short" %in% names(df)) {
      as.character(df$aa_short)
    } else {
      NA_character_
    }
    aa_first <- function(x) {
      if (is.na(x) || x == "") return(NA_character_)
      parts <- unlist(strsplit(x, "[,;]"))
      if (!length(parts)) return(NA_character_)
      trimws(parts[1])
    }
    aa_pick <- vapply(aa_vec, aa_first, character(1))
    aa_clean <- vapply(aa_pick, function(x) {
      if (is.na(x) || x == "") return(NA_character_)
      hit <- regmatches(x, regexpr("p\\.[A-Za-z0-9*]+", x))
      if (length(hit) && nzchar(hit)) {
        return(sub("^p\\.", "", hit))
      }
      if (grepl(":", x, fixed = TRUE)) {
        parts <- unlist(strsplit(x, ":", fixed = TRUE))
        parts <- parts[nzchar(parts)]
        if (length(parts)) x <- parts[length(parts)]
      }
      sub("^p\\.", "", x)
    }, character(1))
    label_combo <- ifelse(
      !is.na(gene_vec) & gene_vec != "" & !is.na(aa_clean) & aa_clean != "",
      paste0(gene_vec, " ", aa_clean),
      ifelse(!is.na(gene_vec) & gene_vec != "", gene_vec, aa_clean)
    )
    df$Label <- label_combo
  }

  missing_lab <- is.na(df$Label) | df$Label == ""
  if (any(missing_lab)) {
    labcol <- label_cols[label_cols %in% names(df)]
    if (length(labcol)) {
      df$Label[missing_lab] <- df[[labcol[1]]][missing_lab]
      missing_lab <- is.na(df$Label) | df$Label == ""
    }
  }
  if (any(missing_lab)) df$Label[missing_lab] <- rownames(df)[missing_lab]


  if (!is.null(loh_panel) || (!is.null(panel_config_path) && nzchar(panel_config_path))) {
    .vmsg(verbose, "Panel inputs ignored; LOH labeling uses LOHCall or LFC threshold.")
  }
  if ("LOHCall" %in% names(df)) {
    df$LOHFlag <- as.logical(df$LOHCall)
  } else {
    df$LOHFlag <- is.finite(df$LFC) & (df$LFC <= -3)
  }
  if ("VUSCall" %in% names(df)) {
    df$VUSFlag <- as.logical(df$VUSCall)
  } else if ("LikelyCHIPCall" %in% names(df)) {
    df$VUSFlag <- as.logical(df$LikelyCHIPCall)
  } else if ("Type" %in% names(df)) {
    df$VUSFlag <- tolower(as.character(df$Type)) %in% c("vus", "likely chip")
  } else {
    df$VUSFlag <- FALSE
  }
  df$VUSFlag[is.na(df$VUSFlag)] <- FALSE

  barrier_use <- germline_barrier
  if (is.null(barrier_use) &&
      ("germline_barrier" %in% names(df)) &&
      any(is.finite(as.numeric(df$germline_barrier)))) {
    barrier_vals <- suppressWarnings(as.numeric(df$germline_barrier))
    barrier_vals <- barrier_vals[is.finite(barrier_vals)]
    if (length(barrier_vals)) barrier_use <- barrier_vals[1]
  }
  if (is.null(barrier_use) || !is.finite(barrier_use)) barrier_use <- 0.05

  # Build per-sample barrier bands around the fitted regression line.
  # Use stored all-variant regression coefficients if available; otherwise
  # fall back to fitting on the (possibly filtered) plot.df data.
  pi_band_df <- do.call(
    rbind,
    lapply(split(df, df$Sample), function(dsub) {
      dsub <- dsub[is.finite(dsub$pct_tumor) & is.finite(dsub$pct_ref), , drop = FALSE]
      if (nrow(dsub) < 3 || length(unique(dsub$pct_tumor)) < 2) return(NULL)

      # Try to use pre-computed all-variant regression coefficients
      intercept <- NA_real_
      slope <- NA_real_
      if ("reg_intercept" %in% names(dsub) && "reg_slope" %in% names(dsub)) {
        int_vals <- suppressWarnings(as.numeric(dsub$reg_intercept))
        slp_vals <- suppressWarnings(as.numeric(dsub$reg_slope))
        int_vals <- int_vals[is.finite(int_vals)]
        slp_vals <- slp_vals[is.finite(slp_vals)]
        if (length(int_vals) && length(slp_vals)) {
          intercept <- int_vals[1]
          slope <- slp_vals[1]
        }
      }

      x_grid <- seq(0, 100, length.out = 200)
      if (is.finite(intercept) && is.finite(slope)) {
        # Coefficients are in proportion space (0-1); convert to pct space
        fitted_vals <- (intercept + slope * (x_grid / 100)) * 100
      } else {
        # Fallback: fit on the filtered data
        fit <- tryCatch(
          stats::lm(pct_ref ~ pct_tumor, data = dsub),
          error = function(e) NULL
        )
        if (is.null(fit)) return(NULL)
        fitted_vals <- tryCatch(
          suppressWarnings(stats::predict(fit, newdata = data.frame(pct_tumor = x_grid))),
          error = function(e) NULL
        )
        if (is.null(fitted_vals)) return(NULL)
      }

      data.frame(
        Sample = dsub$Sample[1],
        pct_tumor = x_grid,
        fit = as.numeric(fitted_vals),
        lwr = as.numeric(fitted_vals) - (barrier_use * 100),
        upr = as.numeric(fitted_vals) + (barrier_use * 100),
        stringsAsFactors = FALSE
      )
    })
  )

  # Base plot (unchanged aesthetics; LFC<0 naturally maps to blue)
  p <- ggplot2::ggplot(df, ggplot2::aes(
    x = pct_tumor,
    y = pct_ref,
    color = LFC,
    size  = neglog10p
  )) +
    {
      if (!is.null(pi_band_df) && nrow(pi_band_df) > 0) {
        ggplot2::geom_ribbon(
          data = pi_band_df,
          mapping = ggplot2::aes(x = pct_tumor, ymin = lwr, ymax = upr),
          inherit.aes = FALSE,
          fill = "blue",
          alpha = 0.28
        )
      }
    } +
    ggplot2::geom_point(alpha = 0.5, stroke = 0.2) +
    {
      if (!is.null(pi_band_df) && nrow(pi_band_df) > 0) {
        ggplot2::geom_line(
          data = pi_band_df,
          mapping = ggplot2::aes(x = pct_tumor, y = fit),
          inherit.aes = FALSE,
          color = "blue",
          linewidth = 0.45,
          na.rm = TRUE
        )
      } else {
        ggplot2::geom_smooth(
          mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, group = 1),
          inherit.aes = FALSE,
          method = "lm",
          formula = y ~ x,
          se = FALSE,
          color = "blue",
          linewidth = 0.45,
          na.rm = TRUE
        )
      }
    } +
    ggplot2::scale_x_continuous(limits = c(0, 100),
      breaks = c(0, 10, 25, 50, 75, 100),
      labels = scales::percent_format(scale = 1)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 100),
      breaks = c(0, 10, 25, 50, 75, 100),
      labels = scales::percent_format(scale = 1)
    ) +
    ggplot2::scale_size(name = "-log10(p)", range = c(0.1, 3)) +
    ggplot2::scale_color_gradient2(low = "blue", mid = "gray", high = "red", midpoint = 0,
                          name = "log2 FC\n(tumor/ref)") +
    ggplot2::facet_wrap(ggplot2::vars(Sample), ncol = facet_ncol) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Proportion mutated in tumor cells",
      y = "Proportion mutated in reference cells"
    )

  # Outline tumor-enriched (somatic) points (unchanged)
  if (isTRUE(outline_somatic) && any(df$SomaticFlag, na.rm = TRUE)) {
    p <- p + ggplot2::geom_point(
      data = df[df$SomaticFlag, ],
      mapping = ggplot2::aes(x = pct_tumor, y = pct_ref),
      inherit.aes = FALSE,
      shape = 21, fill = NA, stroke = 0.3, size = 2.9
    )
  }
  if (any(df$VUSFlag, na.rm = TRUE)) {
    p <- p + ggplot2::geom_point(
      data = df[df$VUSFlag & !df$SomaticFlag & !df$LOHFlag, ],
      mapping = ggplot2::aes(x = pct_tumor, y = pct_ref),
      inherit.aes = FALSE,
      shape = 23, fill = "#D9A300", color = "black", stroke = 0.25, size = 2.5, alpha = 0.95
    )
  }

  # Optional labels
  if (isTRUE(label_somatic) && any(df$SomaticFlag, na.rm = TRUE)) {
    label_rows <- df$SomaticFlag & !is.na(df$Label) & df$Label != ""
    if (any(label_rows)) {
      p <- p + ggrepel::geom_text_repel(
        data = df[label_rows, ],
        mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, label = Label),
        inherit.aes = FALSE,
        size = 2.8,
        max.overlaps = label_max_overlaps,
        min.segment.length = 0
      )
    }
  }
  if (isTRUE(label_loh) && any(df$LOHFlag, na.rm = TRUE)) {
    label_rows2 <- df$LOHFlag & !is.na(df$Label) & df$Label != ""
    if (any(label_rows2)) {
      gene_col <- if ("Gene.refGene" %in% names(df)) {
        "Gene.refGene"
      } else if ("Gene.refGene_annovar" %in% names(df)) {
        "Gene.refGene_annovar"
      } else if ("Gene" %in% names(df)) {
        "Gene"
      } else if ("gene_name" %in% names(df)) {
        "gene_name"
      } else {
        NA_character_
      }
      if (!is.na(gene_col)) {
        gene_vec <- as.character(df[[gene_col]])
        gene_pick_all <- vapply(gene_vec, .first_gene, character(1))
        loh_idx <- which(label_rows2)
        gene_pick <- gene_pick_all[loh_idx]
        missing_gene <- is.na(gene_pick) | gene_pick == ""
        if (any(missing_gene)) {
          gene_pick[missing_gene] <- df$Label[loh_idx][missing_gene]
        }
        p_vals <- if ("p_adj" %in% names(df)) {
          suppressWarnings(as.numeric(df$p_adj))
        } else if ("p_value" %in% names(df)) {
          suppressWarnings(as.numeric(df$p_value))
        } else {
          rep(Inf, nrow(df))
        }
        p_vals[!is.finite(p_vals)] <- Inf
        lfc_vals <- if ("LFC" %in% names(df)) {
          suppressWarnings(as.numeric(df$LFC))
        } else {
          rep(Inf, nrow(df))
        }
        lfc_vals[!is.finite(lfc_vals)] <- Inf
        best_idx <- unlist(lapply(split(loh_idx, gene_pick), function(idx) {
          ord <- order(p_vals[idx], lfc_vals[idx], df$Label[idx])
          idx[ord[1]]
        }))
        label_rows2 <- rep(FALSE, nrow(df))
        label_rows2[best_idx] <- TRUE
      }

      p <- p + ggrepel::geom_text_repel(
        data = df[label_rows2, ],
        mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, label = Label),
        inherit.aes = FALSE,
        size = 2.6,
        max.overlaps = label_max_overlaps,
        min.segment.length = 0
      )
    }
  }
  if (any(df$VUSFlag, na.rm = TRUE)) {
    label_rows3 <- df$VUSFlag & !df$SomaticFlag & !df$LOHFlag & !is.na(df$Label) & df$Label != ""
    if (any(label_rows3)) {
      p <- p + ggrepel::geom_text_repel(
        data = df[label_rows3, ],
        mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, label = Label),
        inherit.aes = FALSE,
        size = 2.6,
        max.overlaps = label_max_overlaps,
        min.segment.length = 0
      )
    }
  }

  .vmsg(verbose, "Variant enrichment plot complete.")
  list(plot = p, data = df)
}

# Helper to derive the best available variant ID per row
#' @title Derive variant IDs from rowData
#'
#' @description
#'
#' Choose the best available variant ID per row from `rowData`.
#'
#' @param sce_obj SingleCellExperiment; rowData may include `variant_id`, `ID`,
#'   or `Chr/Start/End/Ref/Alt` columns.
#' @return character vector of variant IDs (length = nrow(sce_obj)).
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
#'     requireNamespace("S4Vectors", quietly = TRUE)) {
#'   sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = matrix(1, 1, 1)),
#'     rowData = S4Vectors::DataFrame(variant_id = "chr1:1:A/T")
#'   )
#'   .variant_ids_from_rowdata(sce)
#' }
#' @export
.variant_ids_from_rowdata <- function(sce_obj) {
  .validate_sce(sce_obj, ".variant_ids_from_rowdata")
  rd <- SummarizedExperiment::rowData(sce_obj)
  vid <- NULL
  if ("variant_id" %in% colnames(rd)) {
    vid <- as.vector(rd[["variant_id"]])
  }
  if (is.null(vid) && all(c("Chr", "Start", "End", "Ref", "Alt") %in% colnames(rd))) {
    chr  <- as.character(rd$Chr)
    start <- as.character(rd$Start)
    end   <- as.character(rd$End)
    ref   <- as.character(rd$Ref)
    alt   <- as.character(rd$Alt)
    vid <- paste(chr, start, end, ref, alt, sep = "_")
  }
  if (is.null(vid) && "ID" %in% colnames(rd)) {
    vid <- as.character(rd$ID)
  } else if (!is.null(vid) && "ID" %in% colnames(rd)) {
    fallback <- as.character(rd$ID)
    missing <- is.na(vid) | vid == ""
    vid[missing] <- fallback[missing]
  }
  if (is.null(vid)) {
    vid <- rownames(rd)
  }
  missing <- is.na(vid) | vid == ""
  if (any(missing)) {
    vid[missing] <- rownames(rd)[missing]
  }
  vid
}

#' @title Process a cohort for somatic/LOH variants
#'
#' @description
#'
#' Run variant classification, generate enrichment plots, and write summary files.
#'
#' @param sce_obj SingleCellExperiment; must contain assays VAF/DP/GQ/NGT and
#'   colData sample/class columns.
#' @param cohort_label character(1); label used in output naming.
#' @param out_dir character(1); output directory for CSV/plots.
#' @param output_prefix character(1) or NULL; output filename prefix.
#' @param sample_col character vector; candidate colData column names for samples.
#' @param class_col character vector; candidate colData column names for classes.
#' @param vaf_assay character vector; candidate assay names for VAF.
#' @param dp_assay character vector; candidate assay names for DP.
#' @param gq_assay character vector; candidate assay names for GQ.
#' @param ngt_assay character vector; candidate assay names for NGT.
#' @param somatic_ratio_threshold numeric(1); somatic ratio threshold used in plotting.
#' @param pvalue_method character(1); p-value test to use ("wilcox" or "fisher").
#' @param write_plots logical(1); whether to write PDF/PNG plots.
#' @param panel character vector or NULL; optional gene list to restrict calls.
#' @param restrict_to_panel logical(1); if TRUE, restrict analysis to `panel` genes.
#' @param loh_panel character vector or NULL; ignored (kept for backwards compatibility).
#' @param panel_config_path character(1) or NULL; ignored (no external panels used).
#' @param verbose logical(1); whether to emit progress messages.
#' @return list with `sce` (updated), `plot` (ggplot), and `csv` (data.frame).
#' @details Writes CSV and plot files to `out_dir`. Adds `rowData(sce_obj)$variant_type`
#'   and `metadata(sce_obj)$variant_type_matrix`.
#' @examples
#' if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
#'   sce_path <- system.file("extdata", "TAP-0000.sce.rds", package = "CellSync")
#'   sce <- readRDS(sce_path)
#'   n_cells <- ncol(SummarizedExperiment::assay(sce, "VAF"))
#'   SummarizedExperiment::colData(sce)$cell_classification <-
#'     rep(c("tumor", "reference"), length.out = n_cells)
#'   process_cohort(sce, cohort_label = "TAP-0000", out_dir = tempdir(), write_plots = FALSE)
#' }
#' @export
process_cohort <- function(
  sce_obj,
  cohort_label,
  out_dir = ".",
  output_prefix = NULL,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2"),
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  gq_assay = c("GQ", "gq"),
  ngt_assay = c("NGT", "ngt"),
  somatic_ratio_threshold = 3,
  pvalue_method = "wilcox",
  write_plots = TRUE,
  panel = NULL,
  restrict_to_panel = FALSE,
  loh_panel = NULL,
  panel_config_path = NULL,
  verbose = TRUE
) {
  .require_pkgs(c("SingleCellExperiment", "ggplot2", "patchwork", "ggrepel", "scales"), attach = TRUE)
  .validate_sce(sce_obj, "process_cohort")
  .validate_character_scalar(cohort_label, "cohort_label")
  .validate_character_scalar(out_dir, "out_dir")
  .validate_character_vec(sample_col, "sample_col")
  .validate_character_vec(class_col, "class_col")
  .validate_character_vec(vaf_assay, "vaf_assay")
  .validate_character_vec(dp_assay, "dp_assay")
  .validate_character_vec(gq_assay, "gq_assay")
  .validate_character_vec(ngt_assay, "ngt_assay")
  .validate_numeric_scalar(somatic_ratio_threshold, "somatic_ratio_threshold", min = 0)
  .validate_character_scalar(pvalue_method, "pvalue_method")
  .validate_logical_scalar(write_plots, "write_plots")
  if (!is.null(panel)) .validate_character_vec(panel, "panel", allow_empty = TRUE)
  .validate_logical_scalar(restrict_to_panel, "restrict_to_panel")
  if (!is.null(loh_panel)) .validate_character_vec(loh_panel, "loh_panel", allow_empty = TRUE)
  if (!is.null(panel_config_path)) .validate_character_scalar(panel_config_path, "panel_config_path")
  .validate_logical_scalar(verbose, "verbose")
  pvalue_method <- match.arg(pvalue_method, choices = c("wilcox", "fisher"))
  verbose <- .get_verbose(verbose)
  .vmsg(verbose, "Processing cohort...")

  sample_col <- .resolve_colname(SummarizedExperiment::colData(sce_obj), sample_col)
  class_col <- .resolve_colname(SummarizedExperiment::colData(sce_obj), class_col)
  vaf_assay <- .resolve_assay_name(sce_obj, vaf_assay)
  dp_assay  <- .resolve_assay_name(sce_obj, dp_assay)
  gq_assay  <- .resolve_assay_name(sce_obj, gq_assay)
  ngt_assay <- .resolve_assay_name(sce_obj, ngt_assay)

  valid_cells <- !is.na(SummarizedExperiment::colData(sce_obj)[[sample_col]])
  if (!any(valid_cells)) {
    stop(sprintf("No cells retained for cohort %s after removing NA samples.", cohort_label))
  }
  sce_use <- sce_obj[, valid_cells, drop = FALSE]

  if (is.null(output_prefix) || !nzchar(output_prefix)) {
    output_prefix <- paste0("variants_cohort", cohort_label)
  }
  out_dir <- .ensure_out_dir(out_dir)
  output_prefix <- file.path(out_dir, output_prefix)

  res <- classify_variants_and_collect(
    sce = sce_use,
    sample_col = sample_col,
    class_col  = class_col,
    vaf_assay  = vaf_assay, dp_assay = dp_assay, gq_assay = gq_assay, ngt_assay = ngt_assay,
    dp.threshold = 0, gq.threshold = 0, vaf.threshold = 0,
    malignant.prop.threshold = 0.00, non.malignant.prop.threshold = 0.10,
    somatic_ratio_threshold = somatic_ratio_threshold, diff.threshold = 0.01,
    dp.tumor.min = 0, dp.ref.min = 0,
    min_mut_cells_tumor = 5, min_mut_cells_ref = 5,
    n_min_per_group = 20, q_main = 0.01, q_relaxed = 0.01,
    pvalue_method = pvalue_method,
    panel = panel,
    restrict_to_panel = restrict_to_panel,
    loh_panel = loh_panel,
    panel_config_path = panel_config_path,
    verbose = verbose
  )

  out <- make_variant_enrichment_plot(
    res$plot.df,
    somatic_ratio_threshold = somatic_ratio_threshold,
    label_somatic = TRUE,
    facet_ncol = 6,
    loh_panel = loh_panel,
    panel_config_path = panel_config_path,
    verbose = verbose
  )

  df <- out$data
  variant_df <- df[df$SomaticFlag | df$LOHFlag, , drop = FALSE]

  rd <- SummarizedExperiment::rowData(sce_use)
  variant_ids <- .variant_ids_from_rowdata(sce_use)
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

  # ---- LOH: collapse to one row per gene (best p_adj, then most negative LFC) ----
  loh_mask <- toupper(variant_df$Category) == "LOH"
  if (any(loh_mask)) {
    gene_col <- if ("Gene.refGene" %in% colnames(variant_df)) {
      "Gene.refGene"
    } else if ("Gene" %in% colnames(variant_df)) {
      "Gene"
    } else {
      NA_character_
    }
    if (!is.na(gene_col)) {
      loh_df <- variant_df[loh_mask, , drop = FALSE]
      gene_raw <- as.character(loh_df[[gene_col]])
      pick_gene <- function(x) {
        if (is.na(x) || x == "") return(NA_character_)
        parts <- strsplit(x, ";", fixed = TRUE)[[1]]
        parts <- trimws(parts)
        parts <- parts[nzchar(parts)]
        if (!length(parts)) return(NA_character_)
        parts[1]
      }
      gene_pick <- vapply(gene_raw, .first_gene, character(1))
      missing_gene <- is.na(gene_pick) | gene_pick == ""
      if (any(missing_gene)) {
        gene_pick[missing_gene] <- loh_df$variant_id[missing_gene]
      }
      loh_df$.__gene__ <- gene_pick

      p_vals <- if ("p_adj" %in% colnames(loh_df)) {
        suppressWarnings(as.numeric(loh_df$p_adj))
      } else if ("p_value" %in% colnames(loh_df)) {
        suppressWarnings(as.numeric(loh_df$p_value))
      } else {
        rep(Inf, nrow(loh_df))
      }
      p_vals[!is.finite(p_vals)] <- Inf
      lfc_vals <- if ("LFC" %in% colnames(loh_df)) {
        suppressWarnings(as.numeric(loh_df$LFC))
      } else {
        rep(Inf, nrow(loh_df))
      }
      lfc_vals[!is.finite(lfc_vals)] <- Inf

      best_idx <- unlist(lapply(split(seq_len(nrow(loh_df)), loh_df$.__gene__), function(idx) {
        ord <- order(p_vals[idx], lfc_vals[idx], loh_df$variant_id[idx])
        idx[ord[1]]
      }))

      loh_keep <- loh_df[best_idx, , drop = FALSE]
      variant_df <- rbind(variant_df[!loh_mask, , drop = FALSE], loh_keep)
    }
  }

  out_csv <- subset(variant_df,
    select = c(
      variant_id,
      Gene.refGene, Sample,
      malignant_proportion, non_malignant_proportion,
      LFC, neglog10p, p_value, p_adj, Category
    )
  )

  write.csv(out_csv, paste0(output_prefix, ".csv"), row.names = FALSE)

  if (isTRUE(write_plots)) {
    dims <- .cap_plot_dims(12, 8)
    ggplot2::ggsave(
      filename = paste0(output_prefix, ".pdf"),
      plot   = out$plot,
      width  = dims$width, height = dims$height, units = "in"
    )

    ggplot2::ggsave(
      filename = paste0(output_prefix, ".png"),
      plot   = out$plot,
      width  = dims$width, height = dims$height, units = "in"
    )
  }

  SummarizedExperiment::rowData(sce_obj)$variant_type <- ifelse(
    apply(res$variant.type.mat, 1, function(x) any(x == "somatic")),
    "Somatic", "Germline"
  )
  S4Vectors::metadata(sce_obj)$variant_type_matrix <- res$variant.type.mat

  .vmsg(verbose, "Cohort processing complete.")
  list(
    sce = sce_obj,
    plot = out$plot,
    csv = out_csv
  )
}
