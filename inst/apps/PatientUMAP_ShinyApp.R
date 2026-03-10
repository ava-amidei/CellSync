suppressPackageStartupMessages({
  library(shiny)
  library(SingleCellExperiment)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(purrr)
  library(stringr)
  library(scales)
  library(uwot)
  library(matrixStats)
  library(tibble)
  library(FNN)
  library(igraph)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ------------------------ LIGHT CONFIG ------------------------
DEFAULT_SCE_PATH <- ""  # leave blank; paste a path in the UI
UMAP_METRIC_CHOICES <- c("euclidean", "manhattan", "cosine", "correlation", "hamming", "chebyshev")

ASSAY_CHOICES <- c(
  "Variant allele frequency (VAF)" = "vaf",
  "VDJ counts" = "vdj",
  # ---- Renamed this to clarify it's the UMAP feature family, not the burden metric
  "CNV (uses selected CNV signal)" = "cnv",
  "Non-synonymous variants (VAF)" = "nonsyn",
  "Protein (selected assay; optional z-score)" = "protein",
  "Auto-detect best available" = "auto"
)

NON_SYN_LEVELS <- c(
  "nonsynonymous SNV", "frameshift deletion", "frameshift insertion",
  "nonframeshift deletion", "nonframeshift insertion", "stopgain", "stoploss",
  "startloss"
)

PATIENT_COL_TAG <- ".analysis_patient_id"
COHORT_COL_TAG  <- ".analysis_cohort_tag"

# commonly used FISH regions (optional overlay)
marker_lookup <- tibble::tribble(
  ~marker,   ~chrom,  ~start,    ~end,
  "CKS1B",  "chr1", 149500000, 150500000,
  "CDKN2C", "chr1",  51000000,  52500000,
  "CCND1",  "chr11", 68800000,  70200000,
  "FGFR3",  "chr4",   1700000,   2000000,
  "MAF",    "chr16",  79500000,  80300000,
  "MAFB",   "chr20",  41200000,  42500000,
  "TP53",   "chr17",   7300000,   7800000,
  "D13S319","chr13", 48000000,  52000000,
  "LAMP1",  "chr13", 48000000,  52000000,
  "CDKN2",  "chr9",  21900000,  22300000
)

FISH_COLUMN_MAP <- c(
  "del17p" = "TP53",
  "17pdel" = "TP53",
  "tp53del" = "TP53",
  "x1q" = "CKS1B",
  "1q" = "CKS1B",
  "1qamp" = "CKS1B",
  "1qplus" = "CKS1B",
  "1qgain" = "CKS1B",
  "del13q" = "D13S319",
  "13qdel" = "D13S319",
  "d13s319" = "D13S319"
)

# ------------------------ FLEXIBLE LOADING ------------------------
is_sce <- function(x) inherits(x, "SingleCellExperiment")

extract_sces_from_list <- function(x) {
  if (is_sce(x)) return(list(SCE = x))
  if (is.list(x)) {
    cand <- x[ vapply(x, is_sce, logical(1)) ]
    if (length(cand)) {
      nm <- names(cand)
      if (is.null(nm) || any(nm == "" | is.na(nm))) {
        names(cand) <- paste0("SCE_", seq_along(cand))
      }
      return(cand)
    }
  }
  list()
}

load_any_sce <- function(path) {
  if (!file.exists(path)) stop(sprintf("File not found: %s", path))
  ext <- tools::file_ext(path)
  env <- new.env(parent = emptyenv())

  objs <- if (tolower(ext) %in% c("rda","rdata")) {
    load(path, envir = env)
  } else if (tolower(ext) == "rds") {
    obj <- readRDS(path)
    assign(".__rds_object__.", obj, envir = env)
    ".__rds_object__."
  } else {
    stop("Unsupported file type. Use .rda/.RData or .rds")
  }

  found <- list()
  for (nm in objs) {
    obj <- get(nm, envir = env)
    found <- c(found, extract_sces_from_list(obj))
  }

  if (!length(found)) stop("No SingleCellExperiment objects found in file.")

  nm <- names(found)
  dup <- duplicated(nm)
  if (any(dup)) {
    for (i in which(dup)) nm[i] <- paste0(nm[i], "_", i)
    names(found) <- nm
  }

  found
}

# ------------------------ HELPER DISCOVERY ------------------------
find_altExp_case_insensitive <- function(sce, candidates) {
  alts <- SingleCellExperiment::altExpNames(sce)
  if (length(alts) == 0) return(NULL)
  for (cand in candidates) {
    hit <- alts[ tolower(alts) == tolower(cand) ]
    if (length(hit)) return(SingleCellExperiment::altExp(sce, hit[1]))
  }
  for (cand in candidates) {
    hit <- alts[ grepl(cand, alts, ignore.case = TRUE) ]
    if (length(hit)) return(SingleCellExperiment::altExp(sce, hit[1]))
  }
  NULL
}

find_assay_case_insensitive <- function(se, candidates) {
  an <- SummarizedExperiment::assayNames(se)
  if (!length(an)) return(NULL)
  candidates <- as.character(candidates %||% character(0))
  candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])
  if (!length(candidates)) return(NULL)
  for (cand in candidates) {
    hit <- an[tolower(an) == tolower(cand)]
    if (length(hit)) return(hit[1])
  }
  NULL
}

protein_assay_candidates <- function(pref = "auto") {
  pref <- tolower(as.character(pref %||% "auto"))
  if (!pref %in% c("auto", "dsb", "clr")) pref <- "auto"
  if (pref == "dsb") {
    return(c("dsb", "clr", "logcounts", "counts", "Protein"))
  }
  if (pref == "clr") {
    return(c("clr", "dsb", "logcounts", "counts", "Protein"))
  }
  c("dsb", "clr", "logcounts", "counts", "Protein")
}

first_numeric_assay <- function(sce) {
  an <- SummarizedExperiment::assayNames(sce)
  prefs <- c("logcounts", "counts", "exprs", "normcounts")
  for (p in prefs) if (p %in% an) return(SummarizedExperiment::assay(sce, p))
  for (nm in an) {
    m <- SummarizedExperiment::assay(sce, nm)
    if (is.matrix(m) || inherits(m, "Matrix")) {
      storage.mode(m) <- "numeric"
      return(m)
    }
  }
  NULL
}

patient_vector <- function(sce) {
  for (nm in c("PPID","patient","Patient","PPID_std",
               "Sample","Sample_ID","SampleID","Specimen.Label","Subject","Donor")) {
    if (nm %in% colnames(SummarizedExperiment::colData(sce))) {
      return(as.character(SummarizedExperiment::colData(sce)[[nm]]))
    }
  }
  rep("Patient_1", ncol(sce))
}

to_numeric_matrix <- function(mat) {
  if (is.null(mat)) return(NULL)
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  mat
}

finalize_feature_matrix <- function(mat, feature_names = NULL) {
  mat <- to_numeric_matrix(mat)
  if (is.null(mat)) stop("Feature matrix is NULL.")
  if (!nrow(mat)) stop("No cells available after filtering.")
  mat[!is.finite(mat)] <- 0
  if (is.null(feature_names) || length(feature_names) != ncol(mat)) {
    feature_names <- colnames(mat)
  }
  if (is.null(feature_names) || length(feature_names) != ncol(mat)) {
    feature_names <- paste0("feature_", seq_len(ncol(mat)))
  }
  if (!ncol(mat)) {
    mat <- matrix(0, nrow = nrow(mat), ncol = 1)
    feature_names <- "feature_1"
  }
  if (ncol(mat) == 1) {
    jitter <- rnorm(nrow(mat), sd = 1e-6)
    mat <- cbind(mat, mat[,1] + jitter)
    feature_names <- c(feature_names, paste0(feature_names[1], "_jitter"))
  }
  colnames(mat) <- feature_names
  list(matrix = mat, feature_names = feature_names)
}

non_synonymous_counts <- function(sce_sub) {
  exonic <- SummarizedExperiment::rowData(sce_sub)$ExonicFunc.refGene
  idx <- which(exonic %in% NON_SYN_LEVELS)
  if (!length(idx)) return(rep(0, ncol(sce_sub)))
  vaf_assay <- find_assay_case_insensitive(sce_sub, c("vaf"))
  if (is.null(vaf_assay)) return(rep(0, ncol(sce_sub)))
  dp_assay <- find_assay_case_insensitive(sce_sub, c("dp"))
  vaf <- SummarizedExperiment::assay(sce_sub, vaf_assay)[idx, , drop = FALSE]
  dp  <- if (!is.null(dp_assay)) SummarizedExperiment::assay(sce_sub, dp_assay)[idx, , drop = FALSE] else NULL
  if (!is.matrix(vaf)) vaf <- as.matrix(vaf)
  mask <- vaf >= 0.05
  if (!is.null(dp)) {
    if (!is.matrix(dp)) dp <- as.matrix(dp)
    mask <- mask & (dp >= 10)
  }
  colSums(mask, na.rm = TRUE)
}

# ------------------------ CNV HELPERS (NEW/UPDATED) ------------------------

# pick CNV assay by preference; falls back gracefully
get_cnv_assay_name <- function(cnv_alt, pref = c("auto","copy_number","log2ratio","counts")) {
  pref <- match.arg(pref)
  an <- SummarizedExperiment::assayNames(cnv_alt)
  if (pref == "auto") {
    if ("copy_number" %in% an) return("copy_number")
    if ("log2ratio" %in% an)   return("log2ratio")
    if ("counts" %in% an)      return("counts")
    return(an[1])
  }
  if (pref %in% an) return(pref)
  # try common synonyms
  if (pref == "copy_number") {
    alt <- c("relative_ploidy","cn","CN","copy")
    hit <- alt[alt %in% an]; if (length(hit)) return(hit[1])
  }
  if (pref == "log2ratio") {
    alt <- c("log2","log2r","logratio")
    hit <- alt[alt %in% an]; if (length(hit)) return(hit[1])
  }
  if (pref == "counts") {
    alt <- c("count","rawcounts")
    hit <- alt[alt %in% an]; if (length(hit)) return(hit[1])
  }
  an[1]
}

# convert any CNV signal to copy-number scale when needed
cnv_to_copynum <- function(mat, signal = c("copy_number","log2ratio","counts")) {
  signal <- match.arg(signal)
  mat <- to_numeric_matrix(mat)
  if (signal == "copy_number") return(mat)
  if (signal == "log2ratio") {
    # CN = 2 * 2^(log2ratio)
    return(2 * (2^mat))
  }
  # counts: leave as-is; often not ideal for CNV burden, but supported
  mat
}

# get a CNV matrix by preference (+ returns which signal was used)
get_cnv_matrix <- function(sce_sub, signal_pref = "auto") {
  cnv <- find_altExp_case_insensitive(sce_sub, c("CNV","cnv","CopyNumber","copy"))
  if (is.null(cnv)) return(list(mat = NULL, signal = NA_character_))
  aname <- get_cnv_assay_name(cnv, signal_pref)
  mat <- SummarizedExperiment::assay(cnv, aname)
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  list(mat = mat, signal = aname)
}

# CNV burden metrics (cell-wise)
# - "mad": mean(abs(CN - 2))  [robust and intuitive for MM]
# - "frac_alt": mean(|log2| > 0.2)
# - "mean_abs_log2": mean(|log2|)
cnv_burden_vec <- function(sce_sub, signal_pref = "auto", burden = c("mad","frac_alt","mean_abs_log2")) {
  burden <- match.arg(burden)
  got <- get_cnv_matrix(sce_sub, signal_pref)
  if (is.null(got$mat)) return(rep(NA_real_, ncol(sce_sub)))
  mat <- got$mat
  used_signal <- ifelse(is.na(got$signal), "copy_number", got$signal)

  # compute log2ratio view if needed
  as_log2 <- function(M, signal) {
    M <- to_numeric_matrix(M)
    if (signal == "log2ratio") return(M)
    if (signal == "copy_number") return(log2(pmax(M, .Machine$double.eps) / 2))
    if (signal == "counts") {
      # counts -> treat as approximate copy; convert to log2 around median*? fallback to centered log2
      center <- matrixStats::rowMedians(M, na.rm = TRUE)
      L2 <- log2(sweep(M, 1, pmax(center, .Machine$double.eps), "/"))
      return(L2)
    }
    M
  }

  if (burden == "mad") {
    cn <- cnv_to_copynum(mat, ifelse(used_signal %in% c("copy_number","log2ratio","counts"), used_signal, "copy_number"))
    return(apply(cn, 2L, function(x) mean(abs(x - 2), na.rm = TRUE)))
  } else if (burden == "frac_alt") {
    l2 <- as_log2(mat, used_signal)
    return(apply(l2, 2L, function(x) mean(abs(x) > 0.2, na.rm = TRUE)))
  } else { # mean_abs_log2
    l2 <- as_log2(mat, used_signal)
    return(apply(l2, 2L, function(x) mean(abs(x), na.rm = TRUE)))
  }
}

# ------------------------ FEATURE BUILD (LENIENT) ------------------------
build_feature_matrix <- function(
  sce_sub,
  choice,
  min_cells = 5L,
  cnv_signal_pref = "auto",
  protein_assay_pref = "auto",
  protein_zscore = TRUE
) {
  valid <- unname(ASSAY_CHOICES)
  choice <- match.arg(choice, valid)
  notes <- character()
  protein_assay_pref <- tolower(as.character(protein_assay_pref %||% "auto"))
  if (!protein_assay_pref %in% c("auto", "dsb", "clr")) protein_assay_pref <- "auto"
  protein_zscore <- isTRUE(protein_zscore)

  if (ncol(sce_sub) < 2L) stop("Need at least two cells to compute a UMAP embedding.")

  build_from_vaf <- function() {
    vaf_assay <- find_assay_case_insensitive(sce_sub, c("vaf"))
    if (is.null(vaf_assay)) return(NULL)
    vaf <- to_numeric_matrix(SummarizedExperiment::assay(sce_sub, vaf_assay))
    keep <- which(rowSums(vaf >= 0.05, na.rm = TRUE) >= min_cells)
    if (!length(keep)) {
      ordering <- order(rowSums(vaf, na.rm = TRUE), decreasing = TRUE)
      keep <- head(ordering, n = min(500L, length(ordering)))
      notes <<- c(notes, "VAF: using top variants by total VAF; none met the minimum cell threshold.")
    }
    feat <- t(vaf[keep, , drop = FALSE])
    fn <- rownames(vaf)[keep] %||% paste0("variant_", seq_along(keep))
    list(mat = feat, names = fn)
  }

  build_from_vdj <- function() {
    vdj <- find_altExp_case_insensitive(sce_sub, c("VDJ","adt_vdj","BCR","TCR"))
    if (is.null(vdj)) return(NULL)
    counts <- SummarizedExperiment::assay(vdj, if ("counts" %in% SummarizedExperiment::assayNames(vdj)) "counts" else SummarizedExperiment::assayNames(vdj)[1])
    counts <- to_numeric_matrix(counts)
    keep <- which(rowSums(counts > 0, na.rm = TRUE) >= min_cells)
    if (!length(keep)) {
      ordering <- order(rowSums(counts, na.rm = TRUE), decreasing = TRUE)
      keep <- head(ordering, n = min(500L, length(ordering)))
      notes <<- c(notes, "VDJ: using top rows by total count; none met min-cells threshold.")
    }
    feat <- t(log1p(counts[keep, , drop = FALSE]))
    feat <- to_numeric_matrix(scale(feat))
    feat[!is.finite(feat)] <- 0
    fn <- rownames(counts)[keep] %||% paste0("vdj_", seq_along(keep))
    list(mat = feat, names = fn)
  }

  # ---- UPDATED: respects cnv_signal_pref and is stricter about informative segments
  build_from_cnv <- function() {
    got <- get_cnv_matrix(sce_sub, cnv_signal_pref)
    cn_mat_raw <- got$mat
    if (is.null(cn_mat_raw)) return(NULL)

    # For UMAP signal, prefer centered/scaled features
    # Use copy-number centered at 2 if possible; otherwise z-score rows.
    used_signal <- got$signal
    if (used_signal == "log2ratio") {
      X <- to_numeric_matrix(cn_mat_raw)
    } else {
      # convert to copy-number space then center around 2
      cn <- cnv_to_copynum(cn_mat_raw, used_signal)
      X <- cn - 2
    }

    # keep informative segments
    row_dev <- matrixStats::rowSds(X, na.rm = TRUE)
    keep <- which(row_dev > 0)
    if (!length(keep)) {
      # fallback: take the 2000 most variable rows
      ordering <- order(row_dev, decreasing = TRUE)
      keep <- head(ordering, n = min(2000L, nrow(X)))
      notes <<- c(notes, "CNV: zero-variance rows; using top by variability.")
    }
    Xsel <- t(X[keep, , drop = FALSE])
    Xsel <- to_numeric_matrix(scale(Xsel)); Xsel[!is.finite(Xsel)] <- 0
    fn <- rownames(cn_mat_raw)[keep] %||% paste0("cnv_", seq_along(keep))
    list(mat = Xsel, names = fn)
  }

  build_from_nonsyn <- function() {
    vaf_assay <- find_assay_case_insensitive(sce_sub, c("vaf"))
    if (is.null(vaf_assay)) return(NULL)
    vaf <- to_numeric_matrix(SummarizedExperiment::assay(sce_sub, vaf_assay))
    row_meta <- as.data.frame(SummarizedExperiment::rowData(sce_sub))
    idx <- if ("ExonicFunc.refGene" %in% names(row_meta)) {
      which(row_meta$ExonicFunc.refGene %in% NON_SYN_LEVELS)
    } else integer()
    feat_list <- list(); fn <- character()
    if (length(idx)) {
      sub_vaf <- vaf[idx, , drop = FALSE]
      keep <- which(rowSums(sub_vaf >= 0.05, na.rm = TRUE) >= min_cells)
      if (!length(keep)) {
        ordering <- order(rowSums(sub_vaf, na.rm = TRUE), decreasing = TRUE)
        keep <- head(ordering, n = min(200L, length(ordering)))
        notes <<- c(notes, "Non-syn: using top variants by total VAF; none met min-cells.")
      }
      feat_list[[length(feat_list)+1L]] <- t(sub_vaf[keep, , drop = FALSE])
      fn <- c(fn, rownames(sub_vaf)[keep] %||% paste0("nonsyn_", seq_along(keep)))
    } else {
      notes <<- c(notes, "Non-syn: no annotated non-syn rows; using per-cell counts only.")
    }
    base_counts <- non_synonymous_counts(sce_sub)
    feat_list[[length(feat_list)+1L]] <- matrix(base_counts, ncol = 1L, dimnames = list(NULL, "non_synonymous_count"))
    feat <- Reduce(cbind, feat_list); feat[!is.finite(feat)] <- 0
    list(mat = feat, names = c(fn, "non_synonymous_count"))
  }

  build_from_protein <- function() {
    prot <- find_altExp_case_insensitive(sce_sub, c("Protein","ADT","CITE","protein"))
    if (is.null(prot)) return(NULL)
    assay_name <- find_assay_case_insensitive(prot, protein_assay_candidates(protein_assay_pref))
    if (is.null(assay_name)) assay_name <- SummarizedExperiment::assayNames(prot)[1]
    notes <<- c(notes, sprintf("Protein UMAP used assay '%s'.", assay_name))
    notes <<- c(notes, sprintf("Protein features z-scored: %s.", if (protein_zscore) "yes" else "no"))
    if (protein_assay_pref %in% c("dsb", "clr") && tolower(assay_name) != protein_assay_pref) {
      notes <<- c(notes, sprintf("Protein assay '%s' unavailable; using '%s'.", protein_assay_pref, assay_name))
    }
    mat_raw <- to_numeric_matrix(SummarizedExperiment::assay(prot, assay_name))
    if (is.null(mat_raw)) return(NULL)
    mat_raw[!is.finite(mat_raw)] <- NA_real_
    sd_raw <- matrixStats::rowSds(mat_raw, na.rm = TRUE)
    keep <- which(sd_raw > .Machine$double.eps)
    if (!length(keep)) {
      keep <- seq_len(min(30L, nrow(mat_raw)))
      notes <<- c(notes, "Protein: zero variance; using first available markers.")
    }
    mat_sel <- mat_raw[keep, , drop = FALSE]
    if (protein_zscore) {
      means <- matrixStats::rowMeans2(mat_sel, na.rm = TRUE)
      sds   <- matrixStats::rowSds(mat_sel, na.rm = TRUE)
      mat_centered <- sweep(mat_sel, 1, means, "-")
      mat_proc <- sweep(mat_centered, 1, sds, "/")
    } else {
      mat_proc <- mat_sel
    }
    mat_proc[!is.finite(mat_proc)] <- 0
    feat <- t(mat_proc)
    fn <- rownames(mat_sel) %||% paste0("protein_", seq_along(keep))
    list(mat = feat, names = fn)
  }

  build_from_auto <- function() {
    for (fn in list(build_from_vaf, build_from_cnv, build_from_protein, build_from_vdj)) {
      res <- try(fn(), silent = TRUE)
      if (!inherits(res, "try-error") && !is.null(res)) {
        notes <<- c(notes, "Auto: selected first available informative assay.")
        return(res)
      }
    }
    any_mat <- first_numeric_assay(sce_sub)
    if (is.null(any_mat)) stop("Auto-detect: no numeric assay found to build UMAP.")
    feat <- t(any_mat)
    list(mat = feat, names = colnames(any_mat) %||% paste0("feat_", seq_len(ncol(any_mat))))
  }

  res <- switch(choice,
    vaf     = build_from_vaf(),
    vdj     = build_from_vdj(),
    cnv     = build_from_cnv(),  # <-- uses cnv_signal_pref internally
    nonsyn  = build_from_nonsyn(),
    protein = build_from_protein(),
    auto    = build_from_auto()
  )

  if (is.null(res)) {
    notes <- c(notes, sprintf("Requested assay '%s' unavailable; falling back to auto-detect.", choice))
    res <- build_from_auto()
  }

  finalized <- finalize_feature_matrix(res$mat, res$names)
  list(matrix = finalized$matrix, features = finalized$feature_names, note = notes)
}

compute_umap_embedding <- function(sce_sub, config) {
  feat <- build_feature_matrix(
    sce_sub,
    config$assay,
    config$min_cells,
    cnv_signal_pref = config$cnv_signal,
    protein_assay_pref = config$protein_assay,
    protein_zscore = config$protein_zscore
  )
  mat <- feat$matrix
  base_mat <- mat
  min_dist <- config$min_dist %||% 0.3
  metric <- config$metric %||% "euclidean"
  nn_target <- config$n_neighbors %||% 20L
  nn <- min(max(2L, nn_target), max(2L, nrow(mat) - 1L))
  notes <- feat$note
  if (nn != nn_target) notes <- c(notes, sprintf("Adjusted n_neighbors to %d based on cell count.", nn))

  pca_components <- config$pca_components %||% 0L
  if (!is.finite(pca_components) || pca_components <= 0L) pca_components <- 0L
  if (pca_components > 0L && ncol(mat) > 1) {
    rank <- max(1L, min(pca_components, ncol(mat), nrow(mat) - 1L))
    pca_res <- tryCatch(stats::prcomp(mat, center = TRUE, scale. = TRUE, rank. = rank),
                        error = function(e) NULL)
    if (!is.null(pca_res) && !is.null(pca_res$x)) {
      mat <- pca_res$x[, seq_len(rank), drop = FALSE]
      notes <- c(notes, sprintf("Applied PCA reduction (%d components).", ncol(mat)))
    } else {
      notes <- c(notes, "PCA step failed; using original feature matrix.")
    }
  }

  seed <- config$seed %||% 42L
  set.seed(seed)
  coords <- tryCatch(
    uwot::umap(mat, n_neighbors = nn, min_dist = min_dist, metric = metric,
              n_components = 2, verbose = FALSE, ret_model = FALSE),
    error = function(e) stop(sprintf("UMAP failed: %s", conditionMessage(e)))
  )
  list(
    coords = coords,
    feature_matrix = mat,
    raw_feature_matrix = base_mat,
    notes = notes,
    feature_names = feat$features
  )
}

compute_louvain_clusters <- function(umap_coords, seed = 42L, dist_quantile = 0.3) {
  U <- as.matrix(umap_coords)
  n <- nrow(U)
  if (n <= 2L || ncol(U) == 0L) return(factor(rep("cluster_1", n)))
  dist_mat <- as.matrix(stats::dist(U))
  dist_vals <- dist_mat[upper.tri(dist_mat)]
  dist_vals <- dist_vals[is.finite(dist_vals) & dist_vals > 0]
  if (!length(dist_vals)) return(factor(rep("cluster_1", n)))
  cutoff <- stats::quantile(dist_vals, probs = dist_quantile, na.rm = TRUE)
  if (!is.finite(cutoff) || cutoff <= 0) cutoff <- stats::median(dist_vals, na.rm = TRUE)
  edge_idx <- which(dist_mat <= cutoff & upper.tri(dist_mat), arr.ind = TRUE)
  if (!nrow(edge_idx)) {
    nearest <- which(dist_mat == min(dist_mat[upper.tri(dist_mat)], na.rm = TRUE), arr.ind = TRUE)
    edge_idx <- nearest[1, , drop = FALSE]
  }
  vertices <- as.character(seq_len(n))
  edge_names <- cbind(as.character(edge_idx[,1]), as.character(edge_idx[,2]))
  g <- igraph::graph_from_edgelist(edge_names, directed = FALSE)
  missing_vertices <- setdiff(vertices, igraph::V(g)$name)
  if (length(missing_vertices)) {
    g <- igraph::add_vertices(g, nv = length(missing_vertices), name = missing_vertices)
  }
  if (igraph::gsize(g) == 0) {
    return(factor(paste0("cluster_", seq_len(n))))
  }
  igraph::E(g)$weight <- exp(-dist_mat[cbind(edge_idx[,1], edge_idx[,2])])
  set.seed(seed)
  community <- igraph::cluster_louvain(g, weights = igraph::E(g)$weight)
  membership <- igraph::membership(community)
  cl_vec <- as.integer(membership[vertices])
  missing <- which(is.na(cl_vec))
  if (length(missing)) {
    cl_vec[missing] <- max(cl_vec, na.rm = TRUE) + seq_len(length(missing))
  }
  cluster_ids <- sort(unique(cl_vec))
  means <- sapply(cluster_ids, function(k) mean(U[cl_vec == k, 1], na.rm = TRUE))
  order_map <- setNames(rank(means, ties.method = "first"), cluster_ids)
  factor(paste0("cluster_", order_map[as.character(cl_vec)]))
}

compute_knn_clusters <- function(feature_matrix, umap_coords, k = 20L) {
  if (!is.matrix(feature_matrix)) feature_matrix <- as.matrix(feature_matrix)
  feat <- scale(feature_matrix); feat[!is.finite(feat)] <- 0
  pcs <- tryCatch(stats::prcomp(feat, center = TRUE, scale. = TRUE,
                                rank. = min(30L, max(2, ncol(feat)-1)))$x,
                  error = function(e) feat)
  pcs[!is.finite(pcs)] <- 0
  k <- max(2L, min(k, nrow(pcs)-1L))
  nn <- FNN::get.knn(pcs, k = k)
  edges <- cbind(rep(seq_len(nrow(pcs)), each = k), as.vector(nn$nn.index))
  g <- igraph::graph_from_edgelist(edges, directed = FALSE)
  g <- igraph::simplify(g)
  set.seed(42L)
  cl <- igraph::cluster_louvain(g)$membership
  clu_mean <- tapply(umap_coords[,1], cl, mean)
  order_map <- rank(clu_mean, ties.method = "first")
  factor(paste0("cluster_", order_map[as.character(cl)]))
}

compute_leiden_clusters <- function(
  feature_matrix,
  k = 20L,
  seed = 42L,
  resolution = 1.0,
  objective = c("CPM", "modularity"),
  use_pca = TRUE,
  pca_components = 30L,
  n_iterations = -1L,
  umap_n_neighbors = 20L,
  umap_min_dist = 0.3,
  umap_metric = "euclidean"
) {
  if (!is.matrix(feature_matrix)) feature_matrix <- as.matrix(feature_matrix)
  n <- nrow(feature_matrix)
  if (n <= 2L || ncol(feature_matrix) == 0L) {
    return(list(
      cluster = factor(rep("cluster_1", n)),
      embedding = cbind(rep(0, n), rep(0, n)),
      used_k = max(1L, min(as.integer(k), max(1L, n - 1L))),
      used_umap_n_neighbors = max(1L, min(as.integer(umap_n_neighbors), max(1L, n - 1L)))
    ))
  }

  objective <- match.arg(objective)
  X <- scale(feature_matrix)
  X[!is.finite(X)] <- 0
  emb <- X

  if (isTRUE(use_pca) && ncol(X) > 1L && n > 2L) {
    rank <- max(2L, min(as.integer(pca_components), ncol(X), n - 1L))
    pca_res <- tryCatch(
      stats::prcomp(X, center = TRUE, scale. = TRUE, rank. = rank),
      error = function(e) NULL
    )
    if (!is.null(pca_res) && !is.null(pca_res$x)) {
      emb <- pca_res$x[, seq_len(rank), drop = FALSE]
    }
  }

  used_umap_n_neighbors <- max(2L, min(as.integer(umap_n_neighbors), n - 1L))
  set.seed(seed)
  umap_emb <- tryCatch(
    uwot::umap(
      emb,
      n_neighbors = used_umap_n_neighbors,
      min_dist = as.numeric(umap_min_dist),
      metric = as.character(umap_metric),
      n_components = 2,
      verbose = FALSE,
      ret_model = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(umap_emb)) {
    if (ncol(emb) >= 2L) {
      umap_emb <- emb[, 1:2, drop = FALSE]
    } else {
      umap_emb <- cbind(emb[, 1], rep(0, n))
    }
  }
  umap_emb <- as.matrix(umap_emb)
  if (ncol(umap_emb) < 2L) umap_emb <- cbind(umap_emb, 0)

  used_k <- max(2L, min(as.integer(k), n - 1L))
  nn <- FNN::get.knn(umap_emb, k = used_k)
  edge_df <- data.frame(
    from = as.character(rep(seq_len(n), each = used_k)),
    to = as.character(as.vector(nn$nn.index)),
    weight = 1 / (1 + as.vector(nn$nn.dist)),
    stringsAsFactors = FALSE
  )

  g <- igraph::graph_from_data_frame(
    d = edge_df,
    directed = FALSE,
    vertices = data.frame(name = as.character(seq_len(n)), stringsAsFactors = FALSE)
  )
  g <- igraph::simplify(
    g,
    remove.multiple = TRUE,
    remove.loops = TRUE,
    edge.attr.comb = list(weight = "mean")
  )
  if (igraph::gsize(g) == 0L) {
    return(list(
      cluster = factor(paste0("cluster_", seq_len(n))),
      embedding = umap_emb,
      used_k = used_k,
      used_umap_n_neighbors = used_umap_n_neighbors
    ))
  }

  set.seed(seed)
  w <- igraph::E(g)$weight
  if (is.null(w) || !length(w)) w <- NULL

  leiden <- tryCatch(
    igraph::cluster_leiden(
      g,
      objective_function = objective,
      weights = w,
      resolution = as.numeric(resolution),
      n_iterations = as.integer(n_iterations)
    ),
    error = function(e) {
      igraph::cluster_leiden(
        g,
        objective_function = objective,
        weights = w,
        resolution_parameter = as.numeric(resolution),
        n_iterations = as.integer(n_iterations)
      )
    }
  )

  membership <- as.integer(igraph::membership(leiden))
  means <- tapply(umap_emb[, 1], membership, mean, na.rm = TRUE)
  order_map <- setNames(rank(means, ties.method = "first"), names(means))
  list(
    cluster = factor(paste0("cluster_", order_map[as.character(membership)])),
    embedding = umap_emb,
    used_k = used_k,
    used_umap_n_neighbors = used_umap_n_neighbors
  )
}

compute_cluster_assignment <- function(umap_coords, feature_matrix, config) {
  method <- tolower(as.character(config$cluster_method %||% "louvain"))
  if (!method %in% c("louvain", "leiden")) method <- "louvain"

  if (method == "leiden") {
    resolution <- suppressWarnings(as.numeric(config$leiden_resolution %||% 1.0))
    if (!is.finite(resolution) || resolution <= 0) resolution <- 1.0
    k <- suppressWarnings(as.integer(config$leiden_k %||% 20L))
    if (!is.finite(k) || k < 2L) k <- 20L
    use_pca <- isTRUE(config$leiden_use_pca %||% TRUE)
    pca_components <- suppressWarnings(as.integer(config$leiden_pca_components %||% 30L))
    if (!is.finite(pca_components) || pca_components < 2L) pca_components <- 30L
    n_iterations <- suppressWarnings(as.integer(config$leiden_n_iterations %||% -1L))
    if (!is.finite(n_iterations)) n_iterations <- -1L
    objective <- as.character(config$leiden_objective %||% "CPM")
    if (!tolower(objective) %in% c("cpm", "modularity")) objective <- "CPM"
    umap_nn <- suppressWarnings(as.integer(config$n_neighbors %||% 20L))
    if (!is.finite(umap_nn) || umap_nn < 2L) umap_nn <- 20L
    umap_min_dist <- suppressWarnings(as.numeric(config$min_dist %||% 0.3))
    if (!is.finite(umap_min_dist) || umap_min_dist < 0) umap_min_dist <- 0.3
    umap_metric <- as.character(config$metric %||% "euclidean")
    if (!umap_metric %in% UMAP_METRIC_CHOICES) umap_metric <- "euclidean"
    used_k <- max(2L, min(k, nrow(feature_matrix) - 1L))

    leiden_error <- NULL
    leiden_res <- tryCatch(
      compute_leiden_clusters(
        feature_matrix = feature_matrix,
        k = used_k,
        seed = config$seed %||% 42L,
        resolution = resolution,
        objective = objective,
        use_pca = use_pca,
        pca_components = pca_components,
        n_iterations = n_iterations,
        umap_n_neighbors = umap_nn,
        umap_min_dist = umap_min_dist,
        umap_metric = umap_metric
      ),
      error = function(e) {
        leiden_error <<- conditionMessage(e)
        NULL
      }
    )

    if (is.null(leiden_res)) {
      fallback <- compute_louvain_clusters(umap_coords, seed = config$seed %||% 42L)
      note <- sprintf("Leiden failed (%s); using Louvain fallback.", leiden_error %||% "unknown error")
      return(list(cluster = fallback, method = "louvain", note = note))
    }

    clusters <- leiden_res$cluster
    used_umap_nn <- leiden_res$used_umap_n_neighbors %||% max(2L, min(umap_nn, nrow(feature_matrix) - 1L))

    note <- sprintf(
      "Clustering: Leiden (%s, resolution=%.3f, k=%d, objective=%s, UMAP nn=%d, metric=%s%s).",
      if (use_pca) "PCA->UMAP->kNN->Leiden" else "UMAP->kNN->Leiden",
      resolution,
      used_k,
      objective,
      used_umap_nn,
      umap_metric,
      if (use_pca) sprintf(", PCs=%d", pca_components) else ""
    )
    return(list(cluster = clusters, method = "leiden", note = note))
  }

  clusters <- compute_louvain_clusters(umap_coords, seed = config$seed %||% 42L)
  list(cluster = clusters, method = "louvain", note = "Clustering: Louvain (distance graph on UMAP).")
}

normalize_fish_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))

cnv_copy_for_marker <- function(sce_sub, marker_info, signal_pref = "auto") {
  cnv <- find_altExp_case_insensitive(sce_sub, c("CNV","cnv","CopyNumber","copy"))
  if (is.null(cnv)) return(NULL)

  # choose an assay and convert to copy-number if needed
  aname <- get_cnv_assay_name(cnv, signal_pref)
  cn_mat <- SummarizedExperiment::assay(cnv, aname); if (!is.matrix(cn_mat)) cn_mat <- as.matrix(cn_mat)
  storage.mode(cn_mat) <- "numeric"
  cn_mat <- cnv_to_copynum(cn_mat, ifelse(aname %in% c("copy_number","log2ratio","counts"), aname, "copy_number"))

  cn_rd <- as.data.frame(SummarizedExperiment::rowData(cnv))
  if (!all(c("CHROM","START","END") %in% names(cn_rd))) return(NULL)

  res <- purrr::map(marker_info$gene, function(g) {
    entry <- marker_info[marker_info$gene == g, , drop = FALSE]
    idx <- which(cn_rd$CHROM == entry$chrom &
                   cn_rd$START <= entry$end &
                   cn_rd$END   >= entry$start)
    if (!length(idx)) return(NULL)
    vals <- cn_mat[idx, , drop = FALSE]
    vals <- apply(vals, 2L, function(x) mean(as.numeric(x), na.rm = TRUE))
    tibble::tibble(cell = names(vals), marker = g, value = as.numeric(vals))
  }) |> purrr::compact()
  if (!length(res)) return(NULL)
  res <- purrr::map_dfr(res, ~ .x)
  if (!nrow(res)) return(NULL)
  tidyr::pivot_wider(res, names_from = marker, values_from = value)
}

# ---- UPDATED: compute burden per selected metric/signal
cnv_burden <- function(sce_sub, signal_pref = "auto", burden_metric = c("mad","frac_alt","mean_abs_log2")) {
  burden_metric <- match.arg(burden_metric)
  cnv_burden_vec(sce_sub, signal_pref, burden_metric)
}

protein_marker <- function(sce_sub, marker, protein_assay_pref = "auto") {
  prot <- find_altExp_case_insensitive(sce_sub, c("Protein","ADT","CITE","protein"))
  if (is.null(prot)) return(rep(NA_real_, ncol(sce_sub)))
  assay_name <- find_assay_case_insensitive(prot, protein_assay_candidates(protein_assay_pref))
  if (is.null(assay_name)) assay_name <- SummarizedExperiment::assayNames(prot)[1]
  mat <- SummarizedExperiment::assay(prot, assay_name); if (!is.matrix(mat)) mat <- as.matrix(mat)
  row_ids <- rownames(mat)
  marker_row <- which(row_ids == marker)
  if (!length(marker_row) && "marker_canonical" %in% colnames(SummarizedExperiment::rowData(prot))) {
    marker_row <- which(SummarizedExperiment::rowData(prot)$marker_canonical == marker)
  }
  if (!length(marker_row)) return(rep(NA_real_, ncol(sce_sub)))
  vals <- as.numeric(mat[marker_row[1], ])
  vals[!is.finite(vals)] <- NA
  sdv <- stats::sd(vals, na.rm = TRUE)
  if (!is.finite(sdv) || sdv < .Machine$double.eps) return(rep(NA_real_, length(vals)))
  as.numeric(scale(vals))
}

parse_fish_events <- function(fish_vec) {
  valid <- unique(na.omit(fish_vec))
  if (!length(valid)) return(tibble::tibble())
  tokens <- purrr::map(valid, function(txt) {
    txt <- gsub("\\r\\n", ",", txt)
    m <- stringr::str_match_all(txt, "([A-Za-z0-9,]+)x([0-9]+)")[[1]]
    if (!nrow(m)) return(NULL)
    tibble::tibble(raw = m[,1], gene_combo = m[,2], copy = as.numeric(m[,3]))
  }) |> purrr::compact() |> dplyr::bind_rows()
  if (!nrow(tokens)) return(tibble::tibble())
  events <- tokens |>
    tidyr::separate_rows(gene_combo, sep = ",") |>
    dplyr::mutate(gene = stringr::str_trim(gene_combo),
                  copy = as.numeric(copy)) |>
    dplyr::filter(gene != "", !is.na(copy)) |>
    dplyr::filter(!stringr::str_detect(gene, "IGH|D17Z|CEP")) |>
    dplyr::filter(copy != 2) |>
    dplyr::mutate(change = dplyr::case_when(copy > 2 ~ "amplification",
                                            copy < 2 ~ "deletion",
                                            TRUE ~ "neutral")) |>
    dplyr::filter(change != "neutral") |>
    dplyr::distinct(gene, .keep_all = TRUE)
  if (!nrow(events)) return(events)
  events |>
    dplyr::left_join(marker_lookup, by = c("gene" = "marker")) |>
    dplyr::filter(!is.na(chrom))
}

sample_id_vector <- function(sce) {
  for (nm in c("sample", "Sample", "Sample_ID", "SampleID", "SampleID_raw",
               "Sample_ID.x", "Sample_ID.y", "Specimen.Label", "barcode")) {
    if (nm %in% colnames(SummarizedExperiment::colData(sce))) {
      return(as.character(SummarizedExperiment::colData(sce)[[nm]]))
    }
  }
  colnames(sce)
}

extract_heavy_segments <- function(clonotype_vec) {
  clean <- clonotype_vec %||% rep(NA_character_, length(clonotype_vec))
  clean <- toupper(as.character(clean))
  extract_gene <- function(pattern) {
    stringr::str_extract(clean, pattern)
  }
  tibble::tibble(
    heavy_v = extract_gene("IGHV[0-9A-Za-z\\-/]+"),
    heavy_d = extract_gene("IGHD[0-9A-Za-z\\-/]+"),
    heavy_j = extract_gene("IGHJ[0-9A-Za-z\\-/]+")
  )
}

clean_primary_clonotype <- function(x) {
  v <- as.character(x %||% character(0))
  v <- trimws(v)
  bad <- is.na(v) | !nzchar(v) | toupper(v) %in% c("NA", "NA_NA")
  v[bad] <- NA_character_
  v
}

extract_light_chain <- function(primary_clonotype_vec) {
  v <- clean_primary_clonotype(primary_clonotype_vec)
  out <- ifelse(grepl("_", v, fixed = TRUE), sub("^[^_]*_", "", v), v)
  out <- trimws(out)
  bad <- is.na(out) | !nzchar(out) | toupper(out) %in% c("NA", "NA_NA")
  out[bad] <- NA_character_
  out
}

compute_top_light_chain_group <- function(light_chain_vec) {
  vals <- toupper(trimws(as.character(light_chain_vec %||% character(0))))
  vals[vals == "" | vals == "NA" | vals == "NA_NA"] <- NA_character_
  out <- rep("No light chain", length(vals))
  keep <- !is.na(vals)
  top_light <- NA_character_
  if (any(keep)) {
    tab <- sort(table(vals[keep]), decreasing = TRUE)
    top_light <- names(tab)[1]
    out[keep & vals == top_light] <- "Most frequent light chain"
    out[keep & vals != top_light] <- "Other light chain"
  }
  list(
    group = factor(out, levels = c("Most frequent light chain", "Other light chain", "No light chain")),
    top_light = top_light,
    top_count = if (!is.na(top_light)) sum(vals == top_light, na.rm = TRUE) else 0L
  )
}

fill_missing_vdj_genes <- function(primary_vec, fallback_vec) {
  primary <- toupper(trimws(as.character(primary_vec %||% character(0))))
  fallback <- toupper(trimws(as.character(fallback_vec %||% character(0))))
  if (length(primary) != length(fallback)) return(primary)
  miss <- is.na(primary) | !nzchar(primary) | primary == "NA"
  out <- primary
  out[miss] <- fallback[miss]
  out[is.na(out) | !nzchar(out) | out == "NA"] <- NA_character_
  out
}

extract_heavy_from_vdj_alt <- function(sce_sub) {
  n <- ncol(sce_sub)
  empty <- list(
    heavy_v = rep(NA_character_, n),
    heavy_d = rep(NA_character_, n),
    heavy_j = rep(NA_character_, n),
    source = "none"
  )
  vdj <- find_altExp_case_insensitive(sce_sub, c("VDJ", "adt_vdj", "BCR", "TCR"))
  if (is.null(vdj)) return(empty)

  assay_name <- find_assay_case_insensitive(vdj, c("counts", "logcounts", "normcounts"))
  if (is.null(assay_name)) assay_name <- SummarizedExperiment::assayNames(vdj)[1]
  mat <- to_numeric_matrix(SummarizedExperiment::assay(vdj, assay_name))
  if (is.null(mat) || !nrow(mat)) return(empty)

  row_ids <- toupper(rownames(mat) %||% paste0("row_", seq_len(nrow(mat))))
  pull_segment <- function(segment) {
    idx <- grep(paste0("^IGH", segment), row_ids)
    if (!length(idx)) return(rep(NA_character_, ncol(mat)))
    seg_mat <- mat[idx, , drop = FALSE]
    seg_mat[!is.finite(seg_mat)] <- 0
    has_signal <- colSums(seg_mat > 0, na.rm = TRUE) > 0
    top_idx <- max.col(t(seg_mat), ties.method = "first")
    genes <- rownames(mat)[idx][top_idx]
    genes <- stringr::str_extract(toupper(as.character(genes)), paste0("IGH", segment, "[0-9A-Z\\-/]+"))
    genes[!has_signal] <- NA_character_
    genes
  }

  list(
    heavy_v = pull_segment("V"),
    heavy_d = pull_segment("D"),
    heavy_j = pull_segment("J"),
    source = paste0("altExp$VDJ:", assay_name)
  )
}

compute_vdj_rank <- function(gene_vec, sample_vec) {
  genes <- gene_vec %||% rep(NA_character_, length(sample_vec))
  genes <- as.character(genes)
  samples <- sample_vec %||% rep(NA_character_, length(genes))
  samples <- as.character(samples)

  base_df <- tibble::tibble(
    sample = dplyr::na_if(samples, ""),
    gene = dplyr::na_if(genes, "")
  )

  freq_df <- base_df |>
    dplyr::filter(!is.na(sample), !is.na(gene)) |>
    dplyr::count(sample, gene, name = "vdj_count") |>
    dplyr::group_by(sample) |>
    dplyr::mutate(vdj_rank = dplyr::min_rank(dplyr::desc(vdj_count))) |>
    dplyr::ungroup()

  joined <- dplyr::left_join(base_df, freq_df, by = c("sample", "gene"))
  list(rank = joined$vdj_rank, count = joined$vdj_count)
}

compute_vdj_top_group <- function(gene_vec, sample_vec, segment = c("V", "D", "J")) {
  segment <- match.arg(segment)
  target_len <- length(gene_vec %||% character(0))
  if (!target_len && !is.null(sample_vec)) target_len <- length(sample_vec)
  genes <- gene_vec %||% rep(NA_character_, target_len)
  genes <- toupper(trimws(as.character(genes)))

  most_label <- paste0("Most frequent Heavy chain ", segment)
  other_label <- paste0("Other Heavy chain ", segment)
  none_label <- paste0("No Heavy chain ", segment)

  out <- rep(none_label, length(genes))
  keep_gene <- !is.na(genes) & nzchar(genes) & genes != "NA"
  if (!any(keep_gene)) return(factor(out, levels = c(most_label, other_label, none_label)))

  tab <- sort(table(genes[keep_gene]), decreasing = TRUE)
  top_gene <- names(tab)[1]
  out[keep_gene & genes == top_gene] <- most_label
  out[keep_gene & genes != top_gene] <- other_label

  factor(out, levels = c(most_label, other_label, none_label))
}

subset_sce_by_patients <- function(sce, patients = NULL) {
  ids <- patient_vector(sce)
  if (!is.null(patients) && length(patients)) {
    keep <- ids %in% patients
    sce <- sce[, keep, drop = FALSE]
    ids <- ids[keep]
  }
  if (!length(ids)) stop("No cells remain after applying patient filter.")
  SummarizedExperiment::colData(sce)[[PATIENT_COL_TAG]] <- ids
  sce
}

annotate_cohort <- function(sce, cohort_label) {
  SummarizedExperiment::colData(sce)[[COHORT_COL_TAG]] <- cohort_label
  sce
}

prepare_umap_data <- function(sce_sub, analysis_label, config, cohort_label = NA_character_) {
  if (!(PATIENT_COL_TAG %in% colnames(SummarizedExperiment::colData(sce_sub)))) {
    SummarizedExperiment::colData(sce_sub)[[PATIENT_COL_TAG]] <- patient_vector(sce_sub)
  }
  if (!(COHORT_COL_TAG %in% colnames(SummarizedExperiment::colData(sce_sub)))) {
    SummarizedExperiment::colData(sce_sub)[[COHORT_COL_TAG]] <- cohort_label
  }

  umap_res <- compute_umap_embedding(sce_sub, config)
  coords <- as.data.frame(umap_res$coords)
  colnames(coords) <- c("UMAP1","UMAP2")

  cd <- as.data.frame(SummarizedExperiment::colData(sce_sub))
  cd$cell_id <- colnames(sce_sub)
  coords$cell_id <- colnames(sce_sub)
  df <- dplyr::left_join(coords, cd, by = "cell_id")

  df$ml_tumor_call <- factor(df$ml_tumor_call_simple %||% NA, levels = c("tumor","normal","ambiguous"))
  # --- NEW: bring simple classifier outputs from colData(sce_sub)
  simple_call_vec <- as.character(SummarizedExperiment::colData(sce_sub)$ml_tumor_call_simple)
  simple_prob_vec <- suppressWarnings(as.numeric(SummarizedExperiment::colData(sce_sub)$ml_tumor_prob_simple))
  # align to df$cell_id just in case
  midx <- match(df$cell_id, colnames(sce_sub))
  df$ml_tumor_call_simple <- factor(simple_call_vec[midx],
                                  levels = c("tumor","normal","ambiguous"))
  df$ml_tumor_prob_simple <- simple_prob_vec[midx]

  df$cell_classification <- factor(df$cell_classification %||% NA)
  if ("cell_classification2" %in% names(df)) {
    df$cell_classification2 <- factor(df$cell_classification2 %||% NA)
  }
  if (PATIENT_COL_TAG %in% names(df)) df[[PATIENT_COL_TAG]] <- factor(df[[PATIENT_COL_TAG]])
  if (COHORT_COL_TAG  %in% names(df)) df[[COHORT_COL_TAG]]  <- factor(df[[COHORT_COL_TAG]])

  sample_ids <- sample_id_vector(sce_sub)
  sample_ids <- sample_ids[midx]
  clonotype_candidates <- c(
    "clonotype", "PrimaryClonotype", "primary_clonotype",
    "clonotype_ID", "clonotype_id", "PrimaryHeavyClonotype", "IGH1"
  )
  clonotype_vec <- NULL
  clonotype_source <- NULL
  for (nm in clonotype_candidates) {
    if (!nm %in% names(df)) next
    cand <- as.character(df[[nm]])
    keep <- !is.na(cand) & nzchar(trimws(cand)) & toupper(trimws(cand)) != "NA"
    if (any(keep)) {
      clonotype_vec <- cand
      clonotype_source <- paste0("colData$", nm)
      break
    }
  }
  if (is.null(clonotype_vec)) {
    cd_all <- SummarizedExperiment::colData(sce_sub)
    for (nm in clonotype_candidates) {
      if (!nm %in% colnames(cd_all)) next
      cand <- as.character(cd_all[[nm]])[midx]
      keep <- !is.na(cand) & nzchar(trimws(cand)) & toupper(trimws(cand)) != "NA"
      if (any(keep)) {
        clonotype_vec <- cand
        clonotype_source <- paste0("colData$", nm)
        break
      }
    }
  }
  if (is.null(clonotype_vec)) {
    clonotype_vec <- rep(NA_character_, nrow(df))
    clonotype_source <- "none"
  }
  primary_clonotype_vec <- clean_primary_clonotype(clonotype_vec)
  light_chain_vec <- extract_light_chain(primary_clonotype_vec)
  light_group <- compute_top_light_chain_group(light_chain_vec)
  df$primary_clonotype_plot <- primary_clonotype_vec
  df$primary_light_chain <- light_chain_vec
  df$light_chain_group <- light_group$group

  heavy_segments_raw <- extract_heavy_segments(clonotype_vec)
  heavy_segments <- heavy_segments_raw
  heavy_from_alt <- extract_heavy_from_vdj_alt(sce_sub)
  heavy_segments$heavy_v <- fill_missing_vdj_genes(heavy_segments$heavy_v, heavy_from_alt$heavy_v[midx])
  heavy_segments$heavy_d <- fill_missing_vdj_genes(heavy_segments$heavy_d, heavy_from_alt$heavy_d[midx])
  heavy_segments$heavy_j <- fill_missing_vdj_genes(heavy_segments$heavy_j, heavy_from_alt$heavy_j[midx])
  vdj_v <- compute_vdj_rank(heavy_segments$heavy_v, sample_ids)
  vdj_d <- compute_vdj_rank(heavy_segments$heavy_d, sample_ids)
  vdj_j <- compute_vdj_rank(heavy_segments$heavy_j, sample_ids)

  df$vdj_heavy_v_gene <- heavy_segments$heavy_v
  df$vdj_heavy_d_gene <- heavy_segments$heavy_d
  df$vdj_heavy_j_gene <- heavy_segments$heavy_j
  df$vdj_heavy_v_rank <- as.numeric(vdj_v$rank)
  df$vdj_heavy_d_rank <- as.numeric(vdj_d$rank)
  df$vdj_heavy_j_rank <- as.numeric(vdj_j$rank)
  df$vdj_heavy_v_count <- as.numeric(vdj_v$count)
  df$vdj_heavy_d_count <- as.numeric(vdj_d$count)
  df$vdj_heavy_j_count <- as.numeric(vdj_j$count)
  df$vdj_heavy_v_group <- compute_vdj_top_group(heavy_segments$heavy_v, sample_ids, segment = "V")
  df$vdj_heavy_d_group <- compute_vdj_top_group(heavy_segments$heavy_d, sample_ids, segment = "D")
  df$vdj_heavy_j_group <- compute_vdj_top_group(heavy_segments$heavy_j, sample_ids, segment = "J")

  cluster_res <- compute_cluster_assignment(
    umap_coords = umap_res$coords,
    feature_matrix = umap_res$raw_feature_matrix %||% umap_res$feature_matrix,
    config = config
  )
  df$cluster_louvain <- cluster_res$cluster
  df$cluster_method <- cluster_res$method

  fish <- parse_fish_events(df$FISH.nomenclature)
  fish_extra <- tibble::tibble()
  if (!is.null(FISH_COLUMN_MAP) && length(FISH_COLUMN_MAP)) {
    for (col_nm in names(df)) {
      norm_name <- normalize_fish_name(col_nm)
      gene <- FISH_COLUMN_MAP[norm_name]
      if (length(gene) == 0 || is.na(gene)) next
      gene <- unname(gene)
      vals <- df[[col_nm]]
      numeric_vals <- suppressWarnings(as.numeric(as.character(vals)))
      if (all(is.na(numeric_vals))) {
        chr_vals <- tolower(as.character(vals))
        numeric_vals <- as.numeric(chr_vals %in% c("1","yes","y","true","pos","positive","gain","amp","+"))
      }
      if (!any(numeric_vals > 0, na.rm = TRUE)) next
      marker_row <- marker_lookup[marker_lookup$marker == gene, , drop = FALSE]
      if (!nrow(marker_row)) next
      change_tag <- if (grepl("del|loss|neg", norm_name)) "deletion" else "amplification"
      fish_extra <- dplyr::bind_rows(fish_extra, tibble::tibble(
        raw = col_nm, gene_combo = col_nm, copy = NA_real_,
        gene = gene, change = change_tag,
        chrom = marker_row$chrom, start = marker_row$start, end = marker_row$end
      ))
    }
  }
  if (nrow(fish_extra)) fish <- dplyr::bind_rows(fish, fish_extra)

  fish_values <- NULL
  fish_overlay_cols <- character(0)
  if (nrow(fish)) {
    fish <- dplyr::distinct(fish, gene, .keep_all = TRUE)
    fish_values <- cnv_copy_for_marker(sce_sub, fish, signal_pref = config$cnv_signal)
    if (!is.null(fish_values)) {
      before_cols <- names(df)
      df <- dplyr::left_join(df, fish_values, by = c("cell_id" = "cell"))
      fish_overlay_cols <- setdiff(names(df), before_cols)
    }
  }

  # ---- UPDATED: CNV burden respects selected metric & signal
  burden_vals <- cnv_burden(sce_sub, signal_pref = config$cnv_signal, burden_metric = config$cnv_burden)
  burden_title <- switch(config$cnv_burden,
                         mad = "CNV Burden (MAD from 2)",
                         frac_alt = "CNV Burden (Frac |log2| > 0.2)",
                         mean_abs_log2 = "CNV Burden (Mean |log2|)")

  expr_cd38  <- protein_marker(sce_sub, "CD38", protein_assay_pref = config$protein_assay)
  expr_cd138 <- protein_marker(sce_sub, "CD138", protein_assay_pref = config$protein_assay)
  expr_bcma  <- protein_marker(sce_sub, "BCMA", protein_assay_pref = config$protein_assay)
  nonsyn     <- suppressWarnings(non_synonymous_counts(sce_sub))
  mtp <- df$ml_tumor_prob %||% SummarizedExperiment::colData(sce_sub)$ml_tumor_prob %||% rep(NA_real_, nrow(df))

  df <- df |>
    dplyr::mutate(
      CNV_Burden = burden_vals,
      CNV_Burden_Title = burden_title,
      CD38_z = expr_cd38,
      CD138_z = expr_cd138,
      BCMA_z = expr_bcma,
      NonSynonymous = nonsyn,
      ml_tumor_prob = as.numeric(mtp),
      analysis_label = analysis_label,
      ml_tumor_prob_simple = as.numeric(ml_tumor_prob_simple)
    )

  vdj_note <- if (identical(clonotype_source, "none")) {
    if (identical(heavy_from_alt$source, "none")) {
      "VDJ genes unavailable (no clonotype-like column and no VDJ altExp detected)."
    } else {
      sprintf("VDJ genes derived from %s.", heavy_from_alt$source)
    }
  } else if (identical(heavy_from_alt$source, "none")) {
    sprintf("VDJ genes parsed from %s.", clonotype_source)
  } else {
    sprintf("VDJ genes parsed from %s; missing calls filled from %s.", clonotype_source, heavy_from_alt$source)
  }
  raw_count_note <- sprintf(
    "VDJ raw calls (V/D/J): clonotype=%d/%d/%d, altExp=%d/%d/%d",
    sum(!is.na(heavy_segments_raw$heavy_v)),
    sum(!is.na(heavy_segments_raw$heavy_d)),
    sum(!is.na(heavy_segments_raw$heavy_j)),
    sum(!is.na(heavy_from_alt$heavy_v[midx])),
    sum(!is.na(heavy_from_alt$heavy_d[midx])),
    sum(!is.na(heavy_from_alt$heavy_j[midx]))
  )
  light_note <- if (is.na(light_group$top_light)) {
    "Most frequent light chain: unavailable."
  } else {
    sprintf("Most frequent light chain: %s (n=%d).", light_group$top_light, light_group$top_count)
  }
  summarize_vdj_groups <- function(group_vec, segment) {
    vals <- as.character(group_vec)
    most <- paste0("Most frequent Heavy chain ", segment)
    other <- paste0("Other Heavy chain ", segment)
    none <- paste0("No Heavy chain ", segment)
    sprintf(
      "Heavy %s groups: most=%d, other=%d, none=%d",
      segment,
      sum(vals == most, na.rm = TRUE),
      sum(vals == other, na.rm = TRUE),
      sum(vals == none, na.rm = TRUE)
    )
  }
  vdj_group_note <- paste(
    summarize_vdj_groups(df$vdj_heavy_v_group, "V"),
    summarize_vdj_groups(df$vdj_heavy_d_group, "D"),
    summarize_vdj_groups(df$vdj_heavy_j_group, "J"),
    sep = " | "
  )

  list(
    data = df,
    fish_events = fish,
    fish_overlay_cols = fish_overlay_cols,
    umap_notes = c(umap_res$notes, cluster_res$note, vdj_note, raw_count_note, light_note, vdj_group_note),
    feature_count = ncol(umap_res$feature_matrix),
    cell_count = nrow(umap_res$feature_matrix)
  )
}

make_overlay_plots <- function(df, patient_id, fish_events, fish_overlay_cols = character()) {
  plots <- list()
  push_plot <- function(plot_obj, key) {
    plots[[length(plots) + 1L]] <<- plot_obj
    names(plots)[length(plots)] <<- key
  }

  make_discrete <- function(colname, title, palette = NULL, ordered_levels = NULL) {
    vec <- df[[colname]]; if (is.null(vec)) return()
    lvl <- unique(na.omit(vec)); if (length(lvl) <= 1L) return()
    plot_df <- df
    if (!is.null(ordered_levels)) {
      plot_df[[colname]] <- factor(vec, levels = ordered_levels)
    } else {
      plot_df[[colname]] <- factor(vec, levels = sort(unique(vec)))
    }
    pal <- palette %||% setNames(scales::hue_pal()(length(levels(plot_df[[colname]]))), levels(plot_df[[colname]]))
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = UMAP1, y = UMAP2, color = !!rlang::sym(colname))) +
      ggplot2::geom_point(size = 0.45, alpha = 0.85) +
      ggplot2::labs(title = title, subtitle = patient_id, color = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "right", plot.title = ggplot2::element_text(face = "bold"), plot.subtitle = ggplot2::element_text(size = 8)) +
      ggplot2::scale_color_manual(values = pal, na.value = "grey85")
    push_plot(p, title)
  }

  make_numeric <- function(colname, title, diverging = FALSE) {
    vec <- df[[colname]]; if (is.null(vec)) return()
    finite <- vec[is.finite(vec) & !is.na(vec)]; if (length(finite) <= 1L) return()
    rng <- range(finite); if (!all(is.finite(rng)) || diff(rng) < 1e-6) return()
    quant <- try(stats::quantile(finite, probs = c(0.02, 0.98), na.rm = TRUE, names = FALSE), silent = TRUE)
    if (inherits(quant, "try-error") || any(!is.finite(quant))) quant <- rng
    plot_vals <- pmin(pmax(vec, quant[1]), quant[2])
    plot_df <- df; plot_df$.__value__ <- plot_vals
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = UMAP1, y = UMAP2, color = .__value__)) +
      ggplot2::geom_point(size = 0.45, alpha = 0.85) +
      ggplot2::labs(title = title, subtitle = patient_id, color = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "right", plot.title = ggplot2::element_text(face = "bold"), plot.subtitle = ggplot2::element_text(size = 8))
    if (diverging) {
      p <- p + ggplot2::scale_color_gradient2(low = "#2c7bb6", mid = "#ffffbf", high = "#d73027", midpoint = 0, na.value = "grey85")
    } else {
      p <- p + ggplot2::scale_color_viridis_c(option = "plasma", na.value = "grey85")
    }
    push_plot(p, title)
  }

  make_vdj_group_plot <- function(group_col, title) {
    groups <- df[[group_col]]
    if (is.null(groups)) return()
    groups <- as.character(groups)
    if (!length(groups)) return()

    if (grepl("_v_group$", group_col)) {
      level_labels <- c("Most frequent Heavy chain V", "Other Heavy chain V", "No Heavy chain V")
    } else if (grepl("_d_group$", group_col)) {
      level_labels <- c("Most frequent Heavy chain D", "Other Heavy chain D", "No Heavy chain D")
    } else {
      level_labels <- c("Most frequent Heavy chain J", "Other Heavy chain J", "No Heavy chain J")
    }

    plot_df <- df
    plot_df$.__vdj_group__ <- factor(groups, levels = level_labels)
    if (all(is.na(plot_df$.__vdj_group__))) return()

    palette <- c("#d73027", "#4575b4", "#737373")
    names(palette) <- level_labels

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = UMAP1, y = UMAP2, color = .__vdj_group__)) +
      ggplot2::geom_point(size = 0.45, alpha = 0.85) +
      ggplot2::labs(title = title, subtitle = patient_id, color = "Group") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "right",
            plot.title = ggplot2::element_text(face = "bold"),
            plot.subtitle = ggplot2::element_text(size = 8)) +
      ggplot2::scale_color_manual(values = palette, drop = FALSE)
    push_plot(p, title)
  }

  make_primary_clonotype_plot <- function(colname = "primary_clonotype_plot", title = "Primary Clonotype", top_n = 12L) {
    vals <- clean_primary_clonotype(df[[colname]])
    if (!length(vals)) return()

    tab <- sort(table(vals), decreasing = TRUE)
    if (!length(tab)) return()
    top_levels <- names(tab)[seq_len(min(top_n, length(tab)))]
    collapsed <- ifelse(is.na(vals), "No clonotype", ifelse(vals %in% top_levels, vals, "Other clonotype"))
    level_order <- c(top_levels, "Other clonotype", "No clonotype")
    collapsed <- factor(collapsed, levels = level_order)

    if (length(unique(stats::na.omit(collapsed))) <= 1L) return()

    plot_df <- df
    plot_df$.__primary_clonotype__ <- collapsed
    pal <- c(scales::hue_pal()(length(top_levels)), "#7f7f7f", "#bdbdbd")
    names(pal) <- level_order

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = UMAP1, y = UMAP2, color = .__primary_clonotype__)) +
      ggplot2::geom_point(size = 0.45, alpha = 0.85) +
      ggplot2::labs(title = title, subtitle = patient_id, color = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "right",
            plot.title = ggplot2::element_text(face = "bold"),
            plot.subtitle = ggplot2::element_text(size = 8)) +
      ggplot2::scale_color_manual(values = pal, drop = FALSE)
    push_plot(p, title)
  }

  tumor_palette <- c(tumor = "#d73027", normal = "#4575b4", reference = "#4575b4",`normal/reference` = "#4575b4",
                     ambiguous = "#fee08b", excluded = "#fee08b")

  cluster_title <- "UMAP Clusters"
  if ("cluster_method" %in% names(df)) {
    method_vals <- unique(na.omit(as.character(df$cluster_method)))
    if (length(method_vals)) {
      cluster_title <- sprintf("UMAP %s Clusters", stringr::str_to_title(method_vals[[1]]))
    }
  }
  make_discrete("cluster_louvain", cluster_title)
  make_discrete("ml_tumor_call", "ML Tumor Call",
                palette = tumor_palette[c("tumor","normal","ambiguous")],
                ordered_levels = c("tumor","normal","ambiguous"))
  make_discrete("ml_tumor_call_simple", "Simple ML Tumor Call",
              palette = tumor_palette[c("tumor","normal","ambiguous")],
              ordered_levels = c("tumor","normal","ambiguous"))
  legacy_levels <- c("tumor","normal", "reference","excluded","ambiguous","normal/reference")
  legacy_palette <- tumor_palette[legacy_levels]; legacy_palette <- legacy_palette[!is.na(legacy_palette)]
  make_discrete("cell_classification", "Cell Classification",
                palette = legacy_palette,
                ordered_levels = legacy_levels)

  if ("cell_classification2" %in% names(df)) {
    make_discrete("cell_classification2", "Cell Classification 2")
  }

  make_primary_clonotype_plot()
  light_palette <- c(
    "Most frequent light chain" = "#1b9e77",
    "Other light chain" = "#7570b3",
    "No light chain" = "#bdbdbd"
  )
  light_vals_plot <- toupper(trimws(as.character(df$primary_light_chain %||% character(0))))
  light_vals_plot[light_vals_plot == "" | light_vals_plot == "NA" | light_vals_plot == "NA_NA"] <- NA_character_
  light_title <- "Most Frequent Light Chain"
  if (any(!is.na(light_vals_plot))) {
    light_top <- names(sort(table(light_vals_plot[!is.na(light_vals_plot)]), decreasing = TRUE))[1]
    light_title <- sprintf("Most Frequent Light Chain (%s)", light_top)
  }
  make_discrete(
    "light_chain_group",
    light_title,
    palette = light_palette,
    ordered_levels = c("Most frequent light chain", "Other light chain", "No light chain")
  )

  make_vdj_group_plot("vdj_heavy_v_group", "Heavy Chain V Gene Group")
  make_vdj_group_plot("vdj_heavy_d_group", "Heavy Chain D Gene Group")
  make_vdj_group_plot("vdj_heavy_j_group", "Heavy Chain J Gene Group")

  if (PATIENT_COL_TAG %in% names(df)) make_discrete(PATIENT_COL_TAG, "Patient")
  if (COHORT_COL_TAG %in% names(df))  make_discrete(COHORT_COL_TAG, "Cohort")

  if (!is.null(fish_events) && nrow(fish_events)) {
    fish_cols <- intersect(fish_events$gene, colnames(df))
    if (length(fish_overlay_cols)) fish_cols <- union(fish_cols, intersect(fish_overlay_cols, colnames(df)))
    for (gene in fish_cols) make_numeric(gene, paste0("FISH: ", gene, " Copy Number"), diverging = FALSE)
  }

  # ---- UPDATED: use dynamic title from selected burden metric
  make_numeric("CNV_Burden", unique(df$CNV_Burden_Title)[1])
  make_numeric("ml_tumor_prob_simple", "Simple Tumor Probability")
  make_numeric("ml_tumor_prob", "Tumor Probability")
  make_numeric("CD38_z", "CD38 (z-score)", diverging = TRUE)
  make_numeric("CD138_z", "CD138 (z-score)", diverging = TRUE)
  make_numeric("BCMA_z", "BCMA (z-score)", diverging = TRUE)
  make_numeric("NonSynonymous", "Non-synonymous Variant Count")

  plots
}

parse_patient_value <- function(value) {
  parts <- strsplit(value, "||", fixed = TRUE)[[1]]
  if (length(parts) < 2L) stop("Patient selection is malformed.")
  list(cohort = parts[1], patient = parts[2])
}

config_from_inputs <- function(input) {
  list(
    assay = input$assay_choice,
    protein_assay = input$protein_assay,
    protein_zscore = isTRUE(input$protein_zscore %||% TRUE),
    n_neighbors = as.integer(input$n_neighbors),
    min_dist = as.numeric(input$min_dist),
    metric = input$metric,
    min_cells = as.integer(input$min_cells),
    pca_components = as.integer(input$pca_components),
    seed = as.integer(input$seed),
    cluster_method = input$cluster_method %||% "louvain",
    leiden_resolution = as.numeric(input$leiden_resolution %||% 1.0),
    leiden_k = as.integer(input$leiden_k %||% 20L),
    leiden_use_pca = isTRUE(input$leiden_use_pca),
    leiden_pca_components = as.integer(input$leiden_pca_components %||% 30L),
    leiden_objective = input$leiden_objective %||% "CPM",
    leiden_n_iterations = as.integer(input$leiden_n_iterations %||% -1L),
    # ---- NEW: CNV preferences in config
    cnv_signal = input$cnv_signal,
    cnv_burden = input$cnv_burden
  )
}

# ------------------------ UI ------------------------
ui <- shiny::fluidPage(
  shiny::titlePanel("Flexible SCE UMAP Explorer"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::textInput("sce_path", "SCE file path (.rda/.rds)", value = DEFAULT_SCE_PATH, placeholder = "/path/to/file.rds or .rda"),
      shiny::actionButton("load_data", "Load SCE file"),
      shiny::hr(),
      shiny::uiOutput("cohort_selector"),
      shiny::radioButtons("scope", "Analysis scope",
                   choices = c("Single patient" = "patient", "All selected patients" = "combined"),
                   selected = "patient"),
      shiny::uiOutput("patient_selector"),
      shiny::hr(),

      # ---- NEW: CNV controls
      shiny::selectInput("cnv_signal", "CNV signal (for CNV UMAP & FISH)",
                  choices = c("Auto" = "auto",
                              "Copy number" = "copy_number",
                              "Log2ratio" = "log2ratio",
                              "Counts" = "counts"),
                  selected = "auto"),
      shiny::selectInput("cnv_burden", "CNV burden metric (overlay)",
                  choices = c("Mean absolute deviation from 2 (MAD)" = "mad",
                              "Segment fraction altered (|log2| > 0.2)" = "frac_alt",
                              "Mean absolute log2ratio" = "mean_abs_log2"),
                  selected = "mad"),

      shiny::selectInput("assay_choice", "UMAP assay", choices = ASSAY_CHOICES, selected = "auto"),
      shiny::selectInput("protein_assay", "Protein assay preference", choices = c("Auto (prefer DSB, then CLR)" = "auto", "DSB" = "dsb", "CLR" = "clr"), selected = "auto"),
      shiny::conditionalPanel(
        condition = "input.assay_choice == 'protein'",
        shiny::checkboxInput("protein_zscore", "Z-score protein features for UMAP", value = TRUE)
      ),
      shiny::sliderInput("n_neighbors", "n_neighbors", min = 5, max = 100, value = 20, step = 1),
      shiny::sliderInput("min_dist", "min_dist", min = 0.0, max = 0.99, value = 0.30, step = 0.01),
      shiny::selectInput("metric", "Metric", choices = UMAP_METRIC_CHOICES, selected = "euclidean"),
      shiny::numericInput("min_cells", "Min cells per feature", value = 5, min = 1, max = 500, step = 1),
      shiny::numericInput("pca_components", "PCA components (0 = auto)", value = 0, min = 0, max = 200, step = 1),
      shiny::numericInput("seed", "Random seed", value = 42, min = 1, step = 1),
      shiny::hr(),
      shiny::selectInput(
        "cluster_method",
        "Cluster method",
        choices = c("Louvain" = "louvain", "Leiden" = "leiden"),
        selected = "louvain"
      ),
      shiny::conditionalPanel(
        condition = "input.cluster_method == 'leiden'",
        shiny::sliderInput("leiden_k", "Leiden kNN neighbors", min = 5, max = 100, value = 20, step = 1),
        shiny::numericInput("leiden_resolution", "Leiden resolution", value = 1.0, min = 0.01, step = 0.05),
        shiny::selectInput(
          "leiden_objective",
          "Leiden objective",
          choices = c("CPM" = "CPM", "Modularity" = "modularity"),
          selected = "CPM"
        ),
        shiny::numericInput("leiden_n_iterations", "Leiden iterations (-1 = until stable)", value = -1, min = -1, step = 1),
        shiny::checkboxInput("leiden_use_pca", "PCA before Leiden", value = TRUE),
        shiny::numericInput("leiden_pca_components", "Leiden PCA components", value = 30, min = 2, max = 200, step = 1)
      ),
      shiny::actionButton("run_umap", "Generate UMAP", class = "btn-primary")
    ),
    shiny::mainPanel(
      shiny::verbatimTextOutput("status_text"),
      shiny::plotOutput("patchwork_plot", height = "950px")
    )
  )
)

# ------------------------ SERVER ------------------------
server <- function(input, output, session) {
  sce_map <- shiny::reactiveVal(NULL)
  load_error <- shiny::reactiveVal(NULL)

  shiny::observeEvent(input$load_data, {
    path <- trimws(input$sce_path)
    if (!nzchar(path)) {
      shiny::showNotification("Please provide a file path to a .rds or .rda containing SCE(s).", type = "warning")
      return()
    }
    load_error(NULL)
    tryCatch({
      shiny::withProgress(message = "Loading SCE(s)...", value = 0, {
        shiny::incProgress(0.3)
        sces <- load_any_sce(path)
        shiny::incProgress(1)
        for (nm in names(sces)) {
          SummarizedExperiment::colData(sces[[nm]])[[COHORT_COL_TAG]] <- nm
        }
        sce_map(sces)
      })
      shiny::showNotification(sprintf("Loaded %d SCE object(s) from %s", length(sce_map()), basename(path)), type = "message")
    }, error = function(e) {
      sce_map(NULL)
      load_error(conditionMessage(e))
      shiny::showNotification(conditionMessage(e), type = "error")
    })
  }, ignoreInit = TRUE)

  output$cohort_selector <- shiny::renderUI({
    sces <- sce_map()
    if (is.null(sces)) return(shiny::helpText("Load an SCE file to populate cohorts."))
    cohorts <- names(sces)
    shiny::checkboxGroupInput("cohorts", "Cohorts", choices = cohorts, selected = cohorts)
  })

  get_patient_table <- function(sce_list, cohorts = names(sce_list)) {
    purrr::map_dfr(cohorts, function(coh) {
      sce <- sce_list[[coh]]
      if (is.null(sce)) return(tibble::tibble(cohort = character(), patient = character()))
      pats <- sort(unique(patient_vector(sce)))
      tibble::tibble(cohort = coh, patient = pats)
    })
  }

  patient_choices_tbl <- shiny::reactive({
    sces <- sce_map(); shiny::req(sces)
    cohorts <- input$cohorts %||% names(sces)
    cohorts <- intersect(cohorts, names(sces))
    shiny::validate(shiny::need(length(cohorts) > 0, "Select at least one cohort."))
    get_patient_table(sces, cohorts)
  })

  output$patient_selector <- shiny::renderUI({
    sces <- sce_map()
    if (is.null(sces)) return(shiny::helpText("Load an SCE file to populate patients."))
    tbl <- patient_choices_tbl()
    if (!nrow(tbl)) return(shiny::helpText("No patients available for the selected cohort(s)."))
    values <- paste(tbl$cohort, tbl$patient, sep = "||")
    labels <- paste("Cohort", tbl$cohort, "-", tbl$patient)
    choices <- stats::setNames(values, labels)
    if (input$scope == "patient") {
      shiny::selectInput("patient_single", "Patient", choices = choices, selected = values[[1]])
    } else {
      shiny::selectizeInput("patient_multi", "Patients (optional filter)",
                     choices = choices, selected = NULL, multiple = TRUE,
                     options = list(placeholder = "All patients"))
    }
  })

  plot_result <- shiny::eventReactive(input$run_umap, {
    sces <- sce_map()
    shiny::validate(shiny::need(!is.null(sces), "Load an SCE dataset first."))
    cohorts <- input$cohorts %||% names(sces)
    cohorts <- intersect(cohorts, names(sces))
    shiny::validate(shiny::need(length(cohorts) > 0, "Select at least one cohort."))
    config <- config_from_inputs(input)

    if (input$scope == "patient") {
      patient_value <- input$patient_single
      shiny::validate(shiny::need(!is.null(patient_value), "Select a patient."))
      parsed <- parse_patient_value(patient_value)
      coh <- parsed$cohort; pat <- parsed$patient
      sce <- sces[[coh]]; shiny::validate(shiny::need(!is.null(sce), sprintf("Cohort %s not found.", coh)))
      sce_sub <- annotate_cohort(subset_sce_by_patients(sce, pat), coh)
      label <- sprintf("Cohort %s - %s", coh, pat)
      prep <- prepare_umap_data(sce_sub, label, config, cohort_label = coh)
      plots <- make_overlay_plots(prep$data, label, prep$fish_events, prep$fish_overlay_cols)
      layout <- patchwork::wrap_plots(plots, ncol = 3, guides = "collect")
      list(plot = layout, notes = prep$umap_notes,
           feature_count = prep$feature_count, cell_count = prep$cell_count,
           label = label, plot_count = length(plots))
    } else {
      tbl <- patient_choices_tbl()
      selected_pairs <- if (is.null(input$patient_multi) || !length(input$patient_multi)) {
        paste(tbl$cohort, tbl$patient, sep = "||")
      } else input$patient_multi
      shiny::validate(shiny::need(length(selected_pairs) > 0, "Select at least one patient to combine."))
      subset_list <- purrr::map(selected_pairs, function(val) {
        parsed <- parse_patient_value(val)
        coh <- parsed$cohort; pat <- parsed$patient
        sce <- sces[[coh]]; if (is.null(sce)) return(NULL)
        annotate_cohort(subset_sce_by_patients(sce, pat), coh)
      }) |> purrr::compact()
      shiny::validate(shiny::need(length(subset_list) > 0, "No cells remained after filtering."))
      sce_combined <- Reduce(function(x, y) BiocGenerics::cbind(x, y), subset_list)
      cohorts_included <- unique(unlist(lapply(subset_list, function(sce) unique(SummarizedExperiment::colData(sce)[[COHORT_COL_TAG]]))))
      label <- sprintf("Combined cohorts: %s", paste(sort(cohorts_included), collapse = ", "))
      prep <- prepare_umap_data(sce_combined, label, config, cohort_label = paste(cohorts_included, collapse = ","))
      plots <- make_overlay_plots(prep$data, label, prep$fish_events, prep$fish_overlay_cols)
      layout <- patchwork::wrap_plots(plots, ncol = 3, guides = "collect")
      list(plot = layout, notes = prep$umap_notes,
           feature_count = prep$feature_count, cell_count = prep$cell_count,
           label = label, plot_count = length(plots))
    }
  }, ignoreInit = TRUE)

  output$patchwork_plot <- shiny::renderPlot({
    res <- plot_result()
    shiny::validate(shiny::need(!is.null(res), "Adjust parameters and click 'Generate UMAP'."))
    res$plot
  })

  output$status_text <- shiny::renderText({
    sces <- sce_map()
    if (is.null(sces)) {
      err <- load_error()
      return(if (is.null(err)) "Load an SCE file to begin." else paste("Error loading SCE:", err))
    }
    cohorts_loaded <- names(sces)
    base_msg <- sprintf("Loaded cohorts: %s", paste(cohorts_loaded, collapse = ", "))
    res <- plot_result()
    if (is.null(res)) return(paste(base_msg, "\nAdjust parameters and click 'Generate UMAP'."))
    notes <- if (length(res$notes)) paste(res$notes, collapse = " | ") else "Ready"
    paste0(base_msg,
           sprintf("\nLast run: %s (%d cells, %d features)", res$label, res$cell_count, res$feature_count),
           "\n", notes)
  })
}

app <- shiny::shinyApp(ui = ui, server = server)

if (sys.nframe() == 0L) {
  shiny::runApp(app, launch.browser = TRUE)
}
