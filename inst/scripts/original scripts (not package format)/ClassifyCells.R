suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(dplyr)
  library(stringr)
  library(matrixStats)
  library(ggplot2)
  library(cluster)
  library(uwot)
  library(patchwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

## ===========================
## Config
## ===========================
CONFIG <- list(
  vaf_assay               = "vaf",
  dp_assay                = "dp",
  vaf_threshold           = 0.15,    # for present/absent filtering of variants
  dp_threshold            = 5,
  cluster_min_features    = 5L,      # variants required to keep a row
  cluster_max_features    = 200L,    # cap by highest-variance variants
  patient_col             = "PPID",
  sample_col              = "sample",
  vdj_col_candidates      = c( "clonotype","clonotype_ID", "clonotype_id", "PrimaryClonotype", "clonotype"),
  protein_altExp          = "Protein",
  protein_assay           = c("dsb","counts"),
  cd38_rowname            = "CD38",  # if absent in ADT, will try colData column named "CD38"
  cd38_low_quantile       = 0.50,    # fallback: bottom half within-sample = reference seed
  cd38_use_zscore         = TRUE,    # if TRUE, use per-sample z-score instead of quantile cut
  cd38_z_cut              = -0.10,    # reference seeds = no VDJ & z <= this threshold
  kmeans_nstart           = 50,
  cluster_majority_min    = 0.50,
  cluster_min_seed_n      = 3L,
  vdj_only_reference      = FALSE,  # assign non-tumor cluster as reference when 2 clusters
  enforce_two_clusters    = FALSE,  # if only one label is assigned in 2 clusters, force the other
  cluster_method          = "hclust", # "hclust"/"hierarchical", "kmeans", or "leiden"
  leiden_k                = 30L,    # kNN size for leiden
  leiden_resolution       = 0.1,    # leiden resolution parameter
  cluster_k_values        = c(4L,3L,2L),
  cluster_score_weight    = 0.6,     # weight for silhouette vs WSS combo (1 = all silhouette)
  cluster_reference_lower_if_tumor = 0.35,
  seed                    = 123L,
  cluster_plot_dir        = file.path("MM_SC_Genomics_Analysis_Outputs", "ClassifyCellsFinal_cluster_diagnostics"),
  cluster_plot_width      = 7,
  cluster_plot_height     = 5,
  cluster_plot_format     = "png",
  qc_plot_dir             = file.path("MM_SC_Genomics_Analysis_Outputs", "ClassifyCellsFinal_QC"),
  qc_plot_width           = 7,
  qc_plot_height          = 5,
  qc_plot_format          = "png",
  umap_min_dist           = 0.20,
  umap_metric             = "euclidean"
)

## ===========================
## Utilities
## ===========================
as_matrix <- function(x) {
  if (inherits(x, "dgCMatrix") || inherits(x, "dgRMatrix")) return(as.matrix(x))
  if (is.matrix(x)) return(x)
  as.matrix(x)
}

is_missing_str <- function(x) {
  y <- toupper(trimws(as.character(x)))
  is.na(y) | y == "" | y %in% c("NA","N/A","NONE","NULL","NAN",".","-","0")
}

coerce_vec_from_meta <- function(meta, candidates) {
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

get_cd38_vector <- function(sce, cfg, sample_vec) {
  # Prefer dsb-normalized protein assay if available; otherwise fall back to raw counts.
  if (!is.null(cfg$protein_altExp) && cfg$protein_altExp %in% SingleCellExperiment::altExpNames(sce)) {
    adt <- SingleCellExperiment::altExp(sce, cfg$protein_altExp)

    assays_to_try <- cfg$protein_assay
    if (is.null(assays_to_try) || !length(assays_to_try)) assays_to_try <- c("dsb", "counts")
    assays_to_try <- as.character(assays_to_try)

    assay_use <- intersect(assays_to_try, SummarizedExperiment::assayNames(adt))[1]
    if (!is.na(assay_use) && !is.null(assay_use) &&
        cfg$cd38_rowname %in% rownames(adt)) {
      v <- as_matrix(SummarizedExperiment::assay(adt, assay_use))[cfg$cd38_rowname, , drop = TRUE]
      return(as.numeric(v))
    }
  }

  # Fallback to colData column "CD38"
  cdn <- "CD38"
  if (cdn %in% colnames(SummarizedExperiment::colData(sce))) return(as.numeric(SummarizedExperiment::colData(sce)[[cdn]]))

  # If nothing, return NAs
  rep(NA_real_, length(sample_vec))
}


slugify <- function(x, replacement = "_") {
  x <- gsub("[^A-Za-z0-9]+", replacement, x)
  x <- gsub(sprintf("%s+", replacement), replacement, x)
  x <- gsub(sprintf("^%s|%s$", replacement, replacement), "", x)
  ifelse(nzchar(x), x, "sample")
}

compute_umap_from_vaf <- function(sce, cells, cfg, sample_id = NULL) {
  stopifnot(is(sce, "SingleCellExperiment"))
  vaf_name <- cfg$vaf_assay %||% "vaf"
  if (!vaf_name %in% SummarizedExperiment::assayNames(sce)) return(NULL)

  V <- as.matrix(SummarizedExperiment::assay(sce, vaf_name)[, cells, drop = FALSE])
  if (!nrow(V) || !ncol(V)) return(NULL)
  V[!is.finite(V)] <- 0

  keep <- which(rowSums(V, na.rm = TRUE) > 0)
  if (!length(keep)) return(NULL)
  V <- V[keep, , drop = FALSE]

  mat <- t(V)
  mat[!is.finite(mat)] <- 0
  if (!nrow(mat) || !ncol(mat)) return(NULL)

  nn <- min(15L, max(2L, nrow(mat) - 1L))
  set.seed(cfg$seed %||% 123L)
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
      message(sprintf("UMAP failed for %s (%s); falling back to PCA", sample_id %||% "sample", e$message))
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

cluster_from_coords <- function(coords, cfg) {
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
    stop("cluster_method must be 'hclust'/'hierarchical', 'kmeans', or 'leiden'.")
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

  d <- tryCatch(stats::dist(coords), error = function(e) NULL)
  if (is.null(d)) return(rep(1L, n))
  hc <- NULL
  if (method == "hclust") {
    hc <- tryCatch(stats::hclust(d, method = "ward.D2"), error = function(e) NULL)
    if (is.null(hc)) return(rep(1L, n))
  }

  if (method == "kmeans") {
    nstart <- suppressWarnings(as.integer(cfg$kmeans_nstart %||% 50L))
    if (!is.finite(nstart) || nstart < 1L) nstart <- 10L
    if (!is.null(cfg$seed)) {
      set.seed(suppressWarnings(as.integer(cfg$seed)))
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
## Build features + seeds
## ===========================
build_features_and_seeds <- function(sce, cfg=CONFIG) {
  stopifnot(is(sce, "SingleCellExperiment"))
  meta    <- as.data.frame(SummarizedExperiment::colData(sce))
  patient <- as.character(meta[[cfg$patient_col]])
  sample  <- as.character(meta[[cfg$sample_col]])
  if (anyNA(patient) || anyNA(sample)) stop("Missing patient/sample in colData.")

  # VDJ clonotype strings
  clones <- coerce_vec_from_meta(meta, cfg$vdj_col_candidates)
  clones <- suppressWarnings(as.character(clones))
  clones[is_missing_str(clones)] <- NA_character_

  # CD38 numeric (ADT or colData)
  cd38 <- get_cd38_vector(sce, cfg, sample)

  # Tumor seeds = cells in single most frequent clonotype per sample
  # If multiple top ties, this picks the first after table() ordering
  tumor_seed <- logical(ncol(sce))
  for (smp in unique(sample)) {
    idx <- which(sample == smp)
    cl  <- clones[idx]
    cl  <- cl[!is_missing_str(cl)]
    if (!length(cl)) next
    top <- names(sort(table(cl), decreasing = TRUE))[1]
    tumor_seed[idx] <- !is.na(clones[idx]) & (clones[idx] == top)
  }

  # Reference seeds = no VDJ + low CD38 within sample (z-score or quantile fallback)
  ref_seed <- logical(ncol(sce))
  for (smp in unique(sample)) {
    idx <- which(sample == smp)
    no_vdj <- is_missing_str(clones[idx])
    v <- cd38[idx]
    if (!any(is.finite(v))) {
      ref_seed[idx] <- FALSE
      next
    }
    if (isTRUE(cfg$cd38_use_zscore)) {
      mu <- mean(v, na.rm = TRUE)
      sigma <- stats::sd(v, na.rm = TRUE)
      if (is.finite(sigma) && sigma > 0) {
        z <- (v - mu) / sigma
        cut <- cfg$cd38_z_cut %||% 0
        ref_seed[idx] <- no_vdj & !is.na(z) & (z <= cut)
        next
      }
      # If sigma is zero or non-finite, fall back to quantile gate
    }
    thr <- stats::quantile(v, probs = cfg$cd38_low_quantile, na.rm = TRUE, type = 7) # median if 0.5
    ref_seed[idx] <- no_vdj & (v <= thr)
  }


  # Initial per-cell label
  init_label <- ifelse(tumor_seed, "tumor", ifelse(ref_seed, "reference", "ambiguous"))

  data.frame(
    cell     = colnames(sce),
    patient  = patient,
    sample   = sample,
    clonotype= clones,
    cd38     = cd38,
    tumor_seed = tumor_seed,
    ref_seed   = ref_seed,
    init_label = init_label,
    stringsAsFactors = FALSE
  )
}

## ===========================
## VAF embedding (PCA on filtered VAF)
## ===========================
vaf_pca_embedding <- function(sce, cells, cfg=CONFIG) {
  if (!cfg$vaf_assay %in% SummarizedExperiment::assayNames(sce)) return(NULL)
  V <- as_matrix(SummarizedExperiment::assay(sce, cfg$vaf_assay))[, cells, drop = FALSE]
  DP <- if (cfg$dp_assay %in% SummarizedExperiment::assayNames(sce)) as_matrix(SummarizedExperiment::assay(sce, cfg$dp_assay))[, cells, drop = FALSE] else NULL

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
## Cluster & majority labeling
## ===========================
cluster_and_label <- function(sce, feat, cfg) {
  set.seed(cfg$seed %||% 123L)
  vaf_name <- cfg$vaf_assay %||% "vaf"
  if (!vaf_name %in% SummarizedExperiment::assayNames(sce)) stop("VAF assay not found: ", vaf_name)

  per_cell <- feat
  per_cell$seed_label <- factor(feat$init_label, levels = c("tumor","reference","ambiguous"))

  info <- list()
  per_cell$cluster_id <- NA_integer_
  per_cell$cluster_assignment <- NA_character_
  majority_thr <- cfg$cluster_majority_min %||% cfg$cluster_majority %||% 0.5
  plot_data <- list()

  for (smp in unique(per_cell$sample)) {
    idx <- which(per_cell$sample == smp)
    cells <- per_cell$cell[idx]
    if (length(idx) < 5) next

    coords <- compute_umap_from_vaf(sce, cells, cfg, sample_id = smp)
    if (is.null(coords) || nrow(coords) != length(idx)) next
    cl <- cluster_from_coords(coords, cfg)
    per_cell$cluster_id[idx] <- cl

    clusters_k <- sort(unique(cl))
    stats_list <- vector("list", length(clusters_k))
    names(stats_list) <- clusters_k

    for (i in seq_along(clusters_k)) {
      k <- clusters_k[[i]]
      loc <- which(cl == k)
      seeds <- per_cell$seed_label[idx[loc]]
      n_t <- sum(seeds == "tumor", na.rm = TRUE)
      n_r <- sum(seeds == "reference", na.rm = TRUE)
      n_seeds <- n_t + n_r
      stats_list[[i]] <- list(
        cluster = k,
        loc = loc,
        n_cells = length(loc),
        n_t = n_t,
        n_r = n_r,
        n_seeds = n_seeds,
        frac_t = if (n_seeds > 0) n_t / n_seeds else NA_real_,
        frac_r = if (n_seeds > 0) n_r / n_seeds else NA_real_
      )
    }

    min_seed <- cfg$cluster_min_seed_n %||% 0L
    tumor_candidates <- which(vapply(stats_list, function(st) {
      if (is.null(st)) return(FALSE)
      st$n_seeds >= min_seed && !is.na(st$frac_t) && st$frac_t >= majority_thr
    }, logical(1)))

    tumor_cluster_id <- NA_integer_
    if (length(tumor_candidates)) {
      frac_vec <- vapply(stats_list[tumor_candidates], function(st) st$frac_t, numeric(1))
      best_idx <- tumor_candidates[which.max(frac_vec)]
      tumor_cluster_id <- stats_list[[best_idx]]$cluster
    }

    ref_thr <- majority_thr
    if (length(tumor_candidates)) {
      ref_thr <- min(1, cfg$cluster_reference_lower_if_tumor %||% majority_thr)
    }

    lab <- rep(NA_character_, length(idx))
    for (st in stats_list) {
      k <- st$cluster
      loc <- st$loc
      n_seeds <- st$n_seeds
      frac_t <- st$frac_t
      frac_r <- st$frac_r

      assign_k <- NA_character_
      if (n_seeds < min_seed) {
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
      info[[length(info)+1]] <- data.frame(
        sample = smp,
        cluster = k,
        n_cells = st$n_cells,
        n_seed_tumor = st$n_t,
        n_seed_ref = st$n_r,
        frac_seed_tumor = frac_t,
        frac_seed_ref = frac_r,
        assigned = assign_k,
        ref_threshold_used = ref_thr,
        tumor_cluster_id = tumor_cluster_id,
        stringsAsFactors = FALSE
      )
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
          n_seed_tumor = NA, n_seed_ref = NA,
          frac_seed_tumor = NA, frac_seed_ref = NA,
          assigned = lab[which(cl == other_k)[1]],
          ref_threshold_used = ref_thr,
          tumor_cluster_id = tumor_cluster_id,
          stringsAsFactors = FALSE
        )
      }
    }

    per_cell$cluster_assignment[idx] <- lab

    # capture embedding for plotting (first two dimensions)
    dim1 <- coords[, 1]
    dim2 <- coords[, 2]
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
      stringsAsFactors = FALSE
    )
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
qc_dir <- cfg$qc_plot_dir %||% file.path("MM_SC_Genomics_Analysis_Outputs", "ClassifyCellsFinal_QC")
saved_plots <- character(0)
if (length(plot_data)) {
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(plot_data)) {
    dfp <- plot_data[[nm]]
    if (!nrow(dfp)) next
    dfp$cluster_assignment <- factor(dfp$cluster_assignment, levels = c("tumor","reference","ambiguous"))
    dfp$seed_label <- factor(dfp$seed_label, levels = c("tumor","reference","ambiguous"))

    p_seed <- ggplot2::ggplot(dfp) +
      ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = seed_label), alpha = 0.75, size = 1.1) +
      ggplot2::geom_point(
        data = subset(dfp, tumor_seed | ref_seed),
        ggplot2::aes(x = dim1, y = dim2, shape = seed_label),
        size = 1.8, stroke = 0.4, alpha = 0.95
      ) +
      ggplot2::labs(title = "Seeds", x = "UMAP1/PCA1", y = "UMAP2/PCA2") +
      ggplot2::coord_fixed() +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

    p_assign <- ggplot2::ggplot(dfp) +
      ggplot2::geom_point(ggplot2::aes(x = dim1, y = dim2, color = cluster_assignment), alpha = 0.85, size = 1.2) +
      ggplot2::labs(title = "Assigned labels", x = "UMAP1/PCA1", y = "UMAP2/PCA2") +
      ggplot2::coord_fixed() +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

    p_panel <- (p_seed | p_assign) +
      patchwork::plot_annotation(
        title = sprintf("%s: Embedding QC (Seeds + Labels)", nm)
      )

    qc_path <- file.path(
      qc_dir,
      sprintf("qc_embedding_panel_%s.%s", slugify(nm), cfg$qc_plot_format %||% "png")
    )
    ggplot2::ggsave(
      qc_path, p_panel,
      width  = (cfg$qc_plot_width %||% 7) * 2,  # double width for side-by-side
      height = cfg$qc_plot_height %||% 5,
      dpi = 300
    )
    saved_plots <- c(saved_plots, qc_path)
  }
}


  list(
    per_cell = per_cell,
    info = if (length(info)) dplyr::bind_rows(info) else data.frame(),
    plot_paths = saved_plots
  )
}


## ===========================
## Main entry
## ===========================
classify_cells_simple <- function(sce, cfg=CONFIG) {
  feat <- build_features_and_seeds(sce, cfg)
  cl   <- cluster_and_label(sce, feat, cfg)
  per_cell <- cl$per_cell

  ord <- match(colnames(sce), per_cell$cell)
  if (anyNA(ord)) stop("Cell ordering mismatch between SCE and per-cell table")

  seed_factor <- factor(per_cell$seed_label[ord], levels = c("tumor","reference","ambiguous"))
  final_factor <- factor(per_cell$final_label[ord], levels = c("tumor","reference","ambiguous"))

  SummarizedExperiment::colData(sce)$seed_label    <- seed_factor
  SummarizedExperiment::colData(sce)$final_label   <- final_factor
  SummarizedExperiment::colData(sce)$cluster_label <- per_cell$cluster_label[ord]

# ===========================
# QC Output #2: Global biology sanity panel (CD38 + clonotype enrichment)
# ===========================
qc_dir <- cfg$qc_plot_dir %||% file.path("MM_SC_Genomics_Analysis_Outputs", "ClassifyCellsFinal_QC")
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

cd38_vec <- feat$cd38[match(colnames(sce), feat$cell)]
df_cd38 <- data.frame(
  sample = as.character(SummarizedExperiment::colData(sce)[[cfg$sample_col]]),
  final_label = as.character(SummarizedExperiment::colData(sce)$final_label),
  cd38 = as.numeric(cd38_vec),
  stringsAsFactors = FALSE
)
df_cd38 <- df_cd38[is.finite(df_cd38$cd38), , drop = FALSE]

p_cd38 <- ggplot2::ggplot(df_cd38, ggplot2::aes(x = final_label, y = cd38)) +
  ggplot2::geom_violin(trim = TRUE, scale = "width") +
  ggplot2::geom_boxplot(width = 0.15, outlier.size = 0.4) +
  ggplot2::facet_wrap(~ sample, scales = "free_y") +
  ggplot2::labs(title = "CD38 by final_label", x = NULL, y = "CD38") +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

p_clono <- NULL
if ("clonotype_freq" %in% colnames(SummarizedExperiment::colData(sce))) {
  df_clono <- data.frame(
    sample = as.character(SummarizedExperiment::colData(sce)[[cfg$sample_col]]),
    final_label = as.character(SummarizedExperiment::colData(sce)$final_label),
    clonotype_freq = suppressWarnings(as.numeric(SummarizedExperiment::colData(sce)$clonotype_freq)),
    stringsAsFactors = FALSE
  )
  df_clono$clono_bucket <- ifelse(
    is.na(df_clono$clonotype_freq), "missing",
    ifelse(df_clono$clonotype_freq == 1, "top1", "non-top")
  )

  p_clono <- ggplot2::ggplot(df_clono, ggplot2::aes(x = final_label, fill = clono_bucket)) +
    ggplot2::geom_bar(position = "fill") +
    ggplot2::facet_wrap(~ sample) +
    ggplot2::labs(title = "Clonotype enrichment", x = NULL, y = "Proportion") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
          axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

if (!is.null(p_clono)) {
  p_bio <- p_cd38 / p_clono +
    patchwork::plot_annotation(title = "Biology QC (per sample)")
} else {
  p_bio <- p_cd38 + patchwork::plot_annotation(title = "Biology QC (per sample)")
}

bio_path <- file.path(qc_dir, sprintf("qc_biology_panel.%s", cfg$qc_plot_format %||% "png"))
ggplot2::ggsave(bio_path, p_bio,
       width = (cfg$qc_plot_width %||% 7) * 2,
       height = (cfg$qc_plot_height %||% 5) * 2,
       dpi = 300)

  list(
    sce = sce,
    per_cell = per_cell,
    cluster_log = cl$info,
    cluster_plots = cl$plot_paths,
    biology_qc_plot = bio_path,
    config = cfg
  )
}
