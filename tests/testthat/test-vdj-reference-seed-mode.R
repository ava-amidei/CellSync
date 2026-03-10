library(testthat)

make_reference_mode_sce <- function(clonotypes, sample_id = "S1") {
  n_cells <- length(clonotypes)
  cell_ids <- paste0("cell_", seq_len(n_cells))
  vaf <- matrix(0, nrow = 1, ncol = n_cells, dimnames = list("var1", cell_ids))
  cd <- S4Vectors::DataFrame(
    PPID = rep("P1", n_cells),
    Sample = rep(sample_id, n_cells),
    clonotype = clonotypes,
    row.names = cell_ids
  )
  SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf),
    colData = cd
  )
}

cluster_labels <- function(res) {
  by_cluster <- split(as.character(res$per_cell$final_label), res$per_cell$cluster_id)
  vapply(by_cluster, function(v) {
    vals <- unique(na.omit(v))
    if (!length(vals)) return(NA_character_)
    vals[[1]]
  }, character(1))
}

test_that("build_features_and_seeds supports configurable VDJ reference seed mode", {
  clonotypes <- c("TOP", "TOP", "A", "B", NA_character_, NA_character_)
  sce <- make_reference_mode_sce(clonotypes)

  cfg_no <- SCynergy::default_cell_classification_config()
  cfg_no$seed_method <- "vdj"
  cfg_no$vdj_reference_seed_mode <- "no_clonotype"
  feat_no <- SCynergy::build_features_and_seeds(sce, cfg_no)

  cfg_other <- SCynergy::default_cell_classification_config()
  cfg_other$seed_method <- "vdj"
  cfg_other$vdj_reference_seed_mode <- "other_clonotype"
  feat_other <- SCynergy::build_features_and_seeds(sce, cfg_other)

  cfg_all <- SCynergy::default_cell_classification_config()
  cfg_all$seed_method <- "vdj"
  cfg_all$vdj_reference_seed_mode <- "other_or_no_clonotype"
  feat_all <- SCynergy::build_features_and_seeds(sce, cfg_all)

  expect_equal(feat_no$cell[feat_no$tumor_seed], c("cell_1", "cell_2"))
  expect_equal(feat_no$cell[feat_no$ref_seed], c("cell_5", "cell_6"))
  expect_equal(feat_other$cell[feat_other$ref_seed], c("cell_3", "cell_4"))
  expect_equal(feat_all$cell[feat_all$ref_seed], c("cell_3", "cell_4", "cell_5", "cell_6"))
})

test_that("automatic assignment changes when VDJ reference seed mode changes", {
  clonotypes <- c(rep("TOP", 5), rep(NA_character_, 5))
  sce <- make_reference_mode_sce(clonotypes)
  cells <- colnames(sce)
  umap <- data.frame(
    cell = cells,
    UMAP1 = seq_along(cells),
    UMAP2 = rep(0, length(cells)),
    stringsAsFactors = FALSE
  )
  clusters <- c(rep(1L, 5), rep(2L, 5))
  names(clusters) <- cells

  cfg_no <- SCynergy::default_cell_classification_config()
  cfg_no$seed_method <- "vdj"
  cfg_no$vdj_reference_seed_mode <- "no_clonotype"
  cfg_no$cluster_majority_min <- 0.5
  cfg_no$cluster_min_seed_n <- 3L

  cfg_other <- cfg_no
  cfg_other$vdj_reference_seed_mode <- "other_clonotype"

  res_no <- SCynergy::assign_cell_types(
    sce = sce,
    umap_coords = umap,
    clusters = clusters,
    assignment_mode = "automatic",
    cfg = cfg_no,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )
  res_other <- SCynergy::assign_cell_types(
    sce = sce,
    umap_coords = umap,
    clusters = clusters,
    assignment_mode = "automatic",
    cfg = cfg_other,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )

  labels_no <- cluster_labels(res_no)
  labels_other <- cluster_labels(res_other)

  expect_equal(unname(labels_no), c("tumor", "reference"))
  expect_equal(unname(labels_other), c("tumor", "ambiguous"))
})

test_that("invalid VDJ reference seed mode errors clearly", {
  sce <- make_reference_mode_sce(c("TOP", NA_character_))
  cfg <- SCynergy::default_cell_classification_config()
  cfg$seed_method <- "vdj"
  cfg$vdj_reference_seed_mode <- "bad_mode"

  expect_error(
    SCynergy::build_features_and_seeds(sce, cfg),
    "vdj_reference_seed_mode must be"
  )
})

test_that("rescue_recluster_assign honors VDJ reference seed mode", {
  clonotypes <- c(rep("TOP", 5), rep(NA_character_, 5))
  sce <- make_reference_mode_sce(clonotypes)
  cells <- colnames(sce)
  cluster_vec <- c(rep(1L, 5), rep(2L, 5))
  names(cluster_vec) <- cells

  umap <- data.frame(
    cell = cells,
    sample = rep("S1", length(cells)),
    UMAP1 = seq_along(cells),
    UMAP2 = rep(0, length(cells)),
    stringsAsFactors = FALSE
  )

  clustered <- list(
    sce = sce,
    per_cell = data.frame(
      cell = cells,
      sample = rep("S1", length(cells)),
      final_label = rep("ambiguous", length(cells)),
      stringsAsFactors = FALSE
    ),
    config = SCynergy::default_cell_classification_config()
  )

  rescue_vis <- list(
    sce = sce,
    umap = umap,
    clusters = cluster_vec,
    plots = list(),
    panel_path = NULL,
    silhouette_before = list(
      scores = data.frame(
        sample = "S1",
        n_cells_total = length(cells),
        n_cells = NA_integer_,
        n_tumor = 0L,
        n_reference = 0L,
        mean_silhouette = NA_real_,
        status = "insufficient_classes",
        stringsAsFactors = FALSE
      ),
      umap_df = umap
    ),
    rescued_samples = "S1",
    config = SCynergy::default_cell_classification_config()
  )

  cfg_no <- list(vdj_reference_seed_mode = "no_clonotype")
  cfg_other <- list(vdj_reference_seed_mode = "other_clonotype")

  res_no <- SCynergy::rescue_recluster_assign(
    clustered = clustered,
    rescue_vis = rescue_vis,
    cfg = cfg_no,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )
  res_other <- SCynergy::rescue_recluster_assign(
    clustered = clustered,
    rescue_vis = rescue_vis,
    cfg = cfg_other,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )

  expect_equal(unname(cluster_labels(res_no)), c("tumor", "reference"))
  expect_equal(unname(cluster_labels(res_other)), c("tumor", "ambiguous"))
})
