library(testthat)

make_rescue_test_sce <- function(clonotypes, sample_id = "S1") {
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

rescue_sparse_case <- function() {
  cl1 <- c(rep("TOP", 2), rep(NA_character_, 30), paste0("R1_", seq_len(10)))
  cl2 <- c(rep("TOP", 18), rep(NA_character_, 30), paste0("R2_", seq_len(40)))
  cl3 <- c(rep("TOP", 1), rep(NA_character_, 20), paste0("R3_", seq_len(10)))
  list(
    clonotypes = c(cl1, cl2, cl3),
    clusters = c(
      rep(1L, length(cl1)),
      rep(2L, length(cl2)),
      rep(3L, length(cl3))
    )
  )
}

run_rescue_assign <- function(vdj_sparsity_correction = FALSE) {
  case <- rescue_sparse_case()
  sce <- make_rescue_test_sce(case$clonotypes)
  cell_ids <- colnames(sce)

  umap <- data.frame(
    cell = cell_ids,
    sample = rep("S1", length(cell_ids)),
    UMAP1 = seq_along(cell_ids),
    UMAP2 = rep(0, length(cell_ids)),
    stringsAsFactors = FALSE
  )
  cluster_vec <- as.integer(case$clusters)
  names(cluster_vec) <- cell_ids

  clustered <- list(
    sce = sce,
    per_cell = data.frame(
      cell = cell_ids,
      sample = rep("S1", length(cell_ids)),
      final_label = rep("ambiguous", length(cell_ids)),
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
        n_cells_total = length(cell_ids),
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

  SCynergy::rescue_recluster_assign(
    clustered = clustered,
    rescue_vis = rescue_vis,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE,
    vdj_sparsity_correction = vdj_sparsity_correction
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

test_that("rescue_recluster_assign exposes VDJ sparsity correction option", {
  res_off <- run_rescue_assign(vdj_sparsity_correction = FALSE)
  labels_off <- cluster_labels(res_off)
  expect_equal(unname(labels_off), c("reference", "reference", "reference"))
  expect_false(any(as.character(res_off$per_cell$final_label) == "tumor"))
  expect_false(any(res_off$cluster_log$sparsity_correction_used, na.rm = TRUE))

  res_on <- run_rescue_assign(vdj_sparsity_correction = TRUE)
  labels_on <- cluster_labels(res_on)
  expect_equal(unname(labels_on), c("reference", "tumor", "reference"))
  expect_true(any(as.character(res_on$per_cell$final_label) == "tumor"))
  expect_true(any(res_on$cluster_log$sparsity_correction_used, na.rm = TRUE))
})
