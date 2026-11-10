library(testthat)

make_sce_with_clonotypes <- function(clonotypes, sample_id = "S1") {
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

run_vdj_sparsity_case <- function(clonotypes, clusters, cfg_overrides = list()) {
  stopifnot(length(clonotypes) == length(clusters))
  sce <- make_sce_with_clonotypes(clonotypes)
  cfg <- CellSync::default_cell_classification_config()
  cfg$seed_method <- "vdj"
  cfg$cluster_majority_min <- 0.5
  cfg$cluster_min_seed_n <- 3L
  if (length(cfg_overrides)) {
    for (nm in names(cfg_overrides)) cfg[[nm]] <- cfg_overrides[[nm]]
  }

  feat <- CellSync::build_features_and_seeds(sce, cfg)
  umap <- matrix(c(seq_along(feat$cell), rep(0, length(feat$cell))), ncol = 2)
  rownames(umap) <- feat$cell

  CellSync::cluster_and_label(
    sce = sce,
    feat = feat,
    cfg = cfg,
    write_plots = FALSE,
    verbose = FALSE,
    umap_coords = list(S1 = umap),
    cluster_ids = list(S1 = as.integer(clusters))
  )
}

cluster_assignments <- function(res, clusters) {
  by_cluster <- split(as.character(res$per_cell$cluster_assignment), clusters)
  vapply(by_cluster, function(v) {
    vals <- unique(na.omit(v))
    if (!length(vals)) return(NA_character_)
    vals[[1]]
  }, character(1))
}

make_sparse_reference_heavy_case <- function() {
  cl1 <- c(rep("TOP", 2), rep(NA_character_, 30), paste0("C1_", seq_len(10)))
  cl2 <- c(rep("TOP", 18), rep(NA_character_, 30), paste0("C2_", seq_len(40)))
  cl3 <- c(rep("TOP", 1), rep(NA_character_, 20), paste0("C3_", seq_len(10)))
  list(
    clonotypes = c(cl1, cl2, cl3),
    clusters = c(
      rep(1L, length(cl1)),
      rep(2L, length(cl2)),
      rep(3L, length(cl3))
    )
  )
}

test_that("VDJ sparsity correction rescues tumor cluster only when enabled", {
  case <- make_sparse_reference_heavy_case()

  res_off <- run_vdj_sparsity_case(
    clonotypes = case$clonotypes,
    clusters = case$clusters,
    cfg_overrides = list(vdj_sparsity_correction = FALSE)
  )
  off_labels <- cluster_assignments(res_off, case$clusters)
  expect_equal(unname(off_labels), c("reference", "reference", "reference"))
  expect_false(any(as.character(res_off$per_cell$final_label) == "tumor"))
  expect_false(any(res_off$info$sparsity_correction_used, na.rm = TRUE))

  res_on <- run_vdj_sparsity_case(
    clonotypes = case$clonotypes,
    clusters = case$clusters,
    cfg_overrides = list(vdj_sparsity_correction = TRUE)
  )
  on_labels <- cluster_assignments(res_on, case$clusters)
  expect_equal(unname(on_labels), c("reference", "tumor", "reference"))
  expect_true(any(as.character(res_on$per_cell$final_label) == "tumor"))
  expect_true(any(res_on$info$sparsity_correction_used, na.rm = TRUE))
})

test_that("VDJ sparsity correction respects strict seed-count guards", {
  cl1 <- c(rep("TOP", 2), rep(NA_character_, 30), paste0("D1_", seq_len(10)))
  cl2 <- c(rep("TOP", 4), rep(NA_character_, 6), paste0("D2_", seq_len(20)))
  cl3 <- c(rep("TOP", 1), rep(NA_character_, 20), paste0("D3_", seq_len(10)))
  clonotypes <- c(cl1, cl2, cl3)
  clusters <- c(rep(1L, length(cl1)), rep(2L, length(cl2)), rep(3L, length(cl3)))

  res <- run_vdj_sparsity_case(
    clonotypes = clonotypes,
    clusters = clusters,
    cfg_overrides = list(vdj_sparsity_correction = TRUE)
  )
  labels <- cluster_assignments(res, clusters)
  expect_equal(unname(labels), c("reference", "reference", "reference"))
  expect_false(any(as.character(res$per_cell$final_label) == "tumor"))
  expect_false(any(res$info$sparsity_correction_used, na.rm = TRUE))
})

test_that("VDJ sparsity correction does not run when tumor already assigned", {
  cl1 <- c(rep("TOP", 2), rep(NA_character_, 30), paste0("E1_", seq_len(10)))
  cl2 <- c(rep("TOP", 25), rep(NA_character_, 20), paste0("E2_", seq_len(15)))
  cl3 <- c(rep("TOP", 1), rep(NA_character_, 20), paste0("E3_", seq_len(10)))
  clonotypes <- c(cl1, cl2, cl3)
  clusters <- c(rep(1L, length(cl1)), rep(2L, length(cl2)), rep(3L, length(cl3)))

  res <- run_vdj_sparsity_case(
    clonotypes = clonotypes,
    clusters = clusters,
    cfg_overrides = list(vdj_sparsity_correction = TRUE)
  )
  labels <- cluster_assignments(res, clusters)
  expect_equal(unname(labels), c("reference", "tumor", "reference"))
  expect_equal(sum(unname(labels) == "tumor"), 1)
  expect_false(any(res$info$sparsity_correction_used, na.rm = TRUE))
})
