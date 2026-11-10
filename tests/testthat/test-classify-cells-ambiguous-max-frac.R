library(testthat)

make_test_sce <- function(clonotypes, sample_id = "S1") {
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

run_cluster_label <- function(clonotypes, ambiguous_max_frac = NULL) {
  sce <- make_test_sce(clonotypes)
  cfg <- CellSync::default_cell_classification_config()
  cfg$seed_method <- "vdj"
  cfg$cluster_majority_min <- 0.5
  cfg$cluster_min_seed_n <- 3L
  if (!is.null(ambiguous_max_frac)) cfg$ambiguous_max_frac <- ambiguous_max_frac

  feat <- CellSync::build_features_and_seeds(sce, cfg)
  cells <- feat$cell
  umap <- matrix(c(seq_along(cells), rep(0, length(cells))), ncol = 2)
  rownames(umap) <- cells
  clusters <- rep(1L, length(cells))

  CellSync::cluster_and_label(
    sce = sce,
    feat = feat,
    cfg = cfg,
    write_plots = FALSE,
    verbose = FALSE,
    umap_coords = list(S1 = umap),
    cluster_ids = list(S1 = clusters)
  )
}

test_that("high ambiguous fraction forces seeded-tumor cluster to ambiguous", {
  clonotypes <- c(rep("TOP", 3), paste0("A", seq_len(10)))
  res <- run_cluster_label(clonotypes)

  expect_true(all(as.character(res$per_cell$cluster_assignment) == "ambiguous"))
  expect_true(all(as.character(res$per_cell$final_label) == "ambiguous"))
  expect_true(all(c("n_seed_ambiguous", "frac_seed_ambiguous", "ambiguous_override_used") %in% colnames(res$info)))
  expect_equal(nrow(res$info), 1)
  expect_equal(res$info$n_seed_ambiguous[[1]], 10)
  expect_equal(res$info$frac_seed_ambiguous[[1]], 10 / 13, tolerance = 1e-8)
  expect_true(isTRUE(res$info$ambiguous_override_used[[1]]))
})

test_that("override can be disabled with ambiguous_max_frac = 1", {
  clonotypes <- c(rep("TOP", 3), paste0("A", seq_len(10)))
  res <- run_cluster_label(clonotypes, ambiguous_max_frac = 1)

  expect_true(all(as.character(res$per_cell$cluster_assignment) == "tumor"))
  expect_true(all(as.character(res$per_cell$final_label) == "tumor"))
  expect_false(isTRUE(res$info$ambiguous_override_used[[1]]))
})

test_that("high ambiguous fraction also blocks seeded-reference cluster calls", {
  clonotypes <- c(rep("TOP", 2), rep(NA_character_, 3), paste0("B", seq_len(16)))
  res_default <- run_cluster_label(clonotypes)
  res_disabled <- run_cluster_label(clonotypes, ambiguous_max_frac = 1)

  expect_true(all(as.character(res_default$per_cell$cluster_assignment) == "ambiguous"))
  expect_true(all(as.character(res_default$per_cell$final_label) == "ambiguous"))
  expect_true(isTRUE(res_default$info$ambiguous_override_used[[1]]))

  expect_true(all(as.character(res_disabled$per_cell$cluster_assignment) == "reference"))
  expect_true(all(as.character(res_disabled$per_cell$final_label) == "reference"))
  expect_false(isTRUE(res_disabled$info$ambiguous_override_used[[1]]))
})

test_that("ambiguous fraction equal to threshold does not trigger override", {
  clonotypes <- c(rep("TOP", 3), paste0("C", seq_len(9))) # 9/12 = 0.75
  res <- run_cluster_label(clonotypes)

  expect_true(all(as.character(res$per_cell$cluster_assignment) == "tumor"))
  expect_true(all(as.character(res$per_cell$final_label) == "tumor"))
  expect_equal(res$info$frac_seed_ambiguous[[1]], 0.75, tolerance = 1e-8)
  expect_false(isTRUE(res$info$ambiguous_override_used[[1]]))
})
