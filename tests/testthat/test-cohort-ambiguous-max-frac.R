library(testthat)

make_cohort_vis_file <- function(vis_dir, sample_id, clonotypes) {
  n_cells <- length(clonotypes)
  cell_ids <- paste0(sample_id, "_cell_", seq_len(n_cells))
  vaf <- matrix(0, nrow = 1, ncol = n_cells, dimnames = list("var1", cell_ids))
  cd <- S4Vectors::DataFrame(
    PPID = rep("P1", n_cells),
    Sample = rep(sample_id, n_cells),
    clonotype = clonotypes,
    row.names = cell_ids
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf),
    colData = cd
  )

  umap <- data.frame(
    cell = cell_ids,
    sample = rep(sample_id, n_cells),
    UMAP1 = seq_len(n_cells),
    UMAP2 = rep(0, n_cells),
    stringsAsFactors = FALSE
  )
  clusters <- setNames(rep(1L, n_cells), cell_ids)

  vis_obj <- list(
    sce = sce,
    umap = umap,
    clusters = clusters,
    plots = list(),
    panel_path = NULL
  )
  saveRDS(vis_obj, file.path(vis_dir, paste0(sample_id, ".celltypes_vis.rds")))
}

run_cohort_assign_for_threshold <- function(ambiguous_max_frac) {
  base_dir <- tempfile("cohort_assign_")
  vis_dir <- file.path(base_dir, "vis")
  out_dir <- file.path(base_dir, "out")
  plot_dir <- file.path(base_dir, "plots")
  dir.create(vis_dir, recursive = TRUE, showWarnings = FALSE)

  make_cohort_vis_file(
    vis_dir = vis_dir,
    sample_id = "S1",
    clonotypes = c(rep("TOP", 3), paste0("A", seq_len(10)))
  )

  res <- CellSync::cohort_assign_cell_types(
    vis_dir = vis_dir,
    out_dir = out_dir,
    plot_dir = plot_dir,
    overwrite = TRUE,
    verbose = FALSE,
    summary_path = NULL,
    assign_args = list(
      assignment_mode = "automatic",
      seed_method = "vdj",
      write_plots = FALSE,
      save_panel = FALSE,
      cluster_majority_min = 0.5,
      cluster_min_seed_n = 3L,
      ambiguous_max_frac = ambiguous_max_frac
    )
  )

  list(
    res = res,
    sce = readRDS(file.path(out_dir, "S1.celltypes.rds"))
  )
}

run_cohort_rescue_for_threshold <- function(ambiguous_max_frac) {
  base_dir <- tempfile("cohort_rescue_")
  vis_dir <- file.path(base_dir, "vis")
  out_dir <- file.path(base_dir, "out")
  plot_dir <- file.path(base_dir, "plots")
  dir.create(vis_dir, recursive = TRUE, showWarnings = FALSE)

  make_cohort_vis_file(
    vis_dir = vis_dir,
    sample_id = "S2",
    clonotypes = c(rep("TOP", 3), paste0("B", seq_len(10)))
  )

  res <- CellSync::cohort_rescue_recluster(
    vis_dir = vis_dir,
    out_dir = out_dir,
    plot_dir = plot_dir,
    overwrite = TRUE,
    verbose = FALSE,
    summary_path = NULL,
    assign_args = list(
      assignment_mode = "automatic",
      seed_method = "vdj",
      write_plots = FALSE,
      save_panel = FALSE,
      cluster_majority_min = 0.5,
      cluster_min_seed_n = 3L,
      ambiguous_max_frac = ambiguous_max_frac
    ),
    rescue_args = list(
      min_cells = 1000L,
      write_plots = FALSE,
      save_panel = FALSE
    )
  )

  list(
    res = res,
    sce = readRDS(file.path(out_dir, "S2.celltypes.rds"))
  )
}

test_that("cohort_assign_cell_types forwards ambiguous_max_frac and changes calls", {
  with_override <- run_cohort_assign_for_threshold(0.75)
  no_override <- run_cohort_assign_for_threshold(1)

  expect_equal(with_override$res$status[[1]], "saved")
  expect_equal(no_override$res$status[[1]], "saved")

  with_labels <- as.character(SummarizedExperiment::colData(with_override$sce)$cell_classification)
  no_labels <- as.character(SummarizedExperiment::colData(no_override$sce)$cell_classification)
  expect_true(all(with_labels == "ambiguous"))
  expect_true(all(no_labels == "tumor"))
})

test_that("cohort_rescue_recluster forwards ambiguous_max_frac during assignment", {
  with_override <- run_cohort_rescue_for_threshold(0.75)
  no_override <- run_cohort_rescue_for_threshold(1)

  expect_equal(with_override$res$status[[1]], "saved")
  expect_equal(no_override$res$status[[1]], "saved")
  expect_false(isTRUE(with_override$res$rescued[[1]]))
  expect_false(isTRUE(no_override$res$rescued[[1]]))

  with_labels <- as.character(SummarizedExperiment::colData(with_override$sce)$cell_classification)
  no_labels <- as.character(SummarizedExperiment::colData(no_override$sce)$cell_classification)
  expect_true(all(with_labels == "ambiguous"))
  expect_true(all(no_labels == "tumor"))
})
