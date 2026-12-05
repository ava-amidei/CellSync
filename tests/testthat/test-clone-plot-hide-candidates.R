## options(cellsync.clone_plot.hide_candidates = TRUE) hides candidate subclones
## from the circle plot only; they must stay in every returned table.

# On the bundled sample, infer_clones() finds a 68-cell KRAS-only clone and a
# 53-cell KRAS + TP53 clone. A 60-cell minimum makes the smaller one a candidate.
fit_example_clones <- function(out_dir) {
  sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
  som <- classify_variants_and_collect(sce, sample_col = "Sample",
                                       protein_coding_only = FALSE,
                                       exclude_synonymous = FALSE,
                                       verbose = FALSE)
  suppressWarnings(infer_clones(som$sce, out_dir = out_dir,
                                clone_candidate_min_cells = 60L,
                                verbose = FALSE))
}

# Count the clone (parent) circles the plot draws: each is drawn once with
# symbols() at line width 1.5; the cell dots inside use a thinner line.
count_drawn_clones <- function(hide, out_dir) {
  drawn <- 0L
  local_mocked_bindings(
    symbols = function(..., lwd = 1) {
      if (isTRUE(all.equal(lwd, 1.5))) drawn <<- drawn + 1L
      invisible(NULL)
    },
    .package = "CellSync"
  )
  withr::local_options(cellsync.clone_plot.hide_candidates = hide)
  fit <- fit_example_clones(out_dir)
  list(fit = fit, drawn = drawn, out_dir = out_dir)
}

test_that("candidate subclones are drawn by default", {
  res <- count_drawn_clones(hide = FALSE, out_dir = withr::local_tempdir())
  cs <- res$fit$clone_info$clone_summary
  expect_equal(nrow(cs), 2L)
  expect_equal(sum(!cs$is_resolved), 1L)
  # Drawn once in the PNG and once in the PDF.
  expect_equal(res$drawn, 2L * nrow(cs))
})

test_that("hide_candidates drops them from the plot but not the tables", {
  res <- count_drawn_clones(hide = TRUE, out_dir = withr::local_tempdir())
  cs <- res$fit$clone_info$clone_summary
  expect_equal(nrow(cs), 2L)
  expect_identical(cs$resolution_status[cs$n_cells == 53L], "candidate_subclone")
  expect_equal(res$drawn, 2L * sum(cs$is_resolved))
  expect_true(file.exists(file.path(res$out_dir, "step6_circle_plot_TAP-0000.png")))
  saved <- utils::read.csv(file.path(res$out_dir, "step6_final_clones_summary_TAP-0000.csv"))
  expect_equal(nrow(saved), 2L)
})
