library(testthat)

make_regression_pi_sce <- function(ref_counts, tumor_counts, ref_cells = 100L, tumor_cells = 100L) {
  stopifnot(length(ref_counts) == length(tumor_counts))
  stopifnot(all(ref_counts >= 0L), all(tumor_counts >= 0L))
  stopifnot(all(ref_counts <= ref_cells), all(tumor_counts <= tumor_cells))

  n_var <- length(ref_counts)
  var_ids <- paste0("var_", seq_len(n_var))
  tumor_ids <- paste0("tumor_", seq_len(tumor_cells))
  ref_ids <- paste0("ref_", seq_len(ref_cells))
  cell_ids <- c(tumor_ids, ref_ids)

  ngt <- matrix(0L, nrow = n_var, ncol = length(cell_ids), dimnames = list(var_ids, cell_ids))
  for (i in seq_len(n_var)) {
    if (tumor_counts[i] > 0L) {
      ngt[i, seq_len(tumor_counts[i])] <- 1L
    }
    if (ref_counts[i] > 0L) {
      ngt[i, tumor_cells + seq_len(ref_counts[i])] <- 1L
    }
  }

  vaf <- ifelse(ngt == 1L, 35, 0)
  dp <- matrix(30, nrow = n_var, ncol = length(cell_ids), dimnames = dimnames(ngt))
  gq <- matrix(40, nrow = n_var, ncol = length(cell_ids), dimnames = dimnames(ngt))

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(
      CHROM = rep("chr1", n_var),
      POS = 1000L + seq_len(n_var),
      REF = rep("A", n_var),
      ALT = rep("T", n_var),
      variant_id = var_ids,
      ID = var_ids,
      Gene.refGene = rep("GENE1", n_var),
      Func.refGene = rep("exonic", n_var),
      ExonicFunc.refGene = rep("nonsynonymous SNV", n_var)
    ),
    colData = S4Vectors::DataFrame(
      sample = rep("S1", length(cell_ids)),
      cell_classification = c(rep("tumor", tumor_cells), rep("reference", ref_cells))
    )
  )

  rownames(sce) <- var_ids
  colnames(sce) <- cell_ids
  sce
}

run_regression_pi_call <- function(sce, somatic_ratio_threshold = 3, statistic = "p") {
  CellSync::classify_variants_and_collect(
    sce = sce,
    sample_col = "sample",
    class_col = "cell_classification",
    dp.threshold = 0,
    gq.threshold = 0,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = somatic_ratio_threshold,
    diff.threshold = 0,
    min_mut_cells_tumor = 0,
    min_mut_cells_ref = 0,
    dp.tumor.min = 0,
    dp.ref.min = 0,
    n_min_per_group = 1,
    q_main = 1,
    q_relaxed = 1,
    pvalue_method = "fisher",
    statistic = statistic,
    exclude_intronic = FALSE,
    exclude_synonymous = FALSE,
    protein_coding_only = FALSE,
    restrict_to_panel = FALSE,
    amp_artifact_filter = FALSE,
    verbose = FALSE
  )
}

test_that("fixed barrier gate can pass while ratio gate still blocks somatic call", {
  ref_counts <- c(seq(10L, 48L, by = 2L), 40L)
  tumor_counts <- c(seq(10L, 48L, by = 2L), 90L)

  res <- run_regression_pi_call(
    make_regression_pi_sce(ref_counts = ref_counts, tumor_counts = tumor_counts),
    somatic_ratio_threshold = 10,
    statistic = "p"
  )

  df <- res$plot.df
  outlier <- df["var_21", , drop = FALSE]

  expect_true(all(c("regression_lwr", "regression_upr", "regression_pass", "germline_barrier") %in% colnames(df)))
  expect_equal(nrow(df), length(ref_counts))
  expect_true(is.finite(outlier$regression_lwr[[1]]))
  expect_true(is.finite(outlier$regression_upr[[1]]))
  expect_equal(outlier$germline_barrier[[1]], 0.05)
  expect_true(isTRUE(outlier$regression_pass[[1]]))
  expect_false(isTRUE(outlier$SomaticCall[[1]]))
  expect_lt(outlier$prop_ratio[[1]], 10)
})

test_that("regression bounds stay NA when too few points are available", {
  ref_counts <- c(1L, 5L)
  tumor_counts <- c(5L, 5L)

  res <- run_regression_pi_call(
    make_regression_pi_sce(ref_counts = ref_counts, tumor_counts = tumor_counts, ref_cells = 10L, tumor_cells = 10L),
    somatic_ratio_threshold = 2,
    statistic = "p"
  )

  df <- res$plot.df[order(rownames(res$plot.df)), , drop = FALSE]

  expect_true(all(is.na(df$regression_upr)))
  expect_true(is.finite(df$SomaticCall[[1]]))
})

test_that("BH candidate prefilter still requires ratio gate after barrier pass", {
  ref_counts <- c(seq(10L, 48L, by = 2L), 40L)
  tumor_counts <- c(seq(10L, 48L, by = 2L), 90L)

  res <- run_regression_pi_call(
    make_regression_pi_sce(ref_counts = ref_counts, tumor_counts = tumor_counts),
    somatic_ratio_threshold = 10,
    statistic = "q"
  )

  df <- res$plot.df
  outlier <- df["var_21", , drop = FALSE]

  expect_lt(outlier$prop_ratio[[1]], 10)
  expect_true(isTRUE(outlier$regression_pass[[1]]))
  expect_false(isTRUE(outlier$SomaticCandidate[[1]]))
  expect_equal(outlier$p_adj[[1]], 1)
  expect_true(any(!df$SomaticCandidate & df$p_adj == 1))
})

test_that("variant enrichment plot uses regression smooth and no static abline", {
  ref_counts <- c(seq(10L, 48L, by = 2L), 40L)
  tumor_counts <- c(seq(10L, 48L, by = 2L), 90L)

  res <- run_regression_pi_call(
    make_regression_pi_sce(ref_counts = ref_counts, tumor_counts = tumor_counts),
    somatic_ratio_threshold = 10,
    statistic = "p"
  )

  plot_out <- CellSync::make_variant_enrichment_plot(
    res$plot.df,
    somatic_ratio_threshold = 10,
    label_somatic = FALSE,
    label_loh = FALSE,
    verbose = FALSE
  )

  geom_classes <- vapply(plot_out$plot$layers, function(layer) class(layer$geom)[1], character(1))
  expect_true("GeomRibbon" %in% geom_classes)
})

run_coding_filter_call <- function(sce, ...) {
  CellSync::classify_variants_and_collect(
    sce = sce,
    sample_col = "sample",
    class_col = "cell_classification",
    dp.threshold = 0,
    gq.threshold = 0,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = 1,
    diff.threshold = 0,
    min_mut_cells_tumor = 0,
    min_mut_cells_ref = 0,
    dp.tumor.min = 0,
    dp.ref.min = 0,
    n_min_per_group = 1,
    q_main = 1,
    q_relaxed = 1,
    pvalue_method = "fisher",
    statistic = "p",
    exclude_intronic = FALSE,
    exclude_synonymous = TRUE,
    protein_coding_only = TRUE,
    restrict_to_panel = FALSE,
    amp_artifact_filter = FALSE,
    verbose = FALSE,
    ...
  )
}

make_one_coding_variant_sce <- function() {
  ref_counts <- c(10L, 20L, 30L, 40L, 5L)
  tumor_counts <- c(10L, 20L, 30L, 40L, 50L)
  sce <- make_regression_pi_sce(ref_counts = ref_counts, tumor_counts = tumor_counts)
  SummarizedExperiment::rowData(sce)$Func.refGene <- c(rep("intronic", 4), "exonic")
  SummarizedExperiment::rowData(sce)$ExonicFunc.refGene <- c(rep("", 4), "nonsynonymous SNV")
  sce
}

test_that("default annotation_action = 'label' keeps non-coding variants visible but uncalled", {
  # "label" is the documented default: variants failing the coding filters stay in
  # plot.df with the reason recorded, but are never called somatic.
  res <- run_coding_filter_call(make_one_coding_variant_sce())

  df <- res$plot.df
  expect_equal(nrow(df), 5L)
  expect_setequal(rownames(df), paste0("var_", 1:5))

  failed <- !is.na(df$anno_filter_reason) & nzchar(df$anno_filter_reason)
  expect_equal(rownames(df)[failed], paste0("var_", 1:4))
  expect_false(any(vapply(df$SomaticCall[failed], isTRUE, logical(1))))

  kept <- df["var_5", , drop = FALSE]
  expect_true(is.finite(kept$regression_lwr[[1]]))
  expect_true(is.finite(kept$regression_upr[[1]]))
})

test_that("regression fit uses all variants even when annotation_action = 'filter' retains one variant", {
  res <- run_coding_filter_call(make_one_coding_variant_sce(), annotation_action = "filter")

  df <- res$plot.df
  expect_equal(nrow(df), 1L)
  expect_equal(rownames(df), "var_5")
  expect_true(is.finite(df$regression_lwr[[1]]))
  expect_true(is.finite(df$regression_upr[[1]]))
})

test_that("'label' and 'filter' make the same somatic calls", {
  sce <- make_one_coding_variant_sce()
  lab <- run_coding_filter_call(sce)$plot.df
  fil <- run_coding_filter_call(sce, annotation_action = "filter")$plot.df

  called <- function(df) rownames(df)[vapply(df$SomaticCall, isTRUE, logical(1))]
  expect_identical(called(lab), called(fil))
})
