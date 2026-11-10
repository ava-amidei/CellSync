library(testthat)

make_fisher_depth_sce <- function(include_unknown = FALSE) {
  tumor_ids <- paste0("tumor_", seq_len(10L))
  ref_ids <- paste0("ref_", seq_len(10L))
  cell_ids <- c(tumor_ids, ref_ids)
  var_ids <- c("som_var", "bg_var")

  ngt <- matrix(0L, nrow = length(var_ids), ncol = length(cell_ids), dimnames = list(var_ids, cell_ids))
  ngt["som_var", tumor_ids[1:5]] <- 1L
  ngt["bg_var", c(tumor_ids[1:2], ref_ids[1:2])] <- 1L

  if (isTRUE(include_unknown)) {
    ngt["som_var", c(tumor_ids[9:10], ref_ids[9:10])] <- 3L
  }

  vaf <- ifelse(ngt == 1L, 40, 0)
  vaf[ngt == 3L] <- NA_real_
  dp <- matrix(50, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))
  gq <- matrix(50, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))

  dp["som_var", c(tumor_ids[6:10], ref_ids[6:10])] <- 5
  gq["som_var", c(tumor_ids[8:10], ref_ids[8:10])] <- 5
  if (isTRUE(include_unknown)) {
    dp["som_var", c(tumor_ids[9:10], ref_ids[9:10])] <- 50
    gq["som_var", c(tumor_ids[9:10], ref_ids[9:10])] <- 50
  }

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(
      CHROM = rep("chr1", length(var_ids)),
      POS = 1000L + seq_len(length(var_ids)),
      REF = rep("A", length(var_ids)),
      ALT = rep("T", length(var_ids)),
      variant_id = var_ids,
      ID = var_ids,
      Gene.refGene = c("TP53", "KRAS"),
      Func.refGene = rep("exonic", length(var_ids)),
      ExonicFunc.refGene = rep("nonsynonymous SNV", length(var_ids))
    ),
    colData = S4Vectors::DataFrame(
      sample = rep("S1", length(cell_ids)),
      cell_classification = c(rep("tumor", length(tumor_ids)), rep("reference", length(ref_ids)))
    )
  )

  rownames(sce) <- var_ids
  colnames(sce) <- cell_ids
  sce
}

run_fisher_depth_call <- function(sce, dp.threshold = 0, dp.tumor.min = NULL, dp.ref.min = NULL) {
  CellSync::classify_variants_and_collect(
    sce = sce,
    sample_col = "sample",
    class_col = "cell_classification",
    dp.threshold = dp.threshold,
    gq.threshold = dp.threshold,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = 1,
    diff.threshold = 0,
    min_mut_cells_tumor = 1,
    min_mut_cells_ref = 0,
    dp.tumor.min = dp.tumor.min,
    dp.ref.min = dp.ref.min,
    n_min_per_group = 1,
    q_main = 1,
    q_relaxed = 1,
    pvalue_method = "fisher",
    statistic = "p",
    germline_barrier = 0,
    exclude_intronic = FALSE,
    exclude_synonymous = FALSE,
    protein_coding_only = FALSE,
    restrict_to_panel = FALSE,
    amp_artifact_filter = FALSE,
    verbose = FALSE
  )
}

test_that("Fisher p-values use observed genotypes independent of DP and GQ filters", {
  sce <- make_fisher_depth_sce()
  loose <- run_fisher_depth_call(sce, dp.threshold = 0)
  strict <- run_fisher_depth_call(sce, dp.threshold = 30)

  loose_row <- loose$plot.df["som_var", , drop = FALSE]
  strict_row <- strict$plot.df["som_var", , drop = FALSE]

  expect_equal(strict_row$p_value[[1]], loose_row$p_value[[1]])
  expect_lt(strict_row$n_vaf_tumor[[1]], loose_row$n_vaf_tumor[[1]])
  expect_lt(strict_row$n_vaf_ref[[1]], loose_row$n_vaf_ref[[1]])
})

test_that("depth gates still control final somatic calls when Fisher p-value is unchanged", {
  sce <- make_fisher_depth_sce()
  passing <- run_fisher_depth_call(sce, dp.threshold = 0, dp.tumor.min = 1, dp.ref.min = 1)
  blocked <- run_fisher_depth_call(sce, dp.threshold = 0, dp.tumor.min = 40, dp.ref.min = 40)

  passing_row <- passing$plot.df["som_var", , drop = FALSE]
  blocked_row <- blocked$plot.df["som_var", , drop = FALSE]

  expect_equal(blocked_row$p_value[[1]], passing_row$p_value[[1]])
  expect_true(isTRUE(passing_row$SomaticCall[[1]]))
  expect_false(isTRUE(blocked_row$SomaticCall[[1]]))
})

test_that("Fisher totals exclude unknown genotype calls without using DP or GQ filters", {
  sce <- make_fisher_depth_sce(include_unknown = TRUE)
  res <- run_fisher_depth_call(sce, dp.threshold = 30)
  row <- res$plot.df["som_var", , drop = FALSE]
  expected <- stats::fisher.test(
    matrix(c(5L, 3L, 0L, 8L), nrow = 2, byrow = TRUE),
    alternative = "greater"
  )$p.value

  expect_equal(row$p_value[[1]], expected)
  expect_equal(row$n_vaf_tumor[[1]], 5)
  expect_equal(row$n_vaf_ref[[1]], 5)
})
