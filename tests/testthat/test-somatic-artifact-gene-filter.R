library(testthat)

make_artifact_gene_sce <- function() {
  n_tumor <- 40L
  n_ref <- 80L
  tumor_ids <- paste0("tumor_", seq_len(n_tumor))
  ref_ids <- paste0("ref_", seq_len(n_ref))
  cell_ids <- c(tumor_ids, ref_ids)
  var_ids <- c(
    paste0("noise_", seq_len(4L)),
    "weak_som",
    "strong_som",
    "isolated_som",
    paste0("germline_", seq_len(4L)),
    "bg_var"
  )

  ngt <- matrix(0L, nrow = length(var_ids), ncol = length(cell_ids), dimnames = list(var_ids, cell_ids))
  for (v in paste0("noise_", seq_len(4L))) {
    ngt[v, tumor_ids[1:3]] <- 1L
  }
  ngt["weak_som", tumor_ids[1:4]] <- 1L
  ngt["strong_som", tumor_ids[1:8]] <- 1L
  ngt["isolated_som", tumor_ids[1:4]] <- 1L
  for (i in seq_len(4L)) {
    n <- i * 4L
    ngt[paste0("germline_", i), tumor_ids[seq_len(n)]] <- 1L
    ngt[paste0("germline_", i), ref_ids[seq_len(n)]] <- 1L
  }

  vaf <- ifelse(ngt == 1L, 40, 0)
  dp <- matrix(80, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))
  gq <- matrix(50, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(
      CHROM = rep("chr1", length(var_ids)),
      POS = 1000L + seq_len(length(var_ids)),
      REF = rep("A", length(var_ids)),
      ALT = rep("T", length(var_ids)),
      variant_id = var_ids,
      ID = var_ids,
      Gene.refGene = c(rep("NOISY", 6), "QUIET", rep("BG", 5)),
      Func.refGene = rep("exonic", length(var_ids)),
      ExonicFunc.refGene = rep("nonsynonymous SNV", length(var_ids))
    ),
    colData = S4Vectors::DataFrame(
      sample = rep("S1", length(cell_ids)),
      cell_classification = c(rep("tumor", n_tumor), rep("reference", n_ref))
    )
  )

  rownames(sce) <- var_ids
  colnames(sce) <- cell_ids
  sce
}

run_artifact_gene_call <- function(artifact_gene_filter = TRUE) {
  CellSync::classify_variants_and_collect(
    sce = make_artifact_gene_sce(),
    sample_col = "sample",
    class_col = "cell_classification",
    dp.threshold = 0,
    gq.threshold = 0,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = 1,
    diff.threshold = 0,
    min_mut_cells_tumor = 4,
    min_mut_cells_ref = 0,
    dp.tumor.min = 40,
    dp.ref.min = 30,
    n_min_per_group = 1,
    q_main = 0.05,
    q_relaxed = 0.05,
    pvalue_method = "fisher",
    statistic = "p",
    germline_barrier = 0,
    artifact_gene_filter = artifact_gene_filter,
    noise_prop_ratio_min = 1,
    noise_p_value_max = 0.2,
    noise_min_mut_cells_tumor = 2,
    noise_min_tumor_dp = 40,
    noise_min_ref_dp = 30,
    noise_gene_threshold = 3,
    strong_somatic_min_mut_cells_tumor = 8,
    strong_somatic_p_value_max = 0.01,
    strong_somatic_prop_ratio_min = 8,
    exclude_intronic = FALSE,
    exclude_synonymous = FALSE,
    protein_coding_only = FALSE,
    restrict_to_panel = FALSE,
    amp_artifact_filter = FALSE,
    verbose = FALSE
  )
}

test_that("near-threshold failed variants mark an artifact-prone gene", {
  res <- run_artifact_gene_call()
  df <- res$plot.df

  expect_true(all(df[paste0("noise_", seq_len(4L)), "NoiseVariant"]))
  expect_equal(unique(df[paste0("noise_", seq_len(4L)), "NoiseGeneCount"]), 4L)
  expect_true(all(df[c("noise_1", "weak_som", "strong_som"), "ArtifactGene"]))
  expect_false(isTRUE(df["isolated_som", "ArtifactGene"]))
})

test_that("artifact-prone genes demote weak but not strong somatic calls", {
  res <- run_artifact_gene_call(artifact_gene_filter = TRUE)
  df <- res$plot.df

  expect_true(isTRUE(df["weak_som", "ArtifactGeneDemoted"]))
  expect_false(isTRUE(df["weak_som", "SomaticCall"]))
  expect_true(isTRUE(df["strong_som", "StrongSomatic"]))
  expect_true(isTRUE(df["strong_som", "SomaticCall"]))
  expect_false(isTRUE(df["isolated_som", "ArtifactGeneDemoted"]))
  expect_true(isTRUE(df["isolated_som", "SomaticCall"]))
})

test_that("artifact gene filter can be disabled without removing audit columns", {
  res <- run_artifact_gene_call(artifact_gene_filter = FALSE)
  df <- res$plot.df

  expect_true(isTRUE(df["weak_som", "ArtifactGene"]))
  expect_false(isTRUE(df["weak_som", "ArtifactGeneDemoted"]))
  expect_true(isTRUE(df["weak_som", "SomaticCall"]))
  expect_true(all(c("NoiseVariant", "NoiseGeneCount", "ArtifactGene", "StrongSomatic", "ArtifactGeneDemoted") %in% names(df)))
})
