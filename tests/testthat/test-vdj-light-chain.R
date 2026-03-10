library(testthat)

make_vdj_light_test_sce <- function() {
  cell_ids <- c("cell1", "cell2", "cell3")
  base_counts <- matrix(0, nrow = 1, ncol = length(cell_ids), dimnames = list("var1", cell_ids))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = base_counts),
    colData = S4Vectors::DataFrame(Sample = rep("S1", length(cell_ids)), row.names = cell_ids)
  )

  vdj_genes <- c("IGHV1", "IGHD1", "IGHJ1", "IGKV1", "IGKJ1", "IGLV2", "IGLJ2")
  vdj_counts <- matrix(0, nrow = length(vdj_genes), ncol = length(cell_ids),
                       dimnames = list(vdj_genes, cell_ids))

  vdj_counts[c("IGHV1", "IGHD1", "IGHJ1"), "cell1"] <- c(12, 12, 12)
  vdj_counts[c("IGKV1", "IGKJ1"), "cell1"] <- c(8, 8)

  vdj_counts[c("IGHV1", "IGHD1", "IGHJ1"), "cell2"] <- c(10, 10, 10)
  vdj_counts[c("IGLV2", "IGLJ2"), "cell2"] <- c(7, 7)

  vdj_counts[c("IGHV1", "IGHD1", "IGHJ1"), "cell3"] <- c(9, 9, 9)
  vdj_counts[c("IGLV2", "IGLJ2"), "cell3"] <- c(6, 6)

  vdj_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = vdj_counts))
  SingleCellExperiment::altExp(sce, "VDJ") <- vdj_sce
  sce
}

test_that("add_vdj_to_coldata supports light_chain_only and vdj_chain = light", {
  sce <- make_vdj_light_test_sce()

  res_alias <- SCynergy::add_vdj_to_coldata(sce, light_chain_only = TRUE, verbose = FALSE)
  cd_alias <- as.data.frame(SummarizedExperiment::colData(res_alias$sce))
  expect_true(all(c(
    "PrimaryClonotype", "clonotype_freq",
    "PrimaryHeavyClonotype", "heavy_clonotype_freq",
    "PrimaryLightClonotype", "light_clonotype_freq",
    "selected_primary_clonotype", "selected_clonotype_freq", "selected_vdj_chain"
  ) %in% colnames(cd_alias)))
  expect_equal(as.character(cd_alias$selected_primary_clonotype), as.character(cd_alias$PrimaryLightClonotype))
  expect_equal(as.numeric(cd_alias$selected_clonotype_freq), as.numeric(cd_alias$light_clonotype_freq))
  expect_true(all(as.character(cd_alias$selected_vdj_chain) == "light"))

  res_chain <- SCynergy::add_vdj_to_coldata(sce, vdj_chain = "light", verbose = FALSE)
  cd_chain <- as.data.frame(SummarizedExperiment::colData(res_chain$sce))
  expect_equal(as.character(cd_chain$selected_primary_clonotype), as.character(cd_chain$PrimaryLightClonotype))
  expect_equal(as.numeric(cd_chain$selected_clonotype_freq), as.numeric(cd_chain$light_clonotype_freq))
  expect_true(all(as.character(cd_chain$selected_vdj_chain) == "light"))

  expect_error(
    SCynergy::add_vdj_to_coldata(sce, vdj_chain = "heavy", light_chain_only = TRUE, verbose = FALSE),
    "cannot be combined"
  )
})

test_that("cohort_add_vdj forwards light_chain_only", {
  base_dir <- tempfile("cohort_vdj_light_")
  qc_dir <- file.path(base_dir, "qc")
  out_dir <- file.path(base_dir, "vdj")
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(make_vdj_light_test_sce(), file.path(qc_dir, "S1.qc.rds"))

  res <- SCynergy::cohort_add_vdj(
    qc_dir = qc_dir,
    out_dir = out_dir,
    overwrite = TRUE,
    verbose = FALSE,
    light_chain_only = TRUE
  )

  expect_equal(res$status[[1]], "saved")
  out_path <- file.path(out_dir, "S1.vdj.rds")
  expect_true(file.exists(out_path))

  sce_out <- readRDS(out_path)
  cd <- as.data.frame(SummarizedExperiment::colData(sce_out))
  expect_equal(as.character(cd$selected_primary_clonotype), as.character(cd$PrimaryLightClonotype))
  expect_equal(as.numeric(cd$selected_clonotype_freq), as.numeric(cd$light_clonotype_freq))
  expect_true(all(as.character(cd$selected_vdj_chain) == "light"))
})
