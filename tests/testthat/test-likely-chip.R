library(testthat)

make_likely_chip_sce <- function() {
  n_tumor <- 20L
  n_ref <- 20L
  tumor_ids <- paste0("tumor_", seq_len(n_tumor))
  ref_ids <- paste0("ref_", seq_len(n_ref))
  cell_ids <- c(tumor_ids, ref_ids)
  var_ids <- c("chip_var", "som_var", "bg_var1", "bg_var2")

  ngt <- matrix(0L, nrow = length(var_ids), ncol = length(cell_ids), dimnames = list(var_ids, cell_ids))
  ngt["chip_var", c(tumor_ids[1:6], ref_ids[1:6])] <- 1L
  ngt["som_var", tumor_ids[1:12]] <- 1L
  ngt["bg_var1", c(tumor_ids[1:4], ref_ids[1:4])] <- 1L
  ngt["bg_var2", c(tumor_ids[1:2], ref_ids[1:2])] <- 1L

  vaf <- matrix(0, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))
  vaf["chip_var", ngt["chip_var", ] == 1L] <- 40
  vaf["som_var", ngt["som_var", ] == 1L] <- 40
  vaf["bg_var1", ngt["bg_var1", ] == 1L] <- 20
  vaf["bg_var2", ngt["bg_var2", ] == 1L] <- 20

  dp <- matrix(20, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))
  gq <- matrix(40, nrow = nrow(ngt), ncol = ncol(ngt), dimnames = dimnames(ngt))

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(
      CHROM = rep("chr1", length(var_ids)),
      POS = 1000L + seq_len(length(var_ids)),
      REF = rep("A", length(var_ids)),
      ALT = rep("T", length(var_ids)),
      variant_id = var_ids,
      ID = var_ids,
      Gene.refGene = c("TET2", "TP53", "DNMT3A", "ASXL1"),
      Func.refGene = rep("exonic", length(var_ids)),
      ExonicFunc.refGene = rep("nonsynonymous SNV", length(var_ids)),
      AAChange.refGene = c(
        "TET2:NM_001127208:exon1:c.G3C:p.G1A",
        "TP53:NM_000546:exon2:c.C4T:p.R2C",
        "DNMT3A:NM_022552:exon3:c.G5A:p.G2D",
        "ASXL1:NM_015338:exon4:c.G6A:p.G2S"
      ),
      CLNSIG = c("Pathogenic/Likely_pathogenic", "Pathogenic", "Benign", "Uncertain_significance")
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

test_that("Likely CHIP variants are reclassified and labeled without changing somatic calls", {
  res <- SCynergy::classify_variants_and_collect(
    sce = make_likely_chip_sce(),
    sample_col = "sample",
    class_col = "cell_classification",
    dp.threshold = 0,
    gq.threshold = 0,
    vaf.threshold = 0,
    malignant.prop.threshold = 0,
    non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = 2,
    diff.threshold = 0,
    min_mut_cells_tumor = 5,
    min_mut_cells_ref = 0,
    dp.tumor.min = 0,
    dp.ref.min = 0,
    n_min_per_group = 1,
    q_main = 1,
    q_relaxed = 1,
    pvalue_method = "fisher",
    statistic = "p",
    exclude_intronic = FALSE,
    exclude_synonymous = FALSE,
    protein_coding_only = FALSE,
    restrict_to_panel = FALSE,
    amp_artifact_filter = FALSE,
    verbose = FALSE
  )

  rd <- SummarizedExperiment::rowData(res$sce)
  vt_mat <- S4Vectors::metadata(res$sce)$variant_type_matrix
  chip_row <- res$plot.df["chip_var", , drop = FALSE]
  som_row <- res$plot.df["som_var", , drop = FALSE]

  expect_equal(as.character(rd$variant_type[rownames(rd) == "chip_var"]), "Likely CHIP")
  expect_equal(as.character(rd$variant_type[rownames(rd) == "som_var"]), "Somatic")
  expect_equal(vt_mat["chip_var", "S1"], "likely_chip")
  expect_true(isTRUE(chip_row$LikelyCHIPCall[[1]]))
  expect_equal(chip_row$Type[[1]], "Likely CHIP")
  expect_equal(chip_row$LikelyCHIPMedianDepth[[1]], 20)
  expect_equal(chip_row$LikelyCHIPHighVAFCells[[1]], 12L)
  expect_false(isTRUE(chip_row$SomaticCall[[1]]))
  expect_true(isTRUE(som_row$SomaticCall[[1]]))
  expect_false(isTRUE(som_row$LikelyCHIPCall[[1]]))

  plot_out <- SCynergy::make_variant_enrichment_plot(
    res$plot.df,
    somatic_ratio_threshold = 2,
    label_somatic = FALSE,
    label_loh = FALSE,
    verbose = FALSE
  )

  expect_true(isTRUE(plot_out$data["chip_var", "LikelyCHIPFlag"]))
  label_layers <- Filter(function(layer) identical(class(layer$geom)[1], "GeomTextRepel"), plot_out$plot$layers)
  layer_labels <- unlist(lapply(label_layers, function(layer) {
    if (is.null(layer$data) || !"Label" %in% colnames(layer$data)) return(character(0))
    as.character(layer$data$Label)
  }))
  expect_true("TET2 G1A" %in% layer_labels)
  expect_false("TP53 R2C" %in% layer_labels)
})
