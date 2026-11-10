library(testthat)

make_marker_type_sce <- function(sample_id = "S1") {
  cell_ids <- c(
    paste0("aml_", seq_len(3)),
    paste0("t_", seq_len(3)),
    paste0("b_", seq_len(3))
  )
  vaf <- matrix(0, nrow = 1, ncol = length(cell_ids), dimnames = list("var1", cell_ids))
  cd <- S4Vectors::DataFrame(
    PPID = rep("P1", length(cell_ids)),
    Sample = rep(sample_id, length(cell_ids)),
    clonotype = NA_character_,
    row.names = cell_ids
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf),
    colData = cd
  )

  protein_markers <- c("CD33", "CD13", "CD34", "CD117", "HLA-DR", "CD7", "CD3", "CD19")
  prot <- matrix(0, nrow = length(protein_markers), ncol = length(cell_ids),
                 dimnames = list(protein_markers, cell_ids))

  prot[c("CD33", "CD13", "CD34", "CD117", "HLA-DR"), grepl("^aml_", cell_ids)] <- 5
  prot[c("CD7", "CD3"), grepl("^t_", cell_ids)] <- 5
  prot["CD19", grepl("^b_", cell_ids)] <- 5

  prot_sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(clr = prot)
  )
  SingleCellExperiment::altExp(sce, "Protein") <- prot_sce
  sce
}

make_variant_type_sce <- function(sample_id = "S1") {
  cell_ids <- paste0("cell_", seq_len(6))
  row_ids <- c("var_npm1_a", "var_npm1_b", "var_flt3")
  vaf <- matrix(
    c(
      0.45, 0.00, 0.00, 0.00, 0.98, 0.00,
      0.00, 0.92, 0.00, 0.00, 0.00, 0.00,
      0.00, 0.00, 0.52, 0.00, 0.00, 0.00
    ),
    nrow = length(row_ids),
    byrow = TRUE,
    dimnames = list(row_ids, cell_ids)
  )
  ngt <- matrix(
    c(
      1, 0, 3, 0, 2, 0,
      0, 2, 3, 0, 0, 0,
      0, 0, 1, 0, 0, 3
    ),
    nrow = length(row_ids),
    byrow = TRUE,
    dimnames = list(row_ids, cell_ids)
  )
  cd <- S4Vectors::DataFrame(
    PPID = rep("P1", length(cell_ids)),
    Sample = rep(sample_id, length(cell_ids)),
    clonotype = NA_character_,
    row.names = cell_ids
  )
  rd <- S4Vectors::DataFrame(
    Gene = c("NPM1", "NPM1", "FLT3"),
    variant_id = c("NPM1_mutA", "NPM1_mutB", "FLT3_mutA"),
    row.names = row_ids
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, NGT = ngt),
    colData = cd,
    rowData = rd
  )

  prot <- matrix(
    c(
      6, 6, 5, 0, 0, 0,
      0, 0, 0, 6, 6, 5,
      5, 5, 4, 1, 1, 1
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("CD33", "CD3", "CD19"), cell_ids)
  )
  prot_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(clr = prot))
  SingleCellExperiment::altExp(sce, "Protein") <- prot_sce
  sce
}

test_that("assign_cell_types adds marker-based cell type labels with arbitrary class names", {
  sce <- make_marker_type_sce()
  cells <- colnames(sce)
  umap <- matrix(
    c(
      rep(0, 3), rep(1, 3), rep(2, 3),
      c(0, 0.2, 0.4, 2, 2.2, 2.4, 4, 4.2, 4.4)
    ),
    ncol = 2,
    dimnames = list(cells, c("UMAP1", "UMAP2"))
  )
  clusters <- setNames(rep(1:3, each = 3), cells)

  marker_spec <- list(
    MalignantLike = list(
      positive = c("CD33", "CD13", "CD34", "CD117", "HLA-DR"),
      negative = c("CD7", "CD3", "CD19")
    ),
    TLineage = list(
      positive = c("CD7", "CD3"),
      negative = "CD19"
    ),
    BLineage = list(
      positive = "CD19",
      negative = c("CD7", "CD3")
    )
  )

  res <- CellSync::assign_cell_types(
    sce = sce,
    umap_coords = umap,
    clusters = clusters,
    assignment_mode = "automatic",
    cfg = list(
      seed_method = "protein",
      high_tumor_exprs = c("CD33", "CD13", "CD34", "CD117", "HLA-DR"),
      high_ref_exprs = c("CD7", "CD3", "CD19")
    ),
    protein_assay = "clr",
    cluster_assay = "protein",
    cell_type_markers = marker_spec,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )

  expect_true(all(c("marker_cell_type", "marker_cell_type_cluster") %in% colnames(res$per_cell)))

  marker_by_cell <- setNames(as.character(res$per_cell$marker_cell_type), res$per_cell$cell)
  expect_equal(
    unname(marker_by_cell[cells]),
    c(rep("MalignantLike", 3), rep("TLineage", 3), rep("BLineage", 3))
  )

  marker_by_cluster <- setNames(as.character(res$per_cell$marker_cell_type_cluster), res$per_cell$cell)
  expect_equal(
    unname(marker_by_cluster[cells]),
    c(rep("MalignantLike", 3), rep("TLineage", 3), rep("BLineage", 3))
  )

  expect_equal(
    as.character(SummarizedExperiment::colData(res$sce)$marker_cell_type),
    c(rep("MalignantLike", 3), rep("TLineage", 3), rep("BLineage", 3))
  )
  expect_equal(
    as.character(SummarizedExperiment::colData(res$sce)$marker_cell_type_cluster),
    c(rep("MalignantLike", 3), rep("TLineage", 3), rep("BLineage", 3))
  )

  expect_equal(
    S4Vectors::metadata(res$sce)$cell_classification_marker_cell_type_classes,
    c("MalignantLike", "TLineage", "BLineage")
  )
  expect_true(all(c("MalignantLike", "TLineage", "BLineage") %in% colnames(S4Vectors::metadata(res$sce)$cell_classification_marker_scores)))
  expect_true(all(as.character(res$per_cell$final_label) %in% c("tumor", "reference", "ambiguous")))
  expect_true("umap_marker_cell_type" %in% names(res$plots))
  expect_true("umap_marker_cell_type_per_cell" %in% names(res$plots))
  expect_s3_class(res$plots$umap_marker_cell_type, "ggplot")
  expect_s3_class(res$plots$umap_marker_cell_type_per_cell, "ggplot")
})

test_that("marker cell type cluster labels use strict majority and drive the UMAP panel", {
  sce <- make_marker_type_sce()
  cells <- colnames(sce)
  umap <- matrix(
    c(
      rep(0, 3), rep(1, 3), rep(2, 3),
      c(0, 0.2, 0.4, 2, 2.2, 2.4, 4, 4.2, 4.4)
    ),
    ncol = 2,
    dimnames = list(cells, c("UMAP1", "UMAP2"))
  )
  clusters <- setNames(c(1, 2, 2, 1, 2, 3, 1, 3, 3), cells)

  marker_spec <- list(
    MalignantLike = list(
      positive = c("CD33", "CD13", "CD34", "CD117", "HLA-DR"),
      negative = c("CD7", "CD3", "CD19")
    ),
    TLineage = list(
      positive = c("CD7", "CD3"),
      negative = "CD19"
    ),
    BLineage = list(
      positive = "CD19",
      negative = c("CD7", "CD3")
    )
  )

  res <- CellSync::assign_cell_types(
    sce = sce,
    umap_coords = umap,
    clusters = clusters,
    assignment_mode = "automatic",
    cfg = list(
      seed_method = "protein",
      high_tumor_exprs = c("CD33", "CD13", "CD34", "CD117", "HLA-DR"),
      high_ref_exprs = c("CD7", "CD3", "CD19")
    ),
    protein_assay = "clr",
    cluster_assay = "protein",
    cell_type_markers = marker_spec,
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )

  expect_equal(
    unname(setNames(as.character(res$per_cell$marker_cell_type), res$per_cell$cell)[cells]),
    c(
      "MalignantLike", "MalignantLike", "MalignantLike",
      "TLineage", "TLineage", "TLineage",
      "BLineage", "BLineage", "BLineage"
    )
  )

  expected_cluster <- c(
    "ambiguous", "MalignantLike", "MalignantLike",
    "ambiguous", "MalignantLike", "BLineage",
    "ambiguous", "BLineage", "BLineage"
  )
  expect_equal(
    unname(setNames(as.character(res$per_cell$marker_cell_type_cluster), res$per_cell$cell)[cells]),
    expected_cluster
  )

  plot_marker <- setNames(
    as.character(res$plots$umap_marker_cell_type$data$marker_cell_type),
    res$plots$umap_marker_cell_type$data$cell
  )
  expect_equal(unname(plot_marker[cells]), expected_cluster)

  plot_marker_per_cell <- setNames(
    as.character(res$plots$umap_marker_cell_type_per_cell$data$marker_cell_type_per_cell),
    res$plots$umap_marker_cell_type_per_cell$data$cell
  )
  expect_equal(
    unname(plot_marker_per_cell[cells]),
    c(
      "MalignantLike", "MalignantLike", "MalignantLike",
      "TLineage", "TLineage", "TLineage",
      "BLineage", "BLineage", "BLineage"
    )
  )
})

test_that("marker cell type cluster classes can override final_label", {
  sce <- make_marker_type_sce()
  cells <- colnames(sce)
  umap <- matrix(
    c(
      rep(0, 3), rep(1, 3), rep(2, 3),
      c(0, 0.2, 0.4, 2, 2.2, 2.4, 4, 4.2, 4.4)
    ),
    ncol = 2,
    dimnames = list(cells, c("UMAP1", "UMAP2"))
  )
  clusters <- setNames(c(1, 2, 2, 1, 2, 3, 1, 3, 3), cells)

  marker_spec <- list(
    MalignantLike = list(
      positive = c("CD33", "CD13", "CD34", "CD117", "HLA-DR"),
      negative = c("CD7", "CD3", "CD19")
    ),
    TLineage = list(
      positive = c("CD7", "CD3"),
      negative = "CD19"
    ),
    BLineage = list(
      positive = "CD19",
      negative = c("CD7", "CD3")
    )
  )

  res <- CellSync::assign_cell_types(
    sce = sce,
    umap_coords = umap,
    clusters = clusters,
    assignment_mode = "automatic",
    cfg = list(
      seed_method = "protein"
    ),
    protein_assay = "clr",
    cluster_assay = "protein",
    cell_type_markers = marker_spec,
    tumor_marker_classes = "MalignantLike",
    reference_marker_classes = c("TLineage", "BLineage"),
    write_plots = FALSE,
    save_panel = FALSE,
    verbose = FALSE
  )

  expected_final <- c(
    "ambiguous", "tumor", "tumor",
    "ambiguous", "tumor", "reference",
    "ambiguous", "reference", "reference"
  )

  expect_equal(
    unname(setNames(as.character(res$per_cell$final_label), res$per_cell$cell)[cells]),
    expected_final
  )
  expect_equal(
    as.character(SummarizedExperiment::colData(res$sce)$final_label),
    expected_final
  )
  expect_equal(
    as.character(res$plots$umap_final_label$data$label_to_plot[match(cells, res$plots$umap_final_label$data$cell)]),
    expected_final
  )
})

test_that("build_features_and_seeds uses marker classes for protein seeding", {
  sce <- make_marker_type_sce()
  cfg <- CellSync::default_cell_classification_config(
    seed_method = "protein",
    protein_assay = "clr",
    cell_type_markers = list(
      MalignantLike = list(
        positive = c("CD33", "CD13", "CD34", "CD117", "HLA-DR"),
        negative = c("CD7", "CD3", "CD19")
      ),
      TLineage = list(
        positive = c("CD7", "CD3"),
        negative = "CD19"
      ),
      BLineage = list(
        positive = "CD19",
        negative = c("CD7", "CD3")
      )
    ),
    tumor_marker_classes = "MalignantLike",
    reference_marker_classes = c("TLineage", "BLineage")
  )

  feat <- CellSync::build_features_and_seeds(sce, cfg)

  expect_equal(
    unname(setNames(as.character(feat$init_label), feat$cell)[colnames(sce)]),
    c(rep("tumor", 3), rep("reference", 6))
  )
  expect_true(all(feat$tumor_seed[grepl("^aml_", feat$cell)]))
  expect_true(all(feat$ref_seed[grepl("^(t|b)_", feat$cell)]))
})

test_that("build_features_and_seeds errors for protein seeding without explicit markers or marker classes", {
  sce <- make_marker_type_sce()
  cfg <- CellSync::default_cell_classification_config(
    seed_method = "protein",
    protein_assay = "clr"
  )

  expect_error(
    CellSync::build_features_and_seeds(sce, cfg),
    "requires either cell_type_markers with tumor_marker_classes/reference_marker_classes, or explicit high_tumor_exprs/high_ref_exprs/low_ref_exprs"
  )
})

test_that("build_features_and_seeds uses NGT 1 or 2 for variant seeding and ignores no-calls", {
  sce <- make_variant_type_sce()
  cfg <- CellSync::default_cell_classification_config(
    seed_method = "variant",
    seed_variants = "NPM1"
  )

  feat <- CellSync::build_features_and_seeds(sce, cfg)

  expect_equal(
    unname(setNames(as.character(feat$init_label), feat$cell)[colnames(sce)]),
    c("tumor", "tumor", "ambiguous", "reference", "tumor", "reference")
  )
  expect_true(all(feat$tumor_seed[c(1, 2, 5)]))
  expect_true(all(feat$ref_seed[c(4, 6)]))
  expect_false(any(feat$ref_seed[c(1, 2, 3, 5)]))
})

test_that("visualize_cell_types adds requested variant overlay plots with aggregated NGT values", {
  sce <- make_variant_type_sce()

  vis <- CellSync::visualize_cell_types(
    sce = sce,
    cluster_assay = "protein",
    protein_assay = "clr",
    vis_markers = "CD33",
    variant_overlay = c("NPM1", "FLT3"),
    include_vdj_plots = FALSE,
    umap_n_neighbors = 2,
    save_panel = FALSE,
    verbose = FALSE
  )

  expect_true(all(c("umap_variant_npm1", "umap_variant_flt3") %in% names(vis$plots)))
  expect_true(length(vis$plots$variant_plots) == 2L)

  npm1_plot_vals <- setNames(
    as.character(vis$plots$umap_variant_npm1$data$variant_ngt),
    vis$plots$umap_variant_npm1$data$cell
  )
  flt3_plot_vals <- setNames(
    as.character(vis$plots$umap_variant_flt3$data$variant_ngt),
    vis$plots$umap_variant_flt3$data$cell
  )

  expect_equal(
    unname(npm1_plot_vals[colnames(sce)]),
    c("1", "2", "3", "0", "2", "0")
  )
  expect_equal(
    unname(flt3_plot_vals[colnames(sce)]),
    c("0", "0", "1", "0", "0", "3")
  )
})

test_that("variant matching recognizes Gene.refGene gene annotations", {
  sce <- make_variant_type_sce()
  SummarizedExperiment::rowData(sce)$Gene <- NULL
  SummarizedExperiment::rowData(sce)$Gene.refGene <- c("NPM1", "NPM1;DNMT3A", "FLT3")

  feat <- CellSync::build_features_and_seeds(
    sce,
    CellSync::default_cell_classification_config(
      seed_method = "variant",
      seed_variants = "NPM1"
    )
  )

  expect_equal(
    unname(setNames(as.character(feat$init_label), feat$cell)[colnames(sce)]),
    c("tumor", "tumor", "ambiguous", "reference", "tumor", "reference")
  )
})
