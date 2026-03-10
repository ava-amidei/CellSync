######################################################################
#Script 1- VDJ/Protein Processing, Cell Classification
######################################################################
library(scater)
####library(BSgenome.Hsapiens.UCSC.hg19)
library(GenomicRanges)
library(ggplot2)
library(dplyr)
library(patchwork)
library(tibble)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(Matrix)
library(dsb) 
#############
#############
##load single cell experiment object (hg38, introns included)
load("path/to/TAP-0535.sce.rda")

#########################################################
#SECTION 1: PROCESSING VDJ AND ADDING TO SCE COLDATA
#########################################################
##separate vdj alt experiment
vdj <- SingleCellExperiment::altExp(sce, "VDJ")

SingleCellExperiment::altExpNames(sce)
# Check for rownames on the VDJ SummarizedExperiment object itself
head(rownames(vdj))
##Gives you vdj counts, but without labels
vdj_counts <- SingleCellExperiment::counts(vdj)
rownames(vdj_counts) <- rownames(vdj)

## -----------------------------------------------------------
## 0.use  build_clone_table()  →  final_table
## -----------------------------------------------------------
##build_clone_table function --> identifies clonotype for each cell
build_clone_table <- function(vdj_counts) {

  # Exclude columns that are all zeros
  nonzero_cells <- colnames(vdj_counts)[colSums(vdj_counts) != 0]
  vdj_counts <- vdj_counts[, colSums(vdj_counts) != 0, drop=FALSE]
  if (length(nonzero_cells) == 0) {
    message("All columns have zero sums. Returning empty result.")
    return(data.frame())
  }

  # rownames for heavy and light chain
  is_IGHV <- grepl("^IGHV", rownames(vdj_counts))
  is_IGHD <- grepl("^IGHD", rownames(vdj_counts))
  is_IGHJ <- grepl("^IGHJ", rownames(vdj_counts))

  is_lightV <- grepl("^IGKV|^IGLV", rownames(vdj_counts))
  is_lightJ <- grepl("^IGKJ|^IGLJ", rownames(vdj_counts))

  # output cols
  out_cols <- c("Cell",
                "IGH1", "IGH.Counts.1", "IGL1", "IGL.Counts.1",
                "IGH2", "IGH.Counts.2", "IGL2", "IGL.Counts.2")
  results <- data.frame(matrix(NA, nrow = 0, ncol = length(out_cols)),
                        stringsAsFactors = FALSE)
  colnames(results) <- out_cols

  # Loop over each nonzero cell
  for (cell in nonzero_cells) {

    # --- FIX WAS APPLIED IN THE NEXT 3 LINES ---
    # HEAVY: V,D,J combos
    hv_genes <- rownames(vdj_counts)[is_IGHV & (vdj_counts[, cell] > 0)]
    hd_genes <- rownames(vdj_counts)[is_IGHD & (vdj_counts[, cell] > 0)]
    hj_genes <- rownames(vdj_counts)[is_IGHJ & (vdj_counts[, cell] > 0)]

    heavy_combos <- data.frame(combo = character(0), mean_count = numeric(0))
    # Build combos
    if (length(hv_genes) > 0 && length(hd_genes) > 0 && length(hj_genes) > 0) {
      for (v in hv_genes) {
        for (d in hd_genes) {
          for (j in hj_genes) {
            cV <- vdj_counts[v, cell]
            cD <- vdj_counts[d, cell]
            cJ <- vdj_counts[j, cell]
            combo_str <- paste(v, d, j, sep = "|")
            # Mean read count across the 3 heavy genes
            mc <- mean(c(cV, cD, cJ))
            heavy_combos <- rbind(heavy_combos,
                                  data.frame(combo = combo_str, mean_count = mc))
          }
        }
      }
    }
    if (nrow(heavy_combos) > 0) {
      heavy_combos <- heavy_combos[order(heavy_combos$mean_count, decreasing = TRUE), ]
    }
    # Dominant = 1, next = 2
    top_igh1    <- if (nrow(heavy_combos) >= 1) heavy_combos$combo[1] else NA
    top_igh1_ct <- if (nrow(heavy_combos) >= 1) heavy_combos$mean_count[1] else NA
    top_igh2    <- if (nrow(heavy_combos) >= 2) heavy_combos$combo[2] else NA
    top_igh2_ct <- if (nrow(heavy_combos) >= 2) heavy_combos$mean_count[2] else NA

    # --- FIX WAS APPLIED IN THE NEXT 2 LINES ---
    # ----- LIGHT: V,J combos (K or L) -----
    lv_genes <- rownames(vdj_counts)[is_lightV & (vdj_counts[, cell] > 0)]
    lj_genes <- rownames(vdj_counts)[is_lightJ & (vdj_counts[, cell] > 0)]

    light_combos <- data.frame(combo = character(0), mean_count = numeric(0))
    if (length(lv_genes) > 0 && length(lj_genes) > 0) {
      for (v in lv_genes) {
        for (j in lj_genes) {
          cV <- vdj_counts[v, cell]
          cJ <- vdj_counts[j, cell]
          combo_str <- paste(v, j, sep = "|")
          # Mean read count across the 2 genes
          mc <- mean(c(cV, cJ))
          light_combos <- rbind(light_combos,
                                data.frame(combo = combo_str, mean_count = mc))
        }
      }
    }
    if (nrow(light_combos) > 0) {
      light_combos <- light_combos[order(light_combos$mean_count, decreasing = TRUE), ]
    }
    # Dominant = 1, subdominant = 2
    top_igl1    <- if (nrow(light_combos) >= 1) light_combos$combo[1] else NA
    top_igl1_ct <- if (nrow(light_combos) >= 1) light_combos$mean_count[1] else NA
    top_igl2    <- if (nrow(light_combos) >= 2) light_combos$combo[2] else NA
    top_igl2_ct <- if (nrow(light_combos) >= 2) light_combos$mean_count[2] else NA
    # Combine into one row
    new_row <- data.frame(
      Cell           = cell,
      IGH1           = top_igh1,
      IGH.Counts.1   = top_igh1_ct,
      IGL1           = top_igl1,
      IGL.Counts.1   = top_igl1_ct,
      IGH2           = top_igh2,
      IGH.Counts.2   = top_igh2_ct,
      IGL2           = top_igl2,
      IGL.Counts.2   = top_igl2_ct,
      stringsAsFactors = FALSE
    )
    results <- rbind(results, new_row)
  }

  results
}

# Now you can run your pipeline again without the error
final_table <- build_clone_table(vdj_counts)

if (nrow(final_table) == 0 || ncol(final_table) == 0) {
  final_table <- tibble::tibble(
    Cell = character(0),
    IGH1 = character(0), IGH.Counts.1 = numeric(0),
    IGL1 = character(0), IGL.Counts.1 = numeric(0),
    IGH2 = character(0), IGH.Counts.2 = numeric(0),
    IGL2 = character(0), IGL.Counts.2 = numeric(0)
  )
}

final_table <- final_table |>
  dplyr::mutate(
    PrimaryClonotype   = paste(IGH1, IGL1, sep = "_"),
    SecondaryClonotype = paste(IGH2, IGL2, sep = "_")
  )

if (!"clonotype" %in% names(final_table)) {
  final_table <- final_table |>
    dplyr::mutate(
      clonotype = dplyr::case_when(
        !is.na(IGH1) & !is.na(IGL1) ~
          paste("H:", stringr::str_replace_all(IGH1, "\\|", ""),
                " L:", stringr::str_replace_all(IGL1, "\\|", "")),
        !is.na(IGH1) ~
          paste("H:", stringr::str_replace_all(IGH1, "\\|", "")),
        !is.na(IGL1) ~
          paste("L:", stringr::str_replace_all(IGL1, "\\|", "")),
        TRUE ~ NA_character_
      )
    )
}

## -----------------------------------------------------------
## 1. add sample to every row
## -----------------------------------------------------------
if (!"full_sample_name" %in% colnames(SummarizedExperiment::colData(sce))) {
  if ("Sample" %in% colnames(SummarizedExperiment::colData(sce))) {
    SummarizedExperiment::colData(sce)$full_sample_name <- SummarizedExperiment::colData(sce)$Sample
  } else if ("sample_name" %in% colnames(SummarizedExperiment::colData(sce))) {
    SummarizedExperiment::colData(sce)$full_sample_name <- SummarizedExperiment::colData(sce)$sample_name
  } else {
    SummarizedExperiment::colData(sce)$full_sample_name <- "sample"
  }
}

cell_meta <- SummarizedExperiment::colData(sce) |>
  as.data.frame() |>
  tibble::rownames_to_column("Cell") |>
  dplyr::select(Cell, full_sample_name)

final_table <- final_table |>
  dplyr::left_join(cell_meta, by = "Cell")

## -----------------------------------------------------------
## 2. per‑sample clonotype_freq (clonotype_freq 1 is most frequent)
## -----------------------------------------------------------
clonotype_map <- final_table |>
  dplyr::count(full_sample_name, PrimaryClonotype, name = "n") |>
  dplyr::group_by(full_sample_name) |>
  dplyr::arrange(dplyr::desc(n), .by_group = TRUE) |>
  dplyr::mutate(clonotype_freq = dplyr::row_number()) |>
  dplyr::ungroup() |>
  dplyr::select(full_sample_name, PrimaryClonotype, clonotype_freq)
final_table <- final_table |>
  dplyr::left_join(clonotype_map, by = c("full_sample_name", "PrimaryClonotype"))

## -----------------------------------------------------------
## 3. initialise NEW columns in colData(sce)
## -----------------------------------------------------------
if (!"clonotype_freq"      %in% colnames(SummarizedExperiment::colData(sce))) SummarizedExperiment::colData(sce)$clonotype_freq      <- NA_integer_
if (!"PrimaryClonotype"  %in% colnames(SummarizedExperiment::colData(sce))) SummarizedExperiment::colData(sce)$PrimaryClonotype  <- NA_character_

## -----------------------------------------------------------
## 4. push values back, aligned to colnames(sce)
## -----------------------------------------------------------
lookup <- final_table |>
  dplyr::select(Cell, clonotype_freq, PrimaryClonotype) |>
  tibble::column_to_rownames("Cell")

reindex <- function(x) {
  if (nrow(lookup) == 0) return(rep(NA, ncol(sce)))
  x[match(colnames(sce), rownames(lookup))]
}

SummarizedExperiment::colData(sce)$clonotype_freq     <- reindex(lookup$clonotype_freq)
SummarizedExperiment::colData(sce)$PrimaryClonotype <- reindex(lookup$PrimaryClonotype)

head(SummarizedExperiment::colData(sce))


####################################################################
#SECTION 2: DSB NORMALIZATION FOR PROTEIN DATA (CITE-seq / Ab counts)
####################################################################

# 1) Check that the Protein altExp exists
if (!"Protein" %in% SingleCellExperiment::altExpNames(sce)) {
  stop("Alternative experiment 'Protein' not found in the SCE object.")
}

protein_se <- SingleCellExperiment::altExp(sce, "Protein")

# 2) Pick the raw protein counts assay name robustly
#    (common names: "counts", "Protein", "adt", etc.)
candidate_counts_assays <- c("counts", "Protein", "ADT", "adt")
assay_name_counts <- intersect(candidate_counts_assays, SummarizedExperiment::assayNames(protein_se))[1]

if (is.na(assay_name_counts) || is.null(assay_name_counts)) {
  stop(
    "No raw protein counts assay found in Protein altExp. ",
    "Available assays: ", paste(SummarizedExperiment::assayNames(protein_se), collapse = ", ")
  )
} else {
  message("Using raw protein counts assay: '", assay_name_counts, "'")
}

# 3) Extract raw counts (features x cells)
prot_counts <- SummarizedExperiment::assay(protein_se, assay_name_counts, withDimnames = TRUE)

# Coerce to matrix/Matrix
if (is.data.frame(prot_counts)) prot_counts <- as.matrix(prot_counts)
if (!is.matrix(prot_counts) && !is(prot_counts, "Matrix")) {
  stop("Protein counts assay is not matrix-like after extraction.")
}

# Ensure numeric
prot_vec <- if (isS4(prot_counts) && "x" %in% slotNames(prot_counts)) prot_counts@x else as.vector(prot_counts)
if (!is.numeric(prot_vec)) {
  stop("Protein counts matrix does not contain numeric data.")
}

# 4) Identify empty droplets for background
if (!"likely_empty" %in% colnames(SummarizedExperiment::colData(sce))) {
  stop(
    "colData(sce)$likely_empty not found. Run your QC step first to label empty droplets."
  )
}

empty_cells <- colnames(sce)[which(SummarizedExperiment::colData(sce)$likely_empty %in% TRUE)]
if (length(empty_cells) < 20) {
  warning(
    "Very few likely_empty cells (n=", length(empty_cells),
    "). DSB background estimation may be unstable."
  )
}

# Background (empty) and cell matrices must have same features (rows)
background_matrix <- prot_counts[, empty_cells, drop = FALSE]
cell_matrix <- prot_counts  # include all cells; you can later subset to !likely_empty if desired

# 5) Run DSB
#    - denoise.counts = TRUE: subtract cell-to-cell technical component estimated from background
#    - use.isotype.control = FALSE unless you have isotypes (see below)
if (length(empty_cells) == 0) {
  warning("No likely_empty cells; skipping DSB normalization. Using raw counts as dsb.")
  dsb_norm <- prot_counts
} else {
  message("Running DSB normalization...")
  dsb_norm <- dsb::DSBNormalizeProtein(
    cell_protein_matrix = cell_matrix,
    empty_drop_matrix   = background_matrix,
    denoise.counts      = TRUE,
    use.isotype.control = FALSE
  )
}

# dsb_norm is a normalized matrix (features x cells)
# Put back dimnames to be safe
rownames(dsb_norm) <- rownames(prot_counts)
colnames(dsb_norm) <- colnames(prot_counts)

# 6) Save into Protein altExp
# Keep raw counts; store DSB output as a new assay
SummarizedExperiment::assay(protein_se, "dsb") <- dsb_norm

# Optionally: also store a "logcounts" alias if downstream expects it
# SummarizedExperiment::assay(protein_se, "logcounts") <- dsb_norm

SingleCellExperiment::altExp(sce, "Protein") <- protein_se

message("Protein altExp updated. Assays now:")
print(SummarizedExperiment::assayNames(SingleCellExperiment::altExp(sce, "Protein")))

