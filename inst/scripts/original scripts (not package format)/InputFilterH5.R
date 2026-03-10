## Input and Technical Import of SNV & CNV (NO FILTERING)
## Ava Amidei
## Returns a list of SingleCellExperiment objects (1 per H5)

library(rhdf5)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(S4Vectors)

INPUTFILTERH5_DIR <- tryCatch({
  this_file <- sys.frame(1)$ofile
  if (!is.null(this_file)) normalizePath(dirname(this_file)) else getwd()
}, error = function(e) getwd())

create_sce_from_h5 <- function(
  h5_path,
  genotype_quality_threshold = 10,
  read_depth_threshold       = 10,
  AF_cutoff                  = 20,
  remove_duplicate_barcodes  = TRUE,
  include_protein            = TRUE,
  run_qc                     = TRUE
) {

  sce_list <- list()
  filenames <- list.files(h5_path, pattern = "\\.h5$", full.names = TRUE)

  for (file_path in filenames) {

    message("\nProcessing H5 file: ", file_path)
    h5_obj <- rhdf5::H5Fopen(file_path)

    # -------------------------
    # Barcodes + sample names
    # -------------------------
    barcodes_all <- rhdf5::h5read(h5_obj, "/assays/dna_variants/ra/barcode")
    sample_names <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/dna_variants/ra/sample_name"),
      error = function(e) rep(NA, length(barcodes_all))
    )

    keep_barcode_idx <- seq_along(barcodes_all)

    if (remove_duplicate_barcodes) {
      dup <- duplicated(barcodes_all) | duplicated(barcodes_all, fromLast = TRUE)
      keep_barcode_idx <- which(!dup)
      message("  Removed duplicated barcodes: ", sum(dup))
    }

    barcodes <- barcodes_all[keep_barcode_idx]
    sample_names <- sample_names[keep_barcode_idx]

    # -------------------------
    # Load SNV matrices (ALL variants)
    # -------------------------
    VAF <- rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/AF",
                  index = list(NULL, keep_barcode_idx))
    DP  <- rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/DP",
                  index = list(NULL, keep_barcode_idx))
    GQ  <- rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/GQ",
                  index = list(NULL, keep_barcode_idx))

    NGT <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/dna_variants/layers/NGT",
             index = list(NULL, keep_barcode_idx)),
      error = function(e) NULL
    )

    message("  SNV dimensions (variants x cells): ",
            paste(dim(VAF), collapse = " x "))

    # -------------------------
    # Variant metadata
    # -------------------------
    CHROM <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/CHROM"), error=function(e) NA)
    POS   <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/POS"),   error=function(e) NA)
    REF   <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/REF"),   error=function(e) NA)
    ALT   <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/ALT"),   error=function(e) NA)
    ID    <- tryCatch(rhdf5::h5read(h5_obj, "/assays/dna_variants/ca/id"),    error=function(e) NULL)

    variant_id <- if (!is.null(ID)) {
      ID
    } else {
      paste(CHROM, POS, REF, ALT, sep=":")
    }

    # -------------------------
    # QC masks (computed, not applied)
    # -------------------------
    DP_mask  <- DP > read_depth_threshold
    GQ_mask  <- GQ > genotype_quality_threshold

    if (!is.null(NGT)) {
      NGT_mask <- NGT != 3

      AF_mask <- matrix(FALSE, nrow=nrow(VAF), ncol=ncol(VAF))
      AF_mask[NGT == 0] <- VAF[NGT == 0] < (50 - AF_cutoff)
      AF_mask[NGT == 1] <- VAF[NGT == 1] >= (50 - AF_cutoff) &
                           VAF[NGT == 1] <= (50 + AF_cutoff)
      AF_mask[NGT == 2] <- VAF[NGT == 2] > (50 + AF_cutoff)
    } else {
      NGT_mask <- AF_mask <- matrix(NA, nrow=nrow(VAF), ncol=ncol(VAF))
    }

    # Variant QC summary (for later filtering)
    combined_mask <- DP_mask & GQ_mask & NGT_mask & AF_mask
    variant_QC <- rowSums(combined_mask, na.rm=TRUE) / ncol(combined_mask) * 100

    # -------------------------
    # Build SCE
    # -------------------------
    colData <- S4Vectors::DataFrame(
      Barcode = barcodes,
      Sample  = sample_names
    )
    rownames(colData) <- barcodes

    rowData <- S4Vectors::DataFrame(
      CHROM = CHROM,
      POS   = POS,
      REF   = REF,
      ALT   = ALT,
      variant_id = variant_id,
      variant_QC = variant_QC
    )
    rownames(rowData) <- variant_id

    assays <- list(
      VAF      = VAF,
      DP       = DP,
      GQ       = GQ,
      DP_mask  = DP_mask,
      GQ_mask  = GQ_mask,
      AF_mask  = AF_mask
    )

    if (!is.null(NGT)) {
      assays$NGT      <- NGT
      assays$NGT_mask <- NGT_mask
    }

    sce <- SingleCellExperiment::SingleCellExperiment(
      assays  = assays,
      rowData = rowData,
      colData = colData
    )
    colnames(sce) <- barcodes

    # -------------------------
    # CNV altExp (aligned)
    # -------------------------
    cnv_counts <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/dna_read_counts/layers/read_counts",
             index = list(NULL, keep_barcode_idx)),
      error = function(e) NULL
    )

    if (!is.null(cnv_counts)) {
      cnv_rowData <- S4Vectors::DataFrame(
        CHROM    = rhdf5::h5read(h5_obj, "/assays/dna_read_counts/ca/CHROM"),
        startPos = rhdf5::h5read(h5_obj, "/assays/dna_read_counts/ca/start_pos"),
        endPos   = rhdf5::h5read(h5_obj, "/assays/dna_read_counts/ca/end_pos")
      )

      SingleCellExperiment::altExp(sce, "CNV") <- SummarizedExperiment::SummarizedExperiment(
        assays  = list(read_counts = cnv_counts),
        rowData = cnv_rowData,
        colData = colData
      )
    }

    # -------------------------
    # Protein altExp
    # -------------------------
    if (include_protein) {
      protein <- tryCatch(
        rhdf5::h5read(h5_obj, "/assays/protein_read_counts/layers/read_counts",
               index = list(NULL, keep_barcode_idx)),
        error = function(e) NULL
      )

      if (!is.null(protein)) {
        rownames(protein) <- rhdf5::h5read(h5_obj, "/assays/protein_read_counts/ca/id")
        colnames(protein) <- barcodes
        SingleCellExperiment::altExp(sce, "Protein") <- SingleCellExperiment::SingleCellExperiment(
          assays = list(Protein = protein)
        )
      }
    }

    # -------------------------
    # VDJ altExp
    # -------------------------
    vdj_counts <- tryCatch(
      rhdf5::h5read(h5_obj, "/assays/vdj/layers/read_counts",
             index = list(NULL, keep_barcode_idx)),
      error = function(e) NULL
    )
    if (is.null(vdj_counts)) {
      vdj_counts <- tryCatch(
        rhdf5::h5read(h5_obj, "/assays/vdj_read_counts/layers/read_counts",
               index = list(NULL, keep_barcode_idx)),
        error = function(e) NULL
      )
    }

    if (!is.null(vdj_counts)) {
      vdj_ids <- tryCatch(
        rhdf5::h5read(h5_obj, "/assays/vdj/ca/id"),
        error = function(e) NULL
      )
      if (is.null(vdj_ids)) {
        vdj_ids <- tryCatch(
          rhdf5::h5read(h5_obj, "/assays/vdj_read_counts/ca/id"),
          error = function(e) NULL
        )
      }

      if (!is.null(vdj_ids)) {
        rownames(vdj_counts) <- vdj_ids
      }
      colnames(vdj_counts) <- barcodes

      SingleCellExperiment::altExp(sce, "VDJ") <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = vdj_counts)
      )
      message("  VDJ data loaded: ", nrow(vdj_counts), " features.")
    }

    if (run_qc) {
      if (!exists("qc_compute", mode = "function")) {
        qc_path <- file.path(INPUTFILTERH5_DIR, "QC.R")
        if (file.exists(qc_path)) {
          source(qc_path)
        }
      }
      if (exists("qc_compute", mode = "function")) {
        sce <- qc_compute(sce)
      } else {
        message("qc_compute not found; skipping QC metrics.")
      }
    }

    S4Vectors::metadata(sce)$file_path <- file_path
    S4Vectors::metadata(sce)$import_mode <- "lossless_no_variant_filter"

    rhdf5::H5Fclose(h5_obj)
    sce_list[[file_path]] <- sce
  }

  if (length(sce_list) == 1) return(sce_list[[1]])
  return(sce_list)
}
