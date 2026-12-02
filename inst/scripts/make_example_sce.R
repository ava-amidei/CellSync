## Build inst/extdata/TAP-0000.sce.rds from the simulated H5.
##
## The H5 itself is produced by inst/scripts/simulate_example_h5.py; every
## value in it is simulated (no patient data). This script imports it, runs
## cell classification and copy-number calling, and saves the resulting
## SingleCellExperiment so examples can start from a processed object.
##
## Run from the package root:
##   Rscript inst/scripts/make_example_sce.R

devtools::load_all(".", quiet = TRUE)
set.seed(20261202)

h5 <- file.path("inst", "extdata", "TAP-0000.h5")
out <- file.path("inst", "extdata", "TAP-0000.sce.rds")

sce <- create_sce_from_h5(
  h5_path = h5,
  include_protein = TRUE,
  compute_empty = TRUE,
  run_qc = TRUE,
  verbose = FALSE
)
## The simulated H5 is hg19 (like real Tapestri output); lift to hg38 before
## CNV arm calling. Point CELLSYNC_CHAIN at UCSC's hg19ToHg38.over.chain.
chain <- Sys.getenv("CELLSYNC_CHAIN")
stopifnot("set CELLSYNC_CHAIN to hg19ToHg38.over.chain" = file.exists(chain))
ch <- as.character(SummarizedExperiment::rowData(sce)$CHROM)
SummarizedExperiment::rowData(sce)$CHROM <- ifelse(grepl("^chr", ch), ch, paste0("chr", ch))
sce <- standardize_sce_variants_to_hg38(sce, chain_path = chain, verbose = FALSE)

sce <- process_protein(sce, normalization_method = "dsb",
                       make_plots = FALSE, verbose = FALSE)
sce <- classify_cells_simple(sce, write_plots = FALSE,
                             out_dir = tempdir(), verbose = FALSE)$sce
sce <- calculate_SC_CN_PaperMethod_Centered(
  sce,
  counts_assay = "read_counts",
  sample_col = "Sample",
  ref_col_norm = "cell_classification",
  ref_val_norm = "reference",
  perform_gc_correction = FALSE,
  verbose = FALSE
)

S4Vectors::metadata(sce)$file_path <- basename(h5)
S4Vectors::metadata(sce)$simulated <- TRUE
saveRDS(sce, out, compress = "xz")
message("wrote ", out)
