# Ensure necessary libraries are loaded in your main script, e.g.:
# library(SingleCellExperiment)
library(Matrix)
# library(matrixStats) # For rowMedians

# Ensure necessary libraries are loaded in your main script:
 library(ggplot2)
 library(dplyr)
 library(patchwork)
 library(SingleCellExperiment)
 library(SummarizedExperiment)
 library(GenomicRanges)
 library(IRanges)
 library(tibble)
 library(S4Vectors)
 library(scales)
 library(matrixStats) # Needed if using rowMedians for pb_lr
library(BSgenome.Hsapiens.UCSC.hg38)
library(data.table)



base_project_dir <- "path/to/project_dir"
wes_facets_dir <- file.path("path", "to", "WES", "facets")
metadata_file <- file.path("path", "to", "BostonGene_metadata.csv")
output_base_dir <- file.path(base_project_dir, "WES_SC_Comparison_Plots")


# Create Output Directories
dir.create(output_base_dir, showWarnings = FALSE, recursive = TRUE)
save_dir_part1 <- file.path(output_base_dir, "WES_Only_Plots_NoLog")
save_dir_part2 <- file.path(output_base_dir, "WES_SCE_Plots_NoLog") # New output dir name
dir.create(save_dir_part1, showWarnings = FALSE, recursive = TRUE)
dir.create(save_dir_part2, showWarnings = FALSE, recursive = TRUE)


message("Loading WES metadata...")
wes.metadata <- data.table::fread(metadata_file)
wes.metadata.filtered <- wes.metadata |>
  dplyr::filter(Sequenced == "Yes" & MissionBio == "Yes") |>
  # NEW: Add the "Automated Interpretation" column
  dplyr::select(`RS ID`, `TAP Subject ID`, `Automated interpretation`) |>
  dplyr::rename(PPID = `TAP Subject ID`, RS_ID = `RS ID`, FISH_results = `Automated interpretation`) |>
  dplyr::filter(!is.na(PPID) & PPID != "" & !is.na(RS_ID) & RS_ID != "")


samples_with_both_data <- unique(wes.metadata.filtered$PPID)
rs_ids_with_both_data <- unique(wes.metadata.filtered$RS_ID)
message(sprintf("Found %d samples with corresponding WES and SCE metadata.", length(samples_with_both_data)))

message("Loading WES CNV data...")
cnv_files <- list.files(path = wes_facets_dir, pattern = "\\.facets\\.cnv\\.txt$", full.names = TRUE)
if (length(cnv_files) == 0) stop("No '.facets.cnv.txt' files found in: ", wes_facets_dir)
wes_data_list <- lapply(cnv_files, function(fn) {
  patient_id <- sub("_WES.*", "", basename(fn))
  if (patient_id %in% rs_ids_with_both_data) {
    tryCatch({ data.table::fread(fn)[, patient := patient_id] }, error = function(e) { warning("Error reading WES file: ", fn, " - ", e$message); NULL })
  } else { NULL }
})
wes_data_list <- wes_data_list[!sapply(wes_data_list, is.null)]
if (length(wes_data_list) == 0) stop("No WES data loaded for the specified RS IDs.")
wes_data_raw <- data.table::rbindlist(wes_data_list)
message(sprintf("Loaded WES data for %d unique patients.", length(unique(wes_data_raw$patient))))
wes_data <- merge(wes_data_raw, wes.metadata.filtered, by.x = "patient", by.y = "RS_ID")
if (nrow(wes_data) == 0) stop("Merging WES data with metadata resulted in zero rows.")
message(sprintf("WES data successfully merged with metadata for %d unique PPIDs.", length(unique(wes_data$PPID))))

# --- Prepare Genome Coordinates ---
message("Preparing genome coordinate information...")
hg38 <- BSgenome.Hsapiens.UCSC.hg38
chr_order <- (paste0("chr", 1:22))
seqinfo_hg38 <- tryCatch(GenomeInfoDb::seqinfo(hg38), error = function(e) NULL)
if (is.null(seqinfo_hg38) || !all(chr_order %in% GenomeInfoDb::seqnames(seqinfo_hg38))) stop("Could not retrieve valid seqinfo.")
chrom_index <- data.frame(chrom = chr_order, chrom_num = 1:22, stringsAsFactors = FALSE)
chrom_df <- data.frame(chrom = chr_order, chr_length = GenomeInfoDb::seqlengths(hg38)[chr_order], stringsAsFactors = FALSE) |>
  dplyr::filter(!is.na(chr_length) & chr_length > 0) |> dplyr::left_join(chrom_index, by = "chrom") |>
  dplyr::filter(!is.na(chrom_num)) |> dplyr::arrange(chrom_num) |>
  dplyr::mutate(offset_bp = cumsum(lag(as.numeric(chr_length), default = 0)), center = offset_bp + chr_length / 2)
if (nrow(chrom_df) != 22) warning("chrom_df does not contain all 22 autosomes.")
message("Genome coordinate helper table (chrom_df) created with 'offset_bp'.")

# --- Process Full WES Data (for plotting function input) ---
message("Processing full WES data table for plotting function...")
# --- Process Full WES Data (for plotting function input) ---
message("Processing full WES data table for plotting function...")

# Ensure 'wes_data' (merged WES+metadata) and 'chrom_df' (with offset_bp) exist

wes_data_processed_full <- wes_data |>
  dplyr::mutate(
    # Standardize chromosome names first
    chrom = ifelse(grepl("^chr", chrom), chrom, paste0("chr", chrom)),
    chrom = dplyr::case_when(chrom == "chr23" ~ "chrX", chrom == "chr24" ~ "chrY", TRUE ~ chrom)
  ) |>
  dplyr::filter(chrom %in% chrom_df$chrom) |> # Keep only chroms present in chrom_df
  dplyr::mutate(
    # Ensure coordinates and key values are numeric
    dplyr::across(c(start, end, tcn.em, cnlr.median), as.numeric)
  ) |>
  dplyr::filter(!is.na(start) & !is.na(end) & start > 0 & end >= start) |> # Add basic coordinate validity checks
  # Join chromosome offset information
  dplyr::left_join(chrom_df |> dplyr::select(chrom, offset_bp), by = "chrom") |>
  # Remove rows where the chromosome didn't match chrom_df (offset is NA)
  dplyr::filter(!is.na(offset_bp)) |>
  # *** ADD THIS MUTATE STEP TO CALCULATE CUMULATIVE COORDINATES ***
  dplyr::mutate(
    cumStart = start + offset_bp,
    cumEnd   = end + offset_bp,
    cumMid   = (cumStart + cumEnd) / 2
  ) |>
  # Arrange for consistency
  dplyr::arrange(PPID, offset_bp, start)







generate_combined_plots_with_concordance <- function(
    wes_data,
    sce,
    chrom_df,
    arm_data,
    samples_to_keep,
    output_dir,
    sce_cell_type_col = "cell_classification",
    sce_cell_type_to_plot = "tumor",
    # --- WES State Calling Parameters ---
    wes_state_method = "tcn.em",
    wes_del_threshold = 1.7,
    wes_dup_threshold = 2.3,
    wes_log2_loss_threshold = -0.5,
    wes_log2_gain_threshold = 0.25,
    use_dynamic_wes_gain_threshold = TRUE, # Set to TRUE as requested
    # --- SC State Calling Parameters ---
    sce_del_threshold = 1.7,
    sce_dup_threshold = 2.3,
    use_dynamic_sc_gain_threshold = TRUE, # Set to TRUE as requested
    # --- Other Parameters ---
    sce_aggregation_method = "weighted_mean",
    min_sce_bins_overlap = 3,
    p3_plot_type = "point"
) {
  # --- Package Checks ---
  pkgs <- c("ggplot2", "dplyr", "patchwork", "SingleCellExperiment", "SummarizedExperiment",
            "GenomicRanges", "IRanges", "tibble", "S4Vectors", "scales", "stringr")
  if (p3_plot_type == "point" && !requireNamespace("matrixStats", quietly = TRUE)) {
    message("Warning: matrixStats package not found. Using rowMeans for P3 pseudo-bulk.")
  }
  missing_pkgs <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(missing_pkgs) > 0) stop("Missing packages: ", paste(missing_pkgs, collapse=", "))
  # --- Input Validation ---
  message("Plotting function: Validating input data...")
  if (!wes_state_method %in% c("tcn.em", "log2ratio")) {
    stop("`wes_state_method` must be either 'tcn.em' or 'log2ratio'.")
  }
  if (!"FISH_results" %in% colnames(wes_data)) {
    warning("`FISH_results` column not found in wes_data. FISH plot will be skipped.")
  }
  req_wes_cols <- c("PPID", "chrom", "start", "end", "offset_bp", "cumStart", "cumEnd", "cumMid", "cnlr.median", "tcn.em")
  if (!all(req_wes_cols %in% colnames(wes_data))) stop("Input wes_data is MISSING pre-processed columns.")
  if (!"offset_bp" %in% colnames(chrom_df)) stop("Input chrom_df needs 'offset_bp'.")
  if (!inherits(sce, "SingleCellExperiment")) stop("'sce' must be a SingleCellExperiment.")
  if (!"CNV" %in% SingleCellExperiment::altExpNames(sce)) stop("altExp 'CNV' not found in SCE.")
  cnv_sce <- SingleCellExperiment::altExp(sce, "CNV")
  required_assays <- c("log2ratio", "copy_number")
  if (!all(required_assays %in% SummarizedExperiment::assayNames(cnv_sce))) stop("altExp 'CNV' missing required plotting assays: ", paste(setdiff(required_assays, SummarizedExperiment::assayNames(cnv_sce)), collapse=", "))
  cd_sce <- SummarizedExperiment::colData(sce); rd_cnv <- SummarizedExperiment::rowData(cnv_sce)
  if (!"PPID" %in% colnames(cd_sce)) stop("colData(sce) needs 'PPID'.")
  if (!sce_cell_type_col %in% colnames(cd_sce)) stop("colData(sce) needs '", sce_cell_type_col, "'.")
  req_rd_cols <- c("CHROM", "START", "END")
  if (!all(req_rd_cols %in% colnames(rd_cnv))) stop("rowData(altExp('CNV')) needs: ", paste(req_rd_cols, collapse=", "))

  # --- Output Directory ---
  save_dir <- file.path(output_dir, paste0("combined_plots_concordance_accuracy_", sce_cell_type_to_plot))
  dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  message("Output directory: ", save_dir)

  # --- Global Plot Settings ---
  message("Plotting function: Setting up plot themes and limits...")
  chrom_df_filt <- chrom_df |> dplyr::filter(grepl("^chr([1-9]|1[0-9]|2[0-2])$", chrom))
  if (nrow(chrom_df_filt) == 0) stop("chrom_df yields no valid chromosomes (1-22).")
  x_limits <- c(0, max(chrom_df_filt$offset_bp + chrom_df_filt$chr_length, na.rm = TRUE))
  if (!all(is.finite(x_limits))) stop("Cannot determine finite x_limits.")
  cnv_theme <- ggplot2::theme_minimal(base_size = 10) + ggplot2::theme( axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = ggplot2::rel(0.8)), panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor.x = ggplot2::element_blank(), panel.grid.minor.y = ggplot2::element_blank(), legend.position = "bottom", plot.title = ggplot2::element_text(size = ggplot2::rel(1.1), hjust = 0.5, face = "bold"), axis.title = ggplot2::element_text(size = ggplot2::rel(1.0)), axis.text.y = ggplot2::element_text(size = ggplot2::rel(0.8)), strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = ggplot2::rel(0.9)), plot.subtitle = ggplot2::element_text(hjust = 0.5, size=ggplot2::rel(0.9)), plot.caption = ggplot2::element_text(hjust=1, size=ggplot2::rel(0.7)) )
  tile_theme <- cnv_theme + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank())
  placeholder_plot <- ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size=ggplot2::rel(0.9)))

  # --- Get SCE Assays ---
  cn_assay <- SummarizedExperiment::assay(cnv_sce, "copy_number")
  lr_assay <- SummarizedExperiment::assay(cnv_sce, "log2ratio")

  # --- Loop Through Samples ---
  processed_count <- 0
  total_samples <- length(samples_to_keep)
  results_list <- list()

  message("--- Starting plotting, concordance, and accuracy loop for ", total_samples, " samples ---")
  message(sprintf(">>> WES state calling method: '%s'", wes_state_method))
  if (wes_state_method == "log2ratio" && use_dynamic_wes_gain_threshold) {
    message(">>> DYNAMIC WES GAIN THRESHOLDING IS ENABLED <<<")
  }
  if (use_dynamic_sc_gain_threshold) {
    message(">>> DYNAMIC SC GAIN THRESHOLDING IS ENABLED <<<")
  }

  for (sid in samples_to_keep) {

    message(sprintf("\n>>> Processing sample: %s (%d/%d)", sid, processed_count + 1, total_samples))
    skip_sce_plots <- FALSE
    skip_concordance <- FALSE
    plots_generated <- list()
    sce_pb_df <- NULL; sce_plot_df <- NULL; sce_agg_df <- NULL

    current_concordance_percent <- NA
    current_segments_compared <- 0
    current_sc_accuracy_percent <- NA
    current_wes_changes_compared <- 0


    tryCatch({

      # --- 1. WES Data Preparation ---
      message("  Prep: Filtering WES data for ", sid)
      wes_sample <- wes_data |> dplyr::filter(PPID == sid)
      if (nrow(wes_sample) == 0) {
        message("  » No WES data. Skipping sample.")
        results_list[[sid]] <- data.frame(PPID=sid, concordance_percent=NA, segments_compared=0, sc_accuracy_percent=NA, wes_changes_compared=0, note="No WES data")
        next
      }

      # Basic validation and state calculation with conditional logic
      wes_sample <- wes_sample |>
        dplyr::mutate(
          dplyr::across(c(start, end, tcn.em, cnlr.median), as.numeric),

          # --- CONDITIONAL WES STATE CALLING ---
          state_wes = if (wes_state_method == "log2ratio") {

            # -- Dynamically determine WES gain threshold if enabled --
            wes_log2_gain_threshold_dynamic <- wes_log2_gain_threshold # Default
            if (use_dynamic_wes_gain_threshold) {
              message("  Calc: Attempting to set dynamic WES gain threshold.")
              valid_wes_log2_values <- wes_sample$cnlr.median[!is.na(wes_sample$cnlr.median)]

              if (length(valid_wes_log2_values) > 20) {
                dynamic_value <- quantile(valid_wes_log2_values, 0.70, na.rm = TRUE)
                # Sanity check: ensure threshold is reasonably positive
                if (dynamic_value > 0.001) {
                  wes_log2_gain_threshold_dynamic <- dynamic_value
                  message(sprintf("    » Dynamic WES gain threshold set to: %.2f (70th percentile of log2ratio)", wes_log2_gain_threshold_dynamic))
                } else {
                  message(sprintf("    » Dynamic WES threshold (%.2f) was too low, using global default: %.2f", dynamic_value, wes_log2_gain_threshold))
                }
              } else {
                message("    » Not enough WES data points (<21) for dynamic threshold, using global default: ", wes_log2_gain_threshold)
              }
            }

            # -- Define states using the final WES threshold --
            factor(dplyr::case_when(
              is.na(cnlr.median) ~ NA_character_,
              cnlr.median < wes_log2_loss_threshold ~ "del",
              cnlr.median > wes_log2_gain_threshold_dynamic ~ "dup",
              TRUE ~ "neutral"
            ), levels = c("del", "neutral", "dup"))

          } else { # Default to "tcn.em" method
            factor(dplyr::case_when(
              is.na(tcn.em) ~ NA_character_,
              tcn.em < wes_del_threshold ~ "del",
              tcn.em > wes_dup_threshold ~ "dup",
              TRUE ~ "neutral"
            ), levels = c("del", "neutral", "dup"))
          },

          wes_segment_id = dplyr::row_number()
        ) |> dplyr::arrange(offset_bp, start)

      # --- 2. SCE Data Filtering & Pseudo-bulking ---
      message("  Prep: Filtering SCE data for ", sid, " ('", sce_cell_type_to_plot, "')")
      sce_cells_idx_sample <- which(SummarizedExperiment::colData(sce)$PPID == sid)
      pb_cn <- NULL; pb_lr <- NULL
      if (!length(sce_cells_idx_sample)) {
        message("  » No SCE cells for sample. Skipping SCE plots & calculations.")
        skip_sce_plots <- TRUE; skip_concordance <- TRUE
        results_list[[sid]] <- data.frame(PPID=sid, concordance_percent=NA, segments_compared=0, sc_accuracy_percent=NA, wes_changes_compared=0, note="No SCE cells for sample")
      } else {
        cell_type_values_sample <- SummarizedExperiment::colData(sce)[[sce_cell_type_col]][sce_cells_idx_sample]
        sce_cells_idx_filtered <- sce_cells_idx_sample[which(cell_type_values_sample == sce_cell_type_to_plot & !is.na(cell_type_values_sample))]
        if (!length(sce_cells_idx_filtered)) {
          message("  » No '", sce_cell_type_to_plot, "' cells. Skipping SCE plots & calculations.")
          skip_sce_plots <- TRUE; skip_concordance <- TRUE
          results_list[[sid]] <- data.frame(PPID=sid, concordance_percent=NA, segments_compared=0, sc_accuracy_percent=NA, wes_changes_compared=0, note=paste0("No '", sce_cell_type_to_plot, "' SCE cells"))
        } else {
          message(sprintf("  » Found %d cells of type '%s'. Calculating pseudo-bulk.", length(sce_cells_idx_filtered), sce_cell_type_to_plot))
          if(max(sce_cells_idx_filtered) > ncol(cn_assay)) {
            warning(sprintf("Sample %s: Cell index out of bounds. Skipping.", sid), call.=FALSE)
            skip_sce_plots <- TRUE; skip_concordance <- TRUE
            results_list[[sid]] <- data.frame(PPID=sid, concordance_percent=NA, segments_compared=0, sc_accuracy_percent=NA, wes_changes_compared=0, note="SCE cell index out of bounds")
          } else {
            pb_cn <- rowMeans(cn_assay[ , sce_cells_idx_filtered, drop = FALSE], na.rm = TRUE)
            if (p3_plot_type != "segment" && requireNamespace("matrixStats", quietly = TRUE)) {
              pb_lr <- matrixStats::rowMedians(lr_assay[ , sce_cells_idx_filtered, drop = FALSE],na.rm = TRUE)
            } else {
              pb_lr <- rowMeans(lr_assay[ , sce_cells_idx_filtered, drop = FALSE],na.rm = TRUE)
            }
            if(all(is.na(pb_cn)) && all(is.na(pb_lr))) {
              message("  » All pseudo-bulk values NA. Skipping SCE plots & calculations.")
              skip_sce_plots <- TRUE; skip_concordance <- TRUE
              results_list[[sid]] <- data.frame(PPID=sid, concordance_percent=NA, segments_compared=0, sc_accuracy_percent=NA, wes_changes_compared=0, note="All pseudo-bulk values NA")
            }
          }
        }
      }

      # --- 3. Prepare SCE DataFrames & Aggregate onto WES Segments ---
      if (!skip_sce_plots) {
        message("  Prep: Preparing SCE dataframes and aggregating onto WES segments.")
        sce_pb_df <- tibble::tibble(
          CHROM = as.character(SummarizedExperiment::rowData(cnv_sce)$CHROM), START = as.numeric(gsub(",", "", SummarizedExperiment::rowData(cnv_sce)$START)),
          END = as.numeric(gsub(",", "", SummarizedExperiment::rowData(cnv_sce)$END)), median_cn = pb_cn, median_lr = pb_lr
        ) |>
          dplyr::mutate(
            CHROM = ifelse(!startsWith(CHROM,"chr") & !grepl("^(X|Y|MT)$",CHROM), paste0("chr", CHROM), CHROM),
            CHROM = dplyr::recode(CHROM, "chr23"="chrX", "chr24"="chrY")
          ) |>
          dplyr::filter(!is.na(START) & !is.na(END) & START>0 & END>=START & CHROM %in% chrom_df$chrom) |>
          dplyr::left_join(dplyr::select(chrom_df, chrom, offset_bp), by = c("CHROM"="chrom")) |>
          dplyr::filter(!is.na(offset_bp)) |>
          dplyr::mutate(cumStart = START + offset_bp, cumEnd = END + offset_bp, cumMid = (cumStart + cumEnd)/2) |>
          dplyr::arrange(offset_bp, START)

        sce_pb_df_p3_filt <- dplyr::filter(sce_pb_df, !is.na(cumStart) & !is.na(cumEnd) & !is.na(cumMid) & !is.na(median_lr))
        if (nrow(sce_pb_df_p3_filt) > 0) {
          sce_plot_df <- sce_pb_df_p3_filt |>
            dplyr::select(CHROM:END, offset_bp:cumMid, median_lr) |> dplyr::rename(cnlr.median_plot = median_lr)
        } else { message("  » No valid SCE bins for P3 LogRatio plot.") }

        if (!all(is.na(sce_pb_df$median_cn))) {
          sce_pb_gr <- NULL; wes_gr <- NULL; sce_aggregated <- NULL
          tryCatch({
            sce_pb_df_cn_filt <- sce_pb_df |> dplyr::filter(!is.na(median_cn))
            if(nrow(sce_pb_df_cn_filt) > 0) { sce_pb_gr <- GenomicRanges::GRanges(sce_pb_df_cn_filt$CHROM, IRanges::IRanges(sce_pb_df_cn_filt$START, sce_pb_df_cn_filt$END), median_cn = sce_pb_df_cn_filt$median_cn)}
            wes_gr <- GenomicRanges::GRanges(wes_sample$chrom, IRanges::IRanges(wes_sample$start, wes_sample$end), wes_segment_id = wes_sample$wes_segment_id)
          }, error = function(e_gr){ warning("Sample ", sid, ": Error creating GRanges for aggregation: ", e_gr$message, call.=FALSE)})

          if(!is.null(sce_pb_gr) && !is.null(wes_gr) && length(sce_pb_gr)>0 && length(wes_gr)>0){
            overlaps <- suppressWarnings(GenomicRanges::findOverlaps(wes_gr, sce_pb_gr))
            if(length(overlaps)>0){
              intersect_gr <- suppressWarnings(GenomicRanges::pintersect(wes_gr[S4Vectors::queryHits(overlaps)], sce_pb_gr[S4Vectors::subjectHits(overlaps)], drop.nohit.ranges=TRUE))
              intersect_widths <- GenomicRanges::width(intersect_gr)
              agg_calc_df <- tibble::tibble( wes_query_idx = S4Vectors::queryHits(overlaps), sce_cn = sce_pb_gr$median_cn[S4Vectors::subjectHits(overlaps)], intersect_width = intersect_widths ) |> dplyr::filter(intersect_width > 0 & !is.na(sce_cn))
              if(nrow(agg_calc_df) > 0) {
                sce_aggregated <- agg_calc_df |> dplyr::group_by(wes_query_idx) |>
                  dplyr::summarise(
                    sce_median_cn_agg = if (sce_aggregation_method == "weighted_mean") { sum_wx <- sum(intersect_width * sce_cn, na.rm = TRUE); sum_w <- sum(intersect_width, na.rm = TRUE); if (sum_w > 0) sum_wx / sum_w else NA_real_ } else { stats::median(sce_cn, na.rm = TRUE) },
                    n_sce_bins = dplyr::n(), .groups = 'drop' ) |>
                  dplyr::mutate(sce_median_cn_agg = ifelse(n_sce_bins < min_sce_bins_overlap, NA_real_, sce_median_cn_agg))

                sce_agg_df <- wes_sample |> dplyr::select(wes_segment_id, chrom:end, offset_bp:cumMid, state_wes) |>
                  dplyr::mutate(wes_query_idx = dplyr::row_number()) |>
                  dplyr::left_join(sce_aggregated, by = "wes_query_idx")

                sce_dup_threshold_dynamic <- sce_dup_threshold

                if (use_dynamic_sc_gain_threshold) {
                  message("  Calc: Attempting to set dynamic SC gain threshold.")
                  valid_cn_values <- sce_agg_df$sce_median_cn_agg[!is.na(sce_agg_df$sce_median_cn_agg)]

                  if (length(valid_cn_values) > 20) {
                    dynamic_value <- quantile(valid_cn_values, 0.7, na.rm = TRUE)
                    if (dynamic_value > 2.5) {
                      sce_dup_threshold_dynamic <- dynamic_value
                      message(sprintf("    » Dynamic SC gain threshold set to: %.2f (70th percentile of aggregated CN)", sce_dup_threshold_dynamic))
                    } else {
                      message(sprintf("    » Dynamic SC threshold (%.2f) was too low, using global default: %.2f", dynamic_value, sce_dup_threshold))
                    }
                  } else {
                    message("    » Not enough valid SC data points (<21), using global gain threshold: ", sce_dup_threshold)
                  }
                }

                sce_agg_df <- sce_agg_df |>
                  dplyr::mutate(state_sce = factor(dplyr::case_when(
                    is.na(sce_median_cn_agg) ~ NA_character_,
                    sce_median_cn_agg < sce_del_threshold ~ "del",
                    sce_median_cn_agg > sce_dup_threshold_dynamic ~ "dup",
                    TRUE ~ "neutral"
                  ), levels = c("del", "neutral", "dup"))) |>
                  dplyr::arrange(offset_bp, start)
              }
            }
          }
        } else { message("  » All pseudo-bulk CN values are NA, skipping aggregation & calculations.") ; skip_concordance <- TRUE }
      }

      # --- Concordance and SC Accuracy Calculation ---
      if (!skip_concordance && !is.null(sce_agg_df) && nrow(sce_agg_df) > 0 && "state_wes" %in% names(sce_agg_df) && "state_sce" %in% names(sce_agg_df)) {
        message("  Calc: Calculating state concordance...")
        comparison_df <- sce_agg_df |> dplyr::filter(!is.na(state_wes) & !is.na(state_sce))
        if (nrow(comparison_df) > 0) {
          comparison_df <- comparison_df |> dplyr::mutate(concordant = (as.character(state_wes) == as.character(state_sce)))
          num_concordant <- sum(comparison_df$concordant, na.rm = TRUE)
          num_compared <- nrow(comparison_df)
          current_concordance_percent <- ifelse(num_compared > 0, (num_concordant / num_compared) * 100, NA)
          current_segments_compared <- num_compared
          message(sprintf("    Concordance: %.2f%% (%d / %d segments compared)", current_concordance_percent, num_concordant, num_compared))
        } else {
          message("    Concordance: No segments with non-NA states for both WES and SCE.")
        }

        message("  Calc: Calculating SC accuracy for WES changes...")
        accuracy_df <- sce_agg_df |>
          dplyr::filter(state_wes %in% c("del", "dup") & !is.na(state_sce))
        if (nrow(accuracy_df) > 0) {
          accuracy_df <- accuracy_df |> dplyr::mutate(detected = (as.character(state_wes) == as.character(state_sce)))
          num_detected <- sum(accuracy_df$detected, na.rm = TRUE)
          num_wes_changes <- nrow(accuracy_df)
          current_sc_accuracy_percent <- ifelse(num_wes_changes > 0, (num_detected / num_wes_changes) * 100, NA)
          current_wes_changes_compared <- num_wes_changes
          message(sprintf("    SC Accuracy: %.2f%% (%d of %d WES changes detected in SC)", current_sc_accuracy_percent, num_detected, num_wes_changes))
        } else {
          message("    SC Accuracy: No WES changes (del/dup) with comparable SC data.")
        }

        results_list[[sid]] <- data.frame(
          PPID=sid,
          concordance_percent=current_concordance_percent,
          segments_compared=current_segments_compared,
          sc_accuracy_percent=current_sc_accuracy_percent,
          wes_changes_compared=current_wes_changes_compared,
          note="OK"
        )
      } else {
        message(sprintf("  Concordance/Accuracy: Skipped for sample %s.", sid))
        if (is.null(results_list[[sid]])) {
          results_list[[sid]] <- data.frame(
            PPID=sid, concordance_percent=NA, segments_compared=0,
            sc_accuracy_percent=NA, wes_changes_compared=0,
            note="Skipped (SCE plots/aggregation failed)")
        }
      }

      # --- 4. Generate Plot Panels ---
      message("  Plotting: Generating panels...")
      plots_generated$p1 <- ggplot2::ggplot(wes_sample, ggplot2::aes(x = cumMid, y = cnlr.median)) + ggplot2::geom_segment(ggplot2::aes(x=cumStart, xend=cumEnd, y=cnlr.median, yend=cnlr.median), color = "#377eb8", linewidth = 0.6, na.rm=TRUE) + ggplot2::geom_point(color = "darkgrey", size = 0.5, alpha = 0.6, na.rm = TRUE) + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "purple", linewidth = 0.5) + ggplot2::scale_x_continuous(name = NULL, breaks = chrom_df_filt$center, labels = gsub("chr", "", chrom_df_filt$chrom), expand = c(0.01, 0.01)) + ggplot2::scale_y_continuous(name = "Log2 Ratio", limits = c(-2, 2), oob = scales::squish) + ggplot2::labs(subtitle = "WES Log2 Ratio") + ggplot2::coord_cartesian(xlim = x_limits, clip = "on") + cnv_theme + ggplot2::theme(axis.text.x = ggplot2::element_blank(), plot.title=ggplot2::element_blank())
      plots_generated$p2 <- ggplot2::ggplot(wes_sample) + ggplot2::geom_rect(ggplot2::aes(xmin = cumStart, xmax = cumEnd, ymin = 0, ymax = 1, fill = state_wes), alpha = 0.8, na.rm = TRUE) + ggplot2::scale_fill_manual(name = "WES State", values = c(dup = "#e41a1c", del = "#377eb8", neutral = "grey80"), drop = FALSE, na.value="white") + ggplot2::scale_x_continuous(name = NULL, breaks = chrom_df_filt$center, labels = gsub("chr", "", chrom_df_filt$chrom), expand = c(0.01, 0.01)) + ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::labs(subtitle = "WES Copy Number States") + ggplot2::coord_cartesian(xlim = x_limits, clip = "on") + tile_theme + ggplot2::theme(axis.text.x = ggplot2::element_blank(), plot.title=ggplot2::element_blank())

      # --- 4a. Generate FISH Plot Panel (p5) ---
      plots_generated$p5 <- placeholder_plot + ggplot2::labs(title = "FISH Results (No Data Available)") # Default

      # Prepare arm data by adding numeric chromosome and genome offset
      if (!is.null(arm_data)) {
        # MODIFIED: Robustly handle X and Y chromosomes to prevent NA warnings
        arm_coords_processed <- arm_data |>
          dplyr::mutate(
            chrom_char = stringr::str_replace(chrom, "chr", ""),
            # Use case_when to handle sex chromosomes explicitly
            chrom_num = dplyr::case_when(
              chrom_char == "X" ~ 23L, # Use L to specify integers
              chrom_char == "Y" ~ 24L,
              TRUE ~ as.integer(chrom_char)
            )
          ) |>
          dplyr::left_join(dplyr::select(chrom_df, chrom, offset_bp), by = "chrom")
      } else {
        arm_coords_processed <- NULL
      }


      if ("FISH_results" %in% colnames(wes_sample) && !is.null(arm_coords_processed)) {
        fish_string <- unique(wes_sample$FISH_results[!is.na(wes_sample$FISH_results) & wes_sample$FISH_results != ""])[1]

        if (!is.null(fish_string) && !is.na(fish_string) && nchar(fish_string) > 0) {
          message("  Prep: Parsing FISH results with arm-level precision: ", fish_string)

          events <- strsplit(fish_string, ",\\s*")[[1]]

          # Parse strings like "17p+", "9+", or "1q-" into a dataframe
          parsed_events_list <- lapply(events, function(e) {
            match <- stringr::str_match(e, "^(\\d{1,2})(p|q)?(\\+|-)$")
            if (!is.na(match[1,1])) {
              return(data.frame(
                chrom_num = as.integer(match[1,2]),
                arm = match[1,3], # This will be NA for whole-chromosome events
                event = ifelse(match[1,4] == "+", "dup", "del")
              ))
            }
            return(NULL) # Ignore non-matching patterns like translocations
          })

          parsed_df <- dplyr::bind_rows(parsed_events_list)

          if (nrow(parsed_df) > 0) {
            # Separate arm-level events from whole-chromosome events
            arm_events_df <- parsed_df |> dplyr::filter(!is.na(arm))
            whole_chr_events_df <- parsed_df |> dplyr::filter(is.na(arm))

            plot_data_list <- list()

            # Process ARM-LEVEL events
            if (nrow(arm_events_df) > 0) {
              plot_data_list$arm <- arm_events_df |>
                dplyr::left_join(arm_coords_processed, by = c("chrom_num", "arm")) |>
                dplyr::filter(!is.na(offset_bp)) |>
                dplyr::mutate(
                  cumStart = start + offset_bp,
                  cumEnd = end + offset_bp
                )
            }

            # Process WHOLE-CHROMOSOME events
            if (nrow(whole_chr_events_df) > 0) {
              plot_data_list$whole <- whole_chr_events_df |>
                dplyr::left_join(chrom_df, by = "chrom_num") |>
                dplyr::filter(!is.na(offset_bp)) |>
                dplyr::mutate(
                  cumStart = offset_bp,
                  cumEnd = offset_bp + chr_length
                )
            }

            # Combine processed dataframes back together
            fish_plot_df <- dplyr::bind_rows(plot_data_list) |>
              dplyr::mutate(state_fish = factor(event, levels = c("del", "neutral", "dup")))

            # Generate the plot if we have valid segments
            if (nrow(fish_plot_df) > 0 && "cumStart" %in% colnames(fish_plot_df)) {
              plots_generated$p5 <- ggplot2::ggplot(fish_plot_df) +
                ggplot2::geom_rect(ggplot2::aes(xmin = cumStart, xmax = cumEnd, ymin = 0, ymax = 1, fill = state_fish), alpha = 0.8) +
                ggplot2::scale_fill_manual(name = "FISH State", values = c(dup = "#e41a1c", del = "#377eb8", neutral = "grey80"), drop = FALSE, na.value="white") +
                ggplot2::scale_y_continuous(expand = c(0, 0)) +
                ggplot2::labs(subtitle = "FISH Results (Arm-Level)") +
                ggplot2::coord_cartesian(xlim = x_limits, clip = "on") +
                tile_theme +
                ggplot2::theme(plot.title=ggplot2::element_blank(), axis.text.x=ggplot2::element_blank())
            }
          } else {
            plots_generated$p5 <- placeholder_plot + ggplot2::labs(title = "FISH Results (No Parsable Events)")
          }
        }
      }
      p3_title <- paste0(sce_cell_type_to_plot, " cells: pseudo-bulk log2 ratio")
      if (!is.null(sce_plot_df) && nrow(sce_plot_df) > 0 && !all(is.na(sce_plot_df$cnlr.median_plot))) {
        if (p3_plot_type == "point") {
          plots_generated$p3 <- ggplot2::ggplot(sce_plot_df, ggplot2::aes(x = cumMid, y = cnlr.median_plot)) + ggplot2::geom_point(colour = "#e41a1c", size = 0.5, na.rm = TRUE) + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "purple", linewidth = 0.5) + ggplot2::scale_y_continuous(name = "Log2 Ratio", limits = c(-2, 2), oob = scales::squish) + ggplot2::labs(subtitle = paste(p3_title, "(Points)"))
        } else if (p3_plot_type == "tile") {
          plots_generated$p3 <- ggplot2::ggplot(sce_plot_df) + ggplot2::geom_rect(ggplot2::aes(xmin = cumStart, xmax = cumEnd, ymin = 0, ymax = 1, fill = cnlr.median_plot), na.rm = TRUE, alpha=0.9) + ggplot2::scale_fill_gradient2(name = "Log2 Ratio", low = scales::muted("blue"), mid = "white", high = scales::muted("red"), midpoint = 0, limits = c(-2, 2), oob = scales::squish, na.value = "grey80") + ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::labs(subtitle = paste(p3_title, "(Tile)")) + tile_theme
        } else {
          plots_generated$p3 <- ggplot2::ggplot(sce_plot_df, ggplot2::aes(x = cumMid, y = cnlr.median_plot)) + ggplot2::geom_segment(ggplot2::aes(x = cumStart, xend = cumEnd, y = cnlr.median_plot, yend = cnlr.median_plot), colour = "#e41a1c", linewidth = 0.6, na.rm = TRUE) + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "purple", linewidth = 0.5) + ggplot2::scale_y_continuous(name = "Log2 Ratio", limits = c(-2, 2), oob = scales::squish) + ggplot2::labs(subtitle = paste(p3_title, "(Segments)"))
        }
        plots_generated$p3 <- plots_generated$p3 + ggplot2::scale_x_continuous(name = NULL, breaks = chrom_df_filt$center, labels = gsub("chr","", chrom_df_filt$chrom), expand = c(0.01, 0.01)) + ggplot2::coord_cartesian(xlim = x_limits, clip = "on") +
          (if(p3_plot_type != "tile") cnv_theme else tile_theme) +
          ggplot2::theme(axis.text.x = ggplot2::element_blank(), plot.title = ggplot2::element_blank())
      } else { plots_generated$p3 <- placeholder_plot + ggplot2::labs(title = paste(p3_title, "(No Valid Data)")) }
      if (!is.null(sce_agg_df) && nrow(sce_agg_df) > 0 && "state_sce" %in% names(sce_agg_df) && !all(is.na(sce_agg_df$state_sce))) {
        plots_generated$p4 <- ggplot2::ggplot(sce_agg_df) + ggplot2::geom_rect(ggplot2::aes(xmin = cumStart, xmax = cumEnd, ymin = 0, ymax = 1, fill = state_sce), alpha = 0.8, na.rm = TRUE) + ggplot2::scale_fill_manual(name = "SC State (Agg.)", values = c(dup = "#e41a1c", del = "#377eb8", neutral = "grey80"), drop = FALSE, na.value="white") + ggplot2::scale_x_continuous(name = "Chromosome", breaks = chrom_df_filt$center, labels = gsub("chr", "", chrom_df_filt$chrom), expand = c(0.01, 0.01)) + ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::labs(subtitle = paste0(sce_cell_type_to_plot, " Cells - Aggregated CN States")) + ggplot2::coord_cartesian(xlim = x_limits, clip = "on") + tile_theme + ggplot2::theme(plot.title=ggplot2::element_blank())
      } else { plots_generated$p4 <- placeholder_plot + ggplot2::labs(title = paste0(sce_cell_type_to_plot, " Cells - Aggregated CN States (No Data)")) }


      # --- 5. Combine and Save Plots ---
      if (length(plots_generated) == 5 && all(sapply(plots_generated, inherits, "ggplot"))) {
        message("  Save: Combining and saving plots...")
        title_part1 <- paste0("Sample: ", sid)
        title_part2 <- "Concordance: N/A"
        if (!is.na(current_concordance_percent)) {
          title_part2 <- sprintf("Concordance: %.1f%% (%d segs)", current_concordance_percent, current_segments_compared)
        }
        title_part3 <- "SC Accuracy: N/A"
        if (!is.na(current_sc_accuracy_percent)) {
          title_part3 <- sprintf("SC Accuracy: %.1f%% (%d changes)", current_sc_accuracy_percent, current_wes_changes_compared)
        }
        main_plot_title <- paste(title_part1, title_part2, title_part3, sep = " | ")

        combined_plots <- tryCatch({
          (plots_generated$p5  / plots_generated$p2 / plots_generated$p4) +
            patchwork::plot_layout(heights = c(1, 1, 1, 1), guides = 'collect') +
            patchwork::plot_annotation(
              title = main_plot_title,
              theme = ggplot2::theme(legend.position = 'bottom', plot.title = ggplot2::element_text(size=ggplot2::rel(1.2), face="bold", hjust=0.5))
            )

        }, error = function(e_comb) { warning("Sample ", sid, ": Error combining plots: ", e_comb$message, call.=FALSE); NULL })

        if (!is.null(combined_plots)) {
          base_filename <- file.path(save_dir, paste0(sid, "_WES_SCE_Aggregated_CNV_", sce_cell_type_to_plot))
          tryCatch({
            ggplot2::ggsave(filename = paste0(base_filename, ".png"), plot = combined_plots, width = 12, height = 11, dpi = 300, units = "in", bg = "white")
            processed_count <- processed_count + 1
          }, error = function(e_save) { warning("Sample ", sid, ": Error saving plots: ", e_save$message, call.=FALSE) })
        }
      } else { message("  » Not all plot panels generated correctly. Skipping save.") }

    }, error = function(e) {
      warning(sprintf(">>> UNEXPECTED ERROR sample %s: %s", sid, e$message), call. = FALSE)
      if (is.null(results_list[[sid]])) {
        results_list[[sid]] <- data.frame(
          PPID=sid, concordance_percent=NA, segments_compared=0,
          sc_accuracy_percent=NA, wes_changes_compared=0,
          note=paste("Error in sample loop:", substr(e$message, 1, 100))
        )
      }
    }) # End tryCatch

    message(sprintf(">>> Finished loop iteration for sample: %s", sid))

  } # End sample loop

  # --- Combine and Print All Results ---
  if (length(results_list) > 0) {
    all_results_df <- dplyr::bind_rows(results_list) |> dplyr::arrange(PPID)
    message("\n\n--- Overall Concordance & SC Accuracy Summary ---")
    print(as.data.frame(all_results_df), row.names=FALSE, right=FALSE, print.gap=3)

    mean_conc <- mean(all_results_df$concordance_percent, na.rm=TRUE)
    mean_acc <- mean(all_results_df$sc_accuracy_percent, na.rm=TRUE)

    if(!is.na(mean_conc)) message(sprintf("\nMean Concordance (for samples with results): %.2f%%", mean_conc))
    if(!is.na(mean_acc)) message(sprintf("Mean SC Accuracy (for samples with results): %.2f%%", mean_acc))

    write.csv(all_results_df, file.path(output_dir, "CNV_concordance_and_accuracy_summary.csv"), row.names = FALSE)
    return(invisible(all_results_df))
  } else {
    message("\n\n--- No results to summarize ---")
    return(invisible(NULL))
  }
}


concordance_summary_df <- generate_combined_plots_with_concordance(
  wes_data = wes_data_processed_full,     # Your pre-processed WES data frame
  sce = sce,                # Your SCE object with the new assays
  chrom_df = chrom_df,# Your chromosome info data frame
  arm_data = arm_boundaries_df,
  samples_to_keep = samples_with_both_data, # Vector of PPIDs to plot/analyze
  output_dir = save_dir_part2,            # Base directory for plot output
  sce_cell_type_col = "cell_classification",# Column in colData(sce) with cell types
  sce_cell_type_to_plot = "tumor",        # Which cell type's pseudo-bulk to plot

  # Optional: Adjust state thresholds if needed after reviewing plots
  wes_state_method = "log2ratio",
  wes_del_threshold = 1.8,
  wes_dup_threshold = 2.4,
  sce_del_threshold = 1.8,
  sce_dup_threshold = 2.9,
  use_dynamic_sc_gain_threshold = TRUE,

  # Optional: Aggregation parameters
  sce_aggregation_method = "weighted_median",
  min_sce_bins_overlap = 3,

  # Optional: Choose plot style for Panel 3 ('point', 'tile', or 'segment')
  p3_plot_type = "point"
)





save(sce, file = "single cell dataset cohort I.Rds")
