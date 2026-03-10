

# Ensure necessary libraries are loaded in your main script
library(ggplot2)
library(dplyr)
library(patchwork)
library(data.table)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(GenomicRanges)
library(IRanges)
library(tibble)
library(S4Vectors)
library(scales)
library(matrixStats) # Recommended for rowMedians
library(BSgenome.Hsapiens.UCSC.hg38)

# --- 1. Setup: Define Paths and Create Directories ---
base_project_dir <- "path/to/project_dir"
metadata_file <- file.path("path", "to", "BostonGene_metadata.csv")
output_base_dir <- file.path(base_project_dir, "SC_CNV_Plots_Cohort_2")

# Create the main output directory
dir.create(output_base_dir, showWarnings = FALSE, recursive = TRUE)

col.data.df=as.data.frame(SummarizedExperiment::colData(sce))
samples_to_process = unique(col.data.df$sample)

message("Preparing genome coordinate information...")
hg38 <- BSgenome.Hsapiens.UCSC.hg38
chr_order <- paste0("chr", c(1:22))
seqinfo_hg38 <- tryCatch(GenomeInfoDb::seqinfo(hg38), error = function(e) NULL)
if (is.null(seqinfo_hg38) || !all(chr_order %in% GenomeInfoDb::seqnames(seqinfo_hg38))) {
  stop("Could not retrieve valid seqinfo for chromosomes 1-22 and X.")
}
chrom_index <- data.frame(chrom = chr_order, chrom_num = c(1:22), stringsAsFactors = FALSE)
chrom_df <- data.frame(
  chrom = chr_order,
  chr_length = GenomeInfoDb::seqlengths(hg38)[chr_order],
  stringsAsFactors = FALSE
) |>
  dplyr::filter(!is.na(chr_length) & chr_length > 0) |>
  dplyr::left_join(chrom_index, by = "chrom") |>
  dplyr::filter(!is.na(chrom_num)) |>
  dplyr::arrange(chrom_num) |>
  dplyr::mutate(
    offset_bp = cumsum(lag(as.numeric(chr_length), default = 0)),
    center = offset_bp + chr_length / 2
  )
message("Genome coordinate helper table (chrom_df) created successfully for chr1-22 and chrX.")




generate_sc_segmented_plots <- function(
    sce,
    chrom_df,
    samples_to_keep,
    output_dir,
    sce_cell_type_col = "cell_classification",
    sce_cell_type_to_plot = "tumor",
    # --- Parameters matching the ORIGINAL SCRIPT's logic ---
    sce_del_threshold = 1.8,
    sce_dup_threshold = 2.3,
    use_dynamic_sc_gain_threshold = TRUE
) {
  # --- Setup ---
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  x_limits <- c(0, max(chrom_df$offset_bp + chrom_df$chr_length, na.rm = TRUE))
  cnv_theme <- ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor.x = ggplot2::element_blank(), legend.position = "bottom", plot.title = ggplot2::element_text(size = ggplot2::rel(1.2), hjust = 0.5, face = "bold"), plot.subtitle = ggplot2::element_text(hjust = 0.5), strip.background = ggplot2::element_blank())
  tile_theme <- cnv_theme + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank())

  # Get both assays now
  cn_assay <- SummarizedExperiment::assay(SingleCellExperiment::altExp(sce, "CNV"), "copy_number")
  lr_assay <- SummarizedExperiment::assay(SingleCellExperiment::altExp(sce, "CNV"), "log2ratio")

  message(sprintf("--- Starting segmented plot generation for %d samples ---", length(samples_to_keep)))
  for (sid in samples_to_keep) {
    message(sprintf("\n>>> Processing sample: %s", sid))

    tryCatch({
      # --- 1. Get Pseudo-bulk for both CN and Log2Ratio ---
      sce_cells_idx_sample <- which(SummarizedExperiment::colData(sce)$sample == sid)
      if (length(sce_cells_idx_sample) == 0) { message("  » No cells found. Skipping."); next }
      cell_types_in_sample <- SummarizedExperiment::colData(sce)[[sce_cell_type_col]][sce_cells_idx_sample]
      sce_cells_idx_filtered <- sce_cells_idx_sample[which(cell_types_in_sample == sce_cell_type_to_plot)]
      if (length(sce_cells_idx_filtered) == 0) { message(sprintf("  » No '%s' cells found. Skipping.", sce_cell_type_to_plot)); next }

      pb_cn <- rowMeans(cn_assay[, sce_cells_idx_filtered, drop = FALSE], na.rm = TRUE)
      pb_lr <- matrixStats::rowMedians(lr_assay[, sce_cells_idx_filtered, drop = FALSE], na.rm = TRUE)
      if (all(is.na(pb_lr)) || all(is.na(pb_cn))) { message("  » All pseudo-bulk values are NA. Skipping."); next }

      # --- 2. Prepare bin-level data for segmentation and aggregation ---
      message("  » Preparing bin-level data...")
      sc_bins_df <- tibble::tibble(
        CHROM_char = as.character(SummarizedExperiment::rowData(SingleCellExperiment::altExp(sce, "CNV"))$CHROM),
        START = as.numeric(gsub(",", "", SummarizedExperiment::rowData(SingleCellExperiment::altExp(sce, "CNV"))$START)),
        END = as.numeric(gsub(",", "", SummarizedExperiment::rowData(SingleCellExperiment::altExp(sce, "CNV"))$END)),
        log2ratio = pb_lr,
        copy_number = pb_cn
      ) |>
        dplyr::mutate(CHROM_char = dplyr::case_when(CHROM_char == "23" ~ "chrX", !startsWith(CHROM_char, "chr") ~ paste0("chr", CHROM_char), TRUE ~ CHROM_char)) |>
        dplyr::left_join(chrom_df, by = c("CHROM_char" = "chrom")) |>
        dplyr::filter(!is.na(chrom_num))

      # Prepare input for DNAcopy (must not have NAs in log2ratio)
      cbs_input_df <- sc_bins_df |> dplyr::filter(!is.na(log2ratio))
      if(nrow(cbs_input_df) < 20) { message("  » Too few data points for segmentation. Skipping."); next }

      cna_obj <- DNAcopy::CNA(genomdat = cbs_input_df$log2ratio, chrom = cbs_input_df$chrom_num, maploc = cbs_input_df$START, data.type = "logratio", sampleid = sid)

      # --- 3. Perform CBS on log2ratio data to find breakpoints ---
      message("  » Running Circular Binary Segmentation on log2ratio data...")
      segmented_cna <- DNAcopy::segment(cna_obj, alpha = 0.05, undo.splits = "sdundo", undo.SD = 2.0, verbose = 0)
      seg_results_df <- DNAcopy::segments.summary(segmented_cna)

      # --- 4. Calculate Median Absolute Copy Number per Segment (NEW, VALIDATED LOGIC) ---
      message("  » Calculating median absolute CN per segment...")
      # Create GRanges for segments and original bins
      segments_gr <- GenomicRanges::GRanges(seqnames = seg_results_df$chrom, ranges = IRanges::IRanges(start = seg_results_df$loc.start, end = seg_results_df$loc.end), seg.mean = seg_results_df$seg.mean)
      bins_gr <- GenomicRanges::GRanges(seqnames = sc_bins_df$chrom_num, ranges = IRanges::IRanges(start = sc_bins_df$START, end = sc_bins_df$END), copy_number = sc_bins_df$copy_number)

      # Find overlaps
      overlaps <- GenomicRanges::findOverlaps(segments_gr, bins_gr)

      # For each segment, calculate the median of the absolute copy numbers of the bins it contains
      agg_cn_df <- tibble::tibble(segment_idx = S4Vectors::queryHits(overlaps), bin_cn = bins_gr$copy_number[S4Vectors::subjectHits(overlaps)]) |>
        dplyr::filter(!is.na(bin_cn)) |>
        dplyr::group_by(segment_idx) |>
        dplyr::summarise(median_cn_agg = median(bin_cn, na.rm = TRUE))

      # --- 5. Prepare Final Segmented Data for Plotting ---
      message("  » Preparing final segmented data for plotting...")
      plot_segments_df <- seg_results_df |>
        dplyr::mutate(segment_idx = dplyr::row_number()) |>
        dplyr::left_join(agg_cn_df, by = "segment_idx") |>
        dplyr::left_join(chrom_df, by = c("chrom" = "chrom_num")) |>
        dplyr::filter(!is.na(offset_bp)) |>
        dplyr::mutate(
          cumStart = loc.start + offset_bp,
          cumEnd = loc.end + offset_bp
        )

      # --- 6. Call States using ORIGINAL SCRIPT's logic ---
      sce_dup_threshold_dynamic <- sce_dup_threshold # Default
      if (use_dynamic_sc_gain_threshold) {
        valid_cn_values <- plot_segments_df$median_cn_agg[!is.na(plot_segments_df$median_cn_agg)]
        if (length(valid_cn_values) > 10) { # Check on segmented values
          dynamic_value <- quantile(valid_cn_values, 0.75, na.rm = TRUE)
          if (dynamic_value > 2.2) { # Sanity check
            sce_dup_threshold_dynamic <- dynamic_value
            message(sprintf("  » Dynamic SC gain threshold set to: %.2f (75th percentile of segmented CN)", sce_dup_threshold_dynamic))
          }
        }
      }

      plot_segments_df <- plot_segments_df |>
        dplyr::mutate(state_sce = factor(dplyr::case_when(
          is.na(median_cn_agg) ~ NA_character_,
          median_cn_agg < sce_del_threshold ~ "loss",
          median_cn_agg > sce_dup_threshold_dynamic ~ "gain",
          TRUE ~ "neutral"
        ), levels = c("loss", "neutral", "gain")))

      # --- 7. Generate Plots ---
      message("  » Generating plot panels...")

      p1 <- ggplot2::ggplot() +
        ggplot2::geom_point(data = sc_bins_df, ggplot2::aes(x = START + offset_bp, y = log2ratio), color = "grey80", size = 0.5, na.rm = TRUE) +
        ggplot2::geom_segment(data = plot_segments_df, ggplot2::aes(x = cumStart, xend = cumEnd, y = seg.mean, yend = seg.mean), color = "#e41a1c", linewidth = 0.8) +
        ggplot2::labs(subtitle = "Pseudo-bulk log2ratio with Segmentation Overlay") +
        ggplot2::scale_y_continuous(name = "Log2 Ratio", limits = c(-2, 2), oob = scales::squish) +
        ggplot2::scale_x_continuous(name = NULL, breaks = chrom_df$center, labels = gsub("chr", "", chrom_df$chrom), expand = c(0.01, 0.01)) +
        ggplot2::coord_cartesian(xlim = x_limits, clip = "on") + cnv_theme + ggplot2::theme(axis.text.x = ggplot2::element_blank())

      p2 <- ggplot2::ggplot(plot_segments_df) +
        ggplot2::geom_rect(ggplot2::aes(xmin = cumStart, xmax = cumEnd, ymin = 0, ymax = 1, fill = state_sce), alpha = 0.8, na.rm = TRUE) +
        ggplot2::scale_fill_manual(name = "SC State (Segmented, by CN)", values = c(gain = "#e41a1c", loss = "#377eb8", neutral = "grey80"), drop = FALSE, na.value = "white") +
        ggplot2::scale_x_continuous(name = "Chromosome", breaks = chrom_df$center, labels = gsub("chr", "", chrom_df$chrom), expand = c(0.01, 0.01)) +
        ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::labs(subtitle = "CN States") +
        ggplot2::coord_cartesian(xlim = x_limits, clip = "on") + tile_theme

      # --- 8. Combine and Save Plot ---
      combined_plot <- (p1 / p2) + patchwork::plot_layout(heights = c(1.1, 0.8), guides = 'collect') & ggplot2::theme(legend.position = 'bottom')
      final_plot <- combined_plot + patchwork::plot_annotation(title = paste("SC Segmented CNV Profile | Sample:", sid), theme = ggplot2::theme(plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5)))
      output_filename <- file.path(output_dir, paste0(sid, "_SC_Segmented_CNV_Profile_", sce_cell_type_to_plot, ".png"))
      ggplot2::ggsave(filename = output_filename, plot = final_plot, width = 12, height = 6, dpi = 300, units = "in", bg = "white")

    }, error = function(e) {
      warning(sprintf(">>> UNEXPECTED ERROR for sample %s: %s", sid, e$message), call. = FALSE)
    })
  }
}

# --- Call the function with the original script's parameters ---
if (exists("sce") && inherits(sce, "SingleCellExperiment")) {
  generate_sc_segmented_plots(
    sce = sce,
    chrom_df = chrom_df,
    samples_to_keep = samples_to_process,
    output_dir = output_base_dir,
    sce_cell_type_to_plot = "tumor",
    # Using parameters consistent with the original script
    sce_del_threshold = 1.9,
    sce_dup_threshold = 2.3,
    use_dynamic_sc_gain_threshold = TRUE
  )
} else {
  warning("The 'sce' object does not exist or is not a SingleCellExperiment. Please load it before running the analysis.")
}

