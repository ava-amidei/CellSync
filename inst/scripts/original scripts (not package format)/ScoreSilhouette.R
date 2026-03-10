suppressPackageStartupMessages({
  library(dplyr)
  library(cluster)
  library(ggplot2)
  library(patchwork)
  library(rlang)
  library(scales)
  library(grid)
})

safe_numeric <- function(x) suppressWarnings(as.numeric(x))
`%||%` <- function(a, b) if (!is.null(a)) a else b

clean_clonotype <- function(x) {
  y <- trimws(as.character(x))
  y[!nzchar(y) | toupper(y) %in% c("NA", "N/A", "NONE", "NULL")] <- NA_character_
  y
}

compute_sample_z <- function(vals) {
  if (!any(is.finite(vals))) {
    return(rep(NA_real_, length(vals)))
  }
  mu <- mean(vals, na.rm = TRUE)
  sigma <- stats::sd(vals, na.rm = TRUE)
  if (!is.finite(sigma) || sigma <= 0) {
    return(rep(0, length(vals)))
  }
  (vals - mu) / sigma
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript ScoreSilhouette.R <path_to_umap_embeddings.rds> [output_directory]")
}

umap_path <- args[[1]]
if (!file.exists(umap_path)) {
  stop(sprintf("Embedding file '%s' not found", umap_path))
}

output_dir <- if (length(args) >= 2) args[[2]] else dirname(umap_path)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

umap_df <- readRDS(umap_path)

if (!"patient" %in% names(umap_df)) {
  umap_df$patient <- umap_df$sample
}

cohort_cols <- names(umap_df)[startsWith(tolower(names(umap_df)), "cohort")]
if (!"cohort" %in% names(umap_df)) {
  umap_df$cohort <- if (length(cohort_cols)) umap_df[[cohort_cols[1]]] else NA_character_
}

if (!"clonotype" %in% names(umap_df)) {
  clone_cols <- names(umap_df)[tolower(names(umap_df)) %in% c("clonotype", "primaryclonotype", "primary_clonotype")]
  umap_df$clonotype <- if (length(clone_cols)) umap_df[[clone_cols[1]]] else NA_character_
}

primary_cols <- names(umap_df)[tolower(names(umap_df)) %in% c("primaryclonotype", "primary_clonotype")]
if (length(primary_cols)) {
  primary_vals <- clean_clonotype(umap_df[[primary_cols[1]]])
}

rank_cols <- names(umap_df)[tolower(names(umap_df)) %in% c("clonotype_id", "clonotypeid", "clonotype_rank")]
umap_df$clonotype_id_val <- if (length(rank_cols)) safe_numeric(umap_df[[rank_cols[1]]]) else NA_real_

umap_df <- umap_df |>
  dplyr::mutate(
    seed_label = as.character(seed_label),
    final_label = as.character(final_label),
    cluster_call = as.character(cluster_call),
    cohort = ifelse(is.na(cohort) | cohort == "", "unknown", as.character(cohort)),
    patient = as.character(patient),
    clonotype = clean_clonotype(clonotype),
    cd38 = safe_numeric(cd38)
  )

if (length(primary_cols)) {
  missing_idx <- is.na(umap_df$clonotype)
  umap_df$clonotype[missing_idx] <- primary_vals[missing_idx]
}

clonotype_summary <- umap_df |>
  dplyr::filter(!is.na(clonotype)) |>
  dplyr::group_by(sample, clonotype) |>
  dplyr::summarise(
    cells = dplyr::n(),
    provided_rank = safe_numeric(dplyr::first(clonotype_id_val)),
    .groups = "drop"
  ) |>
  dplyr::group_by(sample) |>
  dplyr::mutate(
    total_cells = sum(cells),
    computed_frequency = cells / total_cells,
    computed_rank = dplyr::dense_rank(dplyr::desc(cells)),
    final_rank = ifelse(is.finite(provided_rank), provided_rank, computed_rank)
  ) |>
  dplyr::ungroup()

umap_df <- umap_df |>
  dplyr::left_join(clonotype_summary |>
              dplyr::select(sample, clonotype, clonotype_rank = final_rank, clonotype_freq_calc = computed_frequency),
            by = c("sample", "clonotype")) |>
  dplyr::group_by(sample) |>
  dplyr::mutate(
    clonotype_rank = safe_numeric(clonotype_rank),
    clonotype_frequency = ifelse(!is.na(clonotype_freq_calc), clonotype_freq_calc, safe_numeric(clonotype_frequency)),
    cd38_z = compute_sample_z(cd38)
  ) |>
  dplyr::ungroup() |>
  dplyr::select(-clonotype_freq_calc, -clonotype_id_val)

label_levels <- c("tumor", "reference", "ambiguous")
umap_df$final_label <- factor(umap_df$final_label, levels = label_levels)
umap_df$seed_label <- factor(umap_df$seed_label, levels = label_levels)
umap_df$cluster_call <- factor(umap_df$cluster_call, levels = c(label_levels, "unassigned"))

compute_sample_silhouette <- function(df) {
  tumor_count <- sum(df$final_label == "tumor")
  reference_count <- sum(df$final_label == "reference")
  total_count <- nrow(df)
  patient_id <- unique(df$patient)
  cohort_id <- unique(df$cohort)

  if (total_count < 3 || tumor_count < 2 || reference_count < 2) {
    return(tibble::tibble(
      sample = unique(df$sample),
      patient = if (length(patient_id)) patient_id[[1]] else NA_character_,
      cohort = if (length(cohort_id)) cohort_id[[1]] else "unknown",
      n_cells = total_count,
      n_tumor = tumor_count,
      n_reference = reference_count,
      mean_silhouette = NA_real_,
      tumor_mean_silhouette = NA_real_,
      reference_mean_silhouette = NA_real_,
      status = "insufficient_cells"
    ))
  }

  coords <- as.matrix(df[, c("UMAP1", "UMAP2")])
  dist_mat <- stats::dist(coords, method = "euclidean")
  cluster_factor <- factor(df$final_label, levels = c("reference", "tumor"))
  sil <- cluster::silhouette(as.integer(cluster_factor), dist_mat)
  sil_df <- as.data.frame(sil)

  tibble::tibble(
    sample = unique(df$sample),
    patient = if (length(patient_id)) patient_id[[1]] else NA_character_,
    cohort = if (length(cohort_id)) cohort_id[[1]] else "unknown",
    n_cells = total_count,
    n_tumor = tumor_count,
    n_reference = reference_count,
    mean_silhouette = mean(sil_df$sil_width),
    tumor_mean_silhouette = mean(sil_df$sil_width[cluster_factor == "tumor"]),
    reference_mean_silhouette = mean(sil_df$sil_width[cluster_factor == "reference"]),
    status = "ok"
  )
}

results <- umap_df |>
  dplyr::filter(final_label %in% c("tumor", "reference")) |>
  dplyr::group_by(sample) |>
  dplyr::group_modify(~ compute_sample_silhouette(.x)) |>
  dplyr::ungroup()

results$cohort <- ifelse(is.na(results$cohort) | results$cohort == "", "unknown", as.character(results$cohort))

scores_path <- file.path(output_dir, "silhouette_scores.csv")
utils::write.csv(results, scores_path, row.names = FALSE)

per_cell_silhouette <- umap_df |>
  dplyr::filter(final_label %in% c("tumor", "reference")) |>
  dplyr::group_by(sample) |>
  dplyr::group_modify(~ {
    df <- .x
    tumor_count <- sum(df$final_label == "tumor")
    reference_count <- sum(df$final_label == "reference")

    if (nrow(df) < 3 || tumor_count < 2 || reference_count < 2) {
      df$silhouette_width <- NA_real_
      return(df)
    }

    coords <- as.matrix(df[, c("UMAP1", "UMAP2")])
    dist_mat <- stats::dist(coords, method = "euclidean")
    cluster_factor <- factor(df$final_label, levels = c("reference", "tumor"))
    sil <- cluster::silhouette(as.integer(cluster_factor), dist_mat)
    df$silhouette_width <- as.data.frame(sil)$sil_width
    df
  }) |>
  dplyr::ungroup()

per_cell_path <- file.path(output_dir, "per_cell_silhouette.rds")
saveRDS(per_cell_silhouette, per_cell_path)

patient_summary <- results |>
  dplyr::group_by(cohort, patient) |>
  dplyr::summarise(
    n_samples = dplyr::n(),
    n_cells = sum(n_cells, na.rm = TRUE),
    mean_silhouette = {
      valid <- !is.na(mean_silhouette)
      if (any(valid)) {
        stats::weighted.mean(mean_silhouette[valid], n_cells[valid])
      } else {
        NA_real_
      }
    },
    tumor_mean_silhouette = {
      valid <- !is.na(tumor_mean_silhouette)
      if (any(valid)) {
        stats::weighted.mean(tumor_mean_silhouette[valid], n_cells[valid])
      } else {
        NA_real_
      }
    },
    reference_mean_silhouette = {
      valid <- !is.na(reference_mean_silhouette)
      if (any(valid)) {
        stats::weighted.mean(reference_mean_silhouette[valid], n_cells[valid])
      } else {
        NA_real_
      }
    },
    status = ifelse(all(status == "insufficient_cells"), "insufficient_cells", "ok"),
    .groups = "drop"
  ) |>
  dplyr::arrange(cohort, dplyr::desc(mean_silhouette))

patient_scores_path <- file.path(output_dir, "silhouette_scores_patient.csv")
utils::write.csv(patient_summary, patient_scores_path, row.names = FALSE)

palette_lab <- c(tumor = "#D55E00", reference = "#0072B2", ambiguous = "#999999")
clonotype_group_palette <- c("Most frequent clonotype" = "#D55E00",
                             "Other / no clonotype" = "#BEBEBE")
cd38_palette <- c("#4575b4", "#91bfdb", "#fdae61", "#d7301f")

make_umap_plot <- function(df, color_col, type = c("continuous", "discrete"), title = NULL, palette = NULL, na_color = "#BEBEBE") {
  type <- match.arg(type)
  color_sym <- rlang::sym(color_col)
  plt <- ggplot2::ggplot(df, ggplot2::aes(UMAP1, UMAP2, color = !!color_sym)) +
    ggplot2::geom_point(size = 0.6, alpha = 0.9) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 10),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )

  if (type == "continuous") {
    legend_name <- NULL
    if (is.list(palette) && identical(palette$type, "cd38")) {
      plt <- plt + ggplot2::scale_color_gradientn(
        colors = palette$colors %||% cd38_palette,
        limits = palette$limits %||% c(-3, 3),
        na.value = palette$na_value %||% na_color,
        oob = palette$oob %||% squish
      )
      legend_name <- palette$name %||% NULL
    } else {
      plt <- plt + ggplot2::scale_color_viridis_c(option = "plasma", na.value = na_color)
    }
    if (!is.null(legend_name)) {
      plt <- plt + ggplot2::labs(color = legend_name)
    }
  } else {
    scale_values <- palette
    legend_name <- NULL
    if (is.list(palette)) {
      scale_values <- palette$values %||% palette
      legend_name <- palette$name %||% NULL
    }
    plt <- plt + ggplot2::scale_color_manual(values = scale_values, na.value = na_color, drop = FALSE)
    if (!is.null(legend_name)) {
      plt <- plt + ggplot2::labs(color = legend_name)
    }
  }

  if (!is.null(title)) {
    plt <- plt + ggplot2::labs(title = title)
  }

  plt + ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3)))
}

for (cohort_id in unique(patient_summary$cohort)) {
  cohort_patients <- patient_summary |>
    dplyr::filter(cohort == cohort_id) |>
    dplyr::arrange(dplyr::desc(mean_silhouette))

  cohort_patients <- cohort_patients[!is.na(cohort_patients$patient), ]
  if (!nrow(cohort_patients)) next

  df_cohort <- umap_df |> dplyr::filter(cohort == cohort_id)
  max_rank <- suppressWarnings(max(df_cohort$clonotype_rank, na.rm = TRUE))
  if (!is.finite(max_rank) || max_rank < 1) max_rank <- 2

  patient_columns <- list()
  for (i in seq_len(nrow(cohort_patients))) {
    row_i <- cohort_patients[i, ]
    pid <- row_i$patient
    df_pat <- df_cohort |> dplyr::filter(patient == pid)
    if (!nrow(df_pat)) next

    score_label <- ifelse(is.na(row_i$mean_silhouette), "NA", sprintf("%.2f", row_i$mean_silhouette))
    samples_label <- paste(sort(unique(df_pat$sample)), collapse = ", ")
    title_text <- if (nzchar(samples_label)) {
      sprintf("%s\nSilhouette=%s\nSamples: %s", pid, score_label, samples_label)
    } else {
      sprintf("%s\nSilhouette=%s", pid, score_label)
    }

    df_pat <- df_pat |>
      dplyr::mutate(
        clonotype_group = ifelse(!is.na(clonotype_rank) & clonotype_rank == 1,
                                 "Most frequent clonotype",
                                 "Other / no clonotype"),
        clonotype_group = factor(clonotype_group,
                                 levels = names(clonotype_group_palette))
      )

    p1 <- make_umap_plot(
      df_pat,
      "clonotype_group",
      type = "discrete",
      title = title_text,
      palette = list(
        values = clonotype_group_palette,
        name = "Clonotype group"
      )
    ) + ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3), title.position = "top"))

    p2 <- make_umap_plot(
      df_pat,
      "cd38_z",
      type = "continuous",
      palette = list(
        type = "cd38",
        colors = cd38_palette,
        limits = c(-3, 3),
        na_value = "#BEBEBE",
        name = "CD38 z-score"
      )
    ) + ggplot2::guides(color = ggplot2::guide_colorbar(barheight = grid::unit(80, "pt"), title.position = "top"))

    p3 <- make_umap_plot(
      df_pat,
      "final_label",
      type = "discrete",
      palette = list(values = palette_lab, name = "Final label")
    ) + ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3), title.position = "top"))

    patient_columns[[length(patient_columns) + 1]] <- patchwork::wrap_plots(p1, p2, p3, ncol = 1)
  }

  if (!length(patient_columns)) next

  combined <- patchwork::wrap_plots(patient_columns, ncol = length(patient_columns), guides = "collect") +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(title = sprintf("Cohort %s", cohort_id)) &
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 13),
          legend.position = "right",
          legend.box = "vertical")

  width_per_col <- 3.5
  height_total <- 9.5
  plot_path <- file.path(output_dir, sprintf("cohort_%s_silhouette_umap.png", gsub("[^A-Za-z0-9]+", "_", cohort_id)))
  ggplot2::ggsave(plot_path, combined,
         width = max(width_per_col * length(patient_columns), width_per_col),
         height = height_total,
         dpi = 450,
         limitsize = FALSE)
  message(sprintf("Cohort plot written to %s", plot_path))

  plot_path_pdf <- file.path(output_dir, sprintf("cohort_%s_silhouette_umap.pdf", gsub("[^A-Za-z0-9]+", "_", cohort_id)))
  ggplot2::ggsave(plot_path_pdf, combined,
         width = max(width_per_col * length(patient_columns), width_per_col),
         height = height_total,
         limitsize = FALSE,
         device = "pdf")
  message(sprintf("Cohort PDF written to %s", plot_path_pdf))
}

message(sprintf("Silhouette scores written to %s", scores_path))
message(sprintf("Per-cell silhouettes written to %s", per_cell_path))
message(sprintf("Patient-level silhouette summary written to %s", patient_scores_path))
