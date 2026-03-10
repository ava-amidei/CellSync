# Define somatic variants per sample
# David coffey-- adapted version by ava amidei
# February 24, 2025
# REVISED: June 23, 2025 -- Ratio filter added
# REVISED: November 
## install.packages("scales") 
load("SCE_I.rda")   # provides `sce_I`
load("SCE_II.rda")  # provides `sce_II`

library(SingleCellExperiment)
library(ggplot2)
library(patchwork)
library(plotly)
library(ggrepel)
library(scales)

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---- per-variant background error (beta-binomial) ----
error_csv <- "Multiple_Myeloma.per-variant-background-error.csv"
bb_error_df <- NULL
if (file.exists(error_csv)) {
  bb_error_df <- read.csv(error_csv, stringsAsFactors = FALSE)
  if ("Unnamed: 0" %in% names(bb_error_df)) {
    names(bb_error_df)[names(bb_error_df) == "Unnamed: 0"] <- "variant_key"
  }
  if (!("variant_key" %in% names(bb_error_df))) {
    if (ncol(bb_error_df) > 0) {
      names(bb_error_df)[1] <- "variant_key"
    }
  }
  if (!("variant_key" %in% names(bb_error_df))) {
    stop("Background error CSV missing variant_key column: ", error_csv)
  }
} else {
  warning("Background error CSV not found: ", error_csv)
}

# Normalize variant IDs to error CSV format: chr:pos:ref/alt
.normalize_chr <- function(x) {
  x <- as.character(x)
  ifelse(grepl("^chr", x, ignore.case = TRUE), x, paste0("chr", x))
}

.variant_key_from_rowdata <- function(sce_obj) {
  rd <- SummarizedExperiment::rowData(sce_obj)
  key <- rep(NA_character_, nrow(rd))

  if (all(c("CHROM", "POS", "REF", "ALT") %in% colnames(rd))) {
    key <- paste0(.normalize_chr(rd$CHROM), ":", rd$POS, ":", rd$REF, "/", rd$ALT)
    return(key)
  }
  if (all(c("Chr", "Start", "Ref", "Alt") %in% colnames(rd))) {
    key <- paste0(.normalize_chr(rd$Chr), ":", rd$Start, ":", rd$Ref, "/", rd$Alt)
    return(key)
  }

  id_vec <- NULL
  if ("variant_id" %in% colnames(rd)) id_vec <- as.character(rd$variant_id)
  if (is.null(id_vec) && "ID" %in% colnames(rd)) id_vec <- as.character(rd$ID)
  if (is.null(id_vec)) id_vec <- rownames(rd)

  key <- ifelse(grepl(":", id_vec) & grepl("/", id_vec), id_vec, NA_character_)

  unders <- grepl("_", id_vec) & is.na(key)
  if (any(unders)) {
    parts <- strsplit(id_vec[unders], "_", fixed = TRUE)
    parsed <- lapply(parts, function(p) {
      if (length(p) < 5) return(NA_character_)
      paste0(.normalize_chr(p[1]), ":", p[2], ":", p[4], "/", p[5])
    })
    key[unders] <- unlist(parsed)
  }
  key
}

.bb_params_from_error <- function(error_df, keys) {
  if (is.null(error_df)) {
    return(list(a = rep(NA_real_, length(keys)), b = rep(NA_real_, length(keys))))
  }
  error_df$variant_key <- as.character(error_df$variant_key)
  a_vec <- error_df$`beta-binomial_a`
  b_vec <- error_df$`beta-binomial_b`
  mean_err <- error_df$`Mean error`

  strength_default <- median(a_vec + b_vec, na.rm = TRUE)
  if (!is.finite(strength_default) || strength_default <= 0) strength_default <- 20000
  mean_default <- median(mean_err, na.rm = TRUE)
  if (!is.finite(mean_default) || mean_default <= 0) mean_default <- 1e-6

  idx <- match(keys, error_df$variant_key)
  a <- a_vec[idx]
  b <- b_vec[idx]

  missing <- is.na(a) | is.na(b)
  if (any(missing)) {
    err <- mean_err[idx]
    err[!is.finite(err)] <- mean_default
    a[missing] <- err[missing] * strength_default
    b[missing] <- (1 - err[missing]) * strength_default
  }
  list(a = a, b = b)
}

bb_tail_p <- function(k, n, a, b) {
  if (!is.finite(a) || !is.finite(b) || n <= 0) return(NA_real_)
  k <- as.integer(k); n <- as.integer(n)
  if (k <= 0) return(1)
  if (k > n) return(0)
  ks <- k:n
  logp <- lchoose(n, ks) + lbeta(ks + a, n - ks + b) - lbeta(a, b)
  m <- max(logp)
  sum(exp(logp - m)) * exp(m)
}

bb_tail_p_vec <- function(k_vec, n_vec, a_vec, b_vec) {
  vapply(seq_along(k_vec), function(i) bb_tail_p(k_vec[i], n_vec[i], a_vec[i], b_vec[i]), numeric(1))
}

# Wilcoxon p-values (per-variant, tumor vs reference per-cell VAFs)
wilcox_p <- function(x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  if (sum(!is.na(x)) < 2 || sum(!is.na(y)) < 2) return(1)
  out <- try(wilcox.test(x, y, exact = FALSE)$p.value, silent = TRUE)
  if (inherits(out, "try-error") || is.na(out)) 1 else out
}
# ----------------------------
# PANEL & helpers (ADD THIS)
# ----------------------------
PANEL <- c(
  "EZH2","IDH1","IDH2","FRG1","FRMPD3","TRAPPC8","UNC13","MAST2","STAT5B","LINC00473",
  "DTX1","PIM1","MYD88","TNFAIP3","KLHL6","ZNF292","DDX3X","KDM6A","PRKD2","UBR5","RIPK1",
  "FAF1","CDKN2C","EVI5","RPL5","FAM69A","NRAS","MAN1A2","FAM46C","FCRL5","SLAMF7","SF3B1",
  "SP140","CRBN","FGFR3","CD38","EGR1","NR3C1","IRF4","LTB","CCND3","PRDM1","IKZF1","BRAF",
  "MYC","PVT1","MTAP","RP11-145E5.5","CDKN2A","CDKN2B-AS1","TRAF2","CCND1","YAP1","TMEM123",
  "RP11-315O6.2","ACAT1","NPAT","ATM","CREBL2","CDKN1B","APOLD1","GPRC5D","RP11-392P7.6",
  "HEBP1","KIAA1467","KRAS","PTPN11","RB1","DIS3","NFKBIA","MAX","TRAF3","RSL1D1","GSPT1",
  "RP11-166B2.1","TNFRSF17","SNX29","CYLD","MAF","TNFSF12","FXR2","TP53","WRAP53","RARA",
  "ACTG1","XBP1","OGT","CUL4B"
)
# ----------------------------
# LOH-only panel (TSGs + immune targets)
# Edit as you like; these are all from your provided panel.
# ----------------------------
LOH_PANEL <- c(
  # Tumor suppressors / negative regulators
  "TP53","CDKN2A","CDKN2C","RB1","DIS3","CYLD","PRDM1","KDM6A","ATM","CDKN1B",
  "TRAF3","NFKBIA","MAX",
  "FAM46C","TNFAIP3","EZH2","DDX3X","EGR1",
  # Immune/surface therapy targets
  "CD38","SLAMF7","TNFRSF17","GPRC5D",
  # IMiD pathway (optional but often informative in depletion contexts)
  "CRBN","IKZF1"
)

.in_loh_panel <- function(sym_str) {
  if (is.na(sym_str) || sym_str == "") return(FALSE)
  syms <- trimws(unlist(strsplit(sym_str, "[;,]")))
  any(syms %in% LOH_PANEL)
}

.first_loh_gene <- function(sym_str) {
  if (is.na(sym_str) || sym_str == "") return(NA_character_)
  syms <- trimws(unlist(strsplit(sym_str, "[;,]")))
  hit <- syms[syms %in% LOH_PANEL]
  if (length(hit)) hit[1] else NA_character_
}

# return TRUE if any symbol in a semicolon/comma-separated string is in PANEL
.in_panel <- function(sym_str) {
  if (is.na(sym_str) || sym_str == "") return(FALSE)
  syms <- trimws(unlist(strsplit(sym_str, "[;,]")))
  any(syms %in% PANEL)
}

# return the first matching panel symbol for labeling (or NA)
.first_panel_gene <- function(sym_str) {
  if (is.na(sym_str) || sym_str == "") return(NA_character_)
  syms <- trimws(unlist(strsplit(sym_str, "[;,]")))
  hit <- syms[syms %in% PANEL]
  if (length(hit)) hit[1] else NA_character_
}

# Proportion with a one-cell pseudocount if zero (avoids zero-denominator / brittleness)
# Works with DelayedMatrix / Matrix by coercing to base matrix
prop_with_one_cell <- function(ngt_group_mat) {
  X <- as.matrix(ngt_group_mat)            # force base matrix
  if (ncol(X) == 0) return(rep(0, nrow(X)))# no cells in group -> 0 proportion
  suppressWarnings(storage.mode(X) <- "numeric")
  is_mut <- (X == 1) | (X == 2)            # avoid `%in%` -> no match()
  n_mut  <- rowSums(is_mut, na.rm = TRUE)
  n_tot  <- rowSums(!is.na(X), na.rm = TRUE)
  n_mut_adj <- ifelse(n_mut == 0 & n_tot > 0, 1, n_mut)
  ifelse(n_tot > 0, n_mut_adj / n_tot, 0)
}

classify_variants_and_collect <- function(
  sce,
  sample_col                    = "sample",
  class_col                     = "cell_classification2",   # expects "tumor"/"reference"
  vaf_assay                     = "vaf",
  dp_assay                      = "dp",
  gq_assay                      = "gq",
  ngt_assay                     = "ngt",
  # thresholds (originals)
  dp.threshold                  = 10,
  gq.threshold                  = 20,
  vaf.threshold                 = 10,
  malignant.prop.threshold      = 0.01,
  non.malignant.prop.threshold  = 0.30,
  somatic_ratio_threshold       = 6,
  diff.threshold                = 0.01,
  # NEW: separate DP thresholds for both groups
  dp.tumor.min                  = NULL,
  dp.ref.min                    = NULL,
  # NEW: stats power & FDR controls
  n_min_per_group               = 10,
  q_main                        = 0.05,
  q_relaxed                     = 0.10,
  # NEW: beta-binomial background error filter
  bb_error_df                   = NULL,
  bb_q_cutoff                   = 0.01
) {
  stopifnot(sample_col %in% colnames(SummarizedExperiment::colData(sce)))
  stopifnot(class_col  %in% colnames(SummarizedExperiment::colData(sce)))
  stopifnot(all(c(vaf_assay, dp_assay, gq_assay, ngt_assay) %in% SummarizedExperiment::assayNames(sce)))

  if (is.null(dp.tumor.min)) dp.tumor.min <- dp.threshold
  if (is.null(dp.ref.min))   dp.ref.min   <- max(1, floor(dp.threshold / 2))

  classes_all <- tolower(as.character(SummarizedExperiment::colData(sce)[[class_col]]))
  SummarizedExperiment::colData(sce)[[class_col]] <- classes_all

  # ---- NEW: precompute per-variant panel membership & label gene ----
  if (is.null(bb_error_df) && exists("bb_error_df", inherits = TRUE)) {
    bb_error_df <- get("bb_error_df", inherits = TRUE)
  }

  gene_vec <- SummarizedExperiment::rowData(sce)$Gene.refGene
  gene_on_panel_all <- vapply(gene_vec, .in_panel, logical(1))
  gene_label_first  <- vapply(gene_vec, .first_panel_gene, character(1))
  gene_on_loh_panel_all <- vapply(gene_vec, .in_loh_panel, logical(1))
  loh_label_first       <- vapply(gene_vec, .first_loh_gene, character(1))
  error_key_all <- .variant_key_from_rowdata(sce)
  bb_params <- .bb_params_from_error(bb_error_df, error_key_all)
  bb_a_all <- bb_params$a
  bb_b_all <- bb_params$b

  samples <- unique(na.omit(as.character(SummarizedExperiment::colData(sce)[[sample_col]])))
  variant.type.mat <- matrix("germline", nrow = nrow(sce), ncol = length(samples),
                             dimnames = list(rownames(sce), samples))
  plot.df <- data.frame()
  eps <- 1e-6

  for (s in samples) {
    sample.idx <- which(as.character(SummarizedExperiment::colData(sce)[[sample_col]]) == s)
    if (length(sample.idx) == 0) next

    classes <- tolower(as.character(SummarizedExperiment::colData(sce)[[class_col]][sample.idx]))
    malignant.cells     <- which(classes == "tumor")
    non.malignant.cells <- which(classes == "reference")

    if (length(malignant.cells) == 0 || length(non.malignant.cells) == 0) {
      warning(sprintf("Sample %s skipped: lacks tumor or reference cells.", s))
      next
    }

    vaf.mat.sample <- as.matrix(SummarizedExperiment::assay(sce, vaf_assay)[, sample.idx, drop = FALSE])
    dp.mat.sample  <- as.matrix(SummarizedExperiment::assay(sce, dp_assay)[,  sample.idx, drop = FALSE])
    gq.mat.sample  <- as.matrix(SummarizedExperiment::assay(sce, gq_assay)[,  sample.idx, drop = FALSE])
    ngt.mat.sample <- as.matrix(SummarizedExperiment::assay(sce, ngt_assay)[, sample.idx, drop = FALSE])

    prop.mut.malignant     <- prop_with_one_cell(ngt.mat.sample[, malignant.cells,     drop = FALSE])
    prop.mut.non.malignant <- prop_with_one_cell(ngt.mat.sample[, non.malignant.cells, drop = FALSE])

    dp.malignant  <- rowMeans(dp.mat.sample[, malignant.cells,     drop = FALSE], na.rm = TRUE)
    dp.non.malignant <- rowMeans(dp.mat.sample[, non.malignant.cells, drop = FALSE], na.rm = TRUE)

    gq.malignant  <- rowMeans(gq.mat.sample[, malignant.cells,     drop = FALSE], na.rm = TRUE)
    vaf.malignant <- rowMeans(vaf.mat.sample[, malignant.cells,    drop = FALSE], na.rm = TRUE)

    vaf_tumor_mat <- vaf.mat.sample[, malignant.cells,     drop = FALSE]
    vaf_ref_mat   <- vaf.mat.sample[, non.malignant.cells, drop = FALSE]

    n_vaf_tumor <- rowSums(!is.na(vaf_tumor_mat))
    n_vaf_ref   <- rowSums(!is.na(vaf_ref_mat))

    p_vals <- vapply(seq_len(nrow(vaf_tumor_mat)), function(i) {
      wilcox_p(vaf_tumor_mat[i, ], vaf_ref_mat[i, ])
    }, numeric(1))
    p_adj <- p.adjust(p_vals, method = "BH")
    neglog10p <- -log10(p_vals + 1e-300)

    prop_ratio <- (prop.mut.malignant + eps) / (prop.mut.non.malignant + eps)
    LFC <- log2(prop_ratio)

    is_powered     <- (n_vaf_tumor >= n_min_per_group) & (n_vaf_ref >= n_min_per_group)
    q_cutoff_used  <- ifelse(is_powered, q_main, q_relaxed)
    is_statsig     <- p_adj <= q_cutoff_used

    # -----------------------
    # SOMATIC CALL (BASE)
    # -----------------------
    # Only call somatic if the variant's gene is in the PANEL
    is_somatic_base <-
      gene_on_panel_all &                              # << NEW condition
      (dp.malignant      >= dp.tumor.min) &
      (dp.non.malignant  >= dp.ref.min) &
      (gq.malignant      >= gq.threshold) &
      (vaf.malignant     >= vaf.threshold) &
      (prop.mut.non.malignant <  non.malignant.prop.threshold) &
      (prop.mut.malignant     >= malignant.prop.threshold) &
      ((prop.mut.malignant - prop.mut.non.malignant) >= diff.threshold) &
      (prop_ratio > somatic_ratio_threshold) &
      is_statsig

    # ---- beta-binomial background error gate ----
    vaf_scale <- ifelse(max(vaf.mat.sample, na.rm = TRUE) <= 1, 1, 100)
    alt_mat <- round((vaf.mat.sample / vaf_scale) * dp.mat.sample)
    alt_mat[is.na(alt_mat)] <- 0
    dp_mat <- dp.mat.sample
    dp_mat[is.na(dp_mat)] <- 0

    alt_sum_tumor <- rowSums(alt_mat[, malignant.cells, drop = FALSE], na.rm = TRUE)
    dp_sum_tumor  <- rowSums(dp_mat[, malignant.cells, drop = FALSE], na.rm = TRUE)

    bb_pval <- rep(1, nrow(sce))
    bb_idx <- which(is_somatic_base & is.finite(bb_a_all) & is.finite(bb_b_all) & dp_sum_tumor > 0)
    if (length(bb_idx)) {
      bb_pval[bb_idx] <- bb_tail_p_vec(
        alt_sum_tumor[bb_idx],
        dp_sum_tumor[bb_idx],
        bb_a_all[bb_idx],
        bb_b_all[bb_idx]
      )
    }
    bb_pval[!is.finite(bb_pval)] <- 1
    bb_qval <- p.adjust(bb_pval, method = "BH")
    bb_pass <- bb_qval <= bb_q_cutoff

    is_somatic <- is_somatic_base & bb_pass

    somatic.idx <- which(is_somatic)
    if (length(somatic.idx) > 0) variant.type.mat[somatic.idx, s] <- "somatic"

    # -----------------------
    # LOH LABEL (ADDED)
    # -----------------------
    loh.idx <- which(gene_on_loh_panel_all & is.finite(LFC) & (LFC <= -3))
    if (length(loh.idx) > 0) {
      loh_gene <- loh_label_first[loh.idx]
      variant.type.mat[loh.idx, s] <- paste0("LOH:", loh_gene)
    }
    # Per-sample plotting/export DF (UNCHANGED)
    prop.mut.df <- data.frame(
      malignant_proportion     = prop.mut.malignant,
      non_malignant_proportion = prop.mut.non.malignant,
      malignant_vaf            = vaf.malignant,
      malignant_dp             = dp.malignant,
      reference_dp             = dp.non.malignant,
      malignant_gq             = gq.malignant,
      LFC                      = LFC,
      prop_ratio               = prop_ratio,
      n_vaf_tumor              = n_vaf_tumor,
      n_vaf_ref                = n_vaf_ref,
      p_value                  = p_vals,
      p_adj                    = p_adj,
      q_cutoff_used            = q_cutoff_used,
      neglog10p                = pmin(neglog10p, 7),
      Type                     = ifelse(is_somatic, "Somatic", "Germline"),
      bb_pval                  = bb_pval,
      bb_qval                  = bb_qval,
      bb_pass                  = bb_pass,
      Gene.refGene             = SummarizedExperiment::rowData(sce)$Gene.refGene,
      ID.hg38                  = SummarizedExperiment::rowData(sce)$ID,
      Func.refGene             = SummarizedExperiment::rowData(sce)$Func.refGene,
      ExonicFunc.refGene       = SummarizedExperiment::rowData(sce)$ExonicFunc.refGene,
      AAChange.refGene         = SummarizedExperiment::rowData(sce)$AAChange.refGene,
      Sample                   = s,
      row.names                = rownames(sce)
    )

    plot.df <- rbind(plot.df, prop.mut.df)
  }

  list(variant.type.mat = variant.type.mat, plot.df = plot.df)
}

make_variant_enrichment_plot <- function(
  plot.df,
  somatic_ratio_threshold = 4,
  label_somatic = TRUE,
  label_loh = TRUE,                  # keep ability to label LOH, but no special shape
  facet_ncol = 6,
  label_cols = c("Gene.refGene", "ID.hg38"),
  outline_somatic = TRUE
) {
  req <- c("malignant_proportion","non_malignant_proportion","LFC","Sample")
  stopifnot(all(req %in% colnames(plot.df)))
  df <- as.data.frame(plot.df)

  if (!"neglog10p" %in% names(df)) {
    if ("p_value" %in% names(df)) df$neglog10p <- -log10(pmax(df$p_value, 1e-300)) else df$neglog10p <- 0
  }
  df$neglog10p <- pmin(df$neglog10p, 10)

  to_pct <- function(v) if (isTRUE(max(v, na.rm = TRUE) <= 1)) v * 100 else v
  df$pct_tumor <- to_pct(df$malignant_proportion)
  df$pct_ref   <- to_pct(df$non_malignant_proportion)

  eps <- 1e-6
  tumor_prop <- ifelse(is.na(df$pct_tumor), NA_real_, df$pct_tumor/100)
  ref_prop   <- ifelse(is.na(df$pct_ref),   NA_real_, df$pct_ref/100)
  ratio_tr   <- (tumor_prop + eps) / (ref_prop + eps)

  # Somatic (tumor-enriched)
  df$SomaticFlag <- !is.na(ratio_tr) &
                    (ratio_tr >= somatic_ratio_threshold) &
                    is.finite(tumor_prop) & is.finite(ref_prop) &
                    (tumor_prop > 0)

  # Label column
  labcol <- label_cols[label_cols %in% names(df)]
  if (length(labcol) == 0) {
    df$Label <- rownames(df)
  } else {
    df$Label <- df[[labcol[1]]]
    missing_lab <- is.na(df$Label) | df$Label == ""
    if (any(missing_lab)) df$Label[missing_lab] <- rownames(df)[missing_lab]
  }


  # LOH flag for optional labeling only (uses LOH_PANEL)
  has_loh_gene <- if (exists("LOH_PANEL", inherits = TRUE) && exists(".in_loh_panel", inherits = TRUE)) {
    vapply(df$Gene.refGene, .in_loh_panel, logical(1))
  } else rep(TRUE, nrow(df))
  df$LOHFlag <- has_loh_gene & is.finite(df$LFC) & (df$LFC <= -3)

  # Base plot (unchanged aesthetics; LFC<0 naturally maps to blue)
  p <- ggplot2::ggplot(df, ggplot2::aes(
    x = pct_tumor,
    y = pct_ref,
    color = LFC,
    size  = neglog10p
  )) +
    ggplot2::geom_point(alpha = 0.5, stroke = 0.2) +
    # Somatic guideline only
    ggplot2::geom_abline(
      slope = 1 / somatic_ratio_threshold,
      intercept = 0,
      linetype = "dashed",
      color = "blue"
    ) +
    ggplot2::scale_x_continuous(limits = c(0, 100),
      breaks = c(0, 10, 25, 50, 75, 100),
      labels = scales::percent_format(scale = 1)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 100),
      breaks = c(0, 10, 25, 50, 75, 100),
      labels = scales::percent_format(scale = 1)
    ) +
    ggplot2::scale_size(name = "-log10(p)", range = c(0.1, 3)) +
    ggplot2::scale_color_gradient2(low = "blue", mid = "gray", high = "red", midpoint = 0,
                          name = "log2 FC\n(tumor/ref)") +
    ggplot2::facet_wrap(ggplot2::vars(Sample), ncol = facet_ncol) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Proportion mutated in tumor cells",
      y = "Proportion mutated in reference cells"
    )

  # Outline tumor-enriched (somatic) points (unchanged)
  if (isTRUE(outline_somatic) && any(df$SomaticFlag, na.rm = TRUE)) {
    p <- p + ggplot2::geom_point(
      data = df[df$SomaticFlag, ],
      mapping = ggplot2::aes(x = pct_tumor, y = pct_ref),
      inherit.aes = FALSE,
      shape = 21, fill = NA, stroke = 0.3, size = 2.9
    )
  }

  # Optional labels
  if (isTRUE(label_somatic) && any(df$SomaticFlag, na.rm = TRUE)) {
    label_rows <- df$SomaticFlag & !is.na(df$Label) & df$Label != ""
    if (any(label_rows)) {
      p <- p + ggrepel::geom_text_repel(
        data = df[label_rows, ],
        mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, label = Label),
        inherit.aes = FALSE,
        size = 2.8,
        max.overlaps = 100,
        min.segment.length = 0
      )
    }
  }
  if (isTRUE(label_loh) && any(df$LOHFlag, na.rm = TRUE)) {
    label_rows2 <- df$LOHFlag & !is.na(df$Label) & df$Label != ""
    if (any(label_rows2)) {
      p <- p + ggrepel::geom_text_repel(
        data = df[label_rows2, ],
        mapping = ggplot2::aes(x = pct_tumor, y = pct_ref, label = Label),
        inherit.aes = FALSE,
        size = 2.6,
        max.overlaps = 100,
        min.segment.length = 0
      )
    }
  }

  list(plot = p, data = df)
}

# Helper to derive the best available variant ID per row
.variant_ids_from_rowdata <- function(sce_obj) {
  rd <- SummarizedExperiment::rowData(sce_obj)
  vid <- NULL
  if ("variant_id" %in% colnames(rd)) {
    vid <- as.vector(rd[["variant_id"]])
  }
  if (is.null(vid) && all(c("Chr", "Start", "End", "Ref", "Alt") %in% colnames(rd))) {
    chr  <- as.character(rd$Chr)
    start <- as.character(rd$Start)
    end   <- as.character(rd$End)
    ref   <- as.character(rd$Ref)
    alt   <- as.character(rd$Alt)
    vid <- paste(chr, start, end, ref, alt, sep = "_")
  }
  if (is.null(vid) && "ID" %in% colnames(rd)) {
    vid <- as.character(rd$ID)
  } else if (!is.null(vid) && "ID" %in% colnames(rd)) {
    fallback <- as.character(rd$ID)
    missing <- is.na(vid) | vid == ""
    vid[missing] <- fallback[missing]
  }
  if (is.null(vid)) {
    vid <- rownames(rd)
  }
  missing <- is.na(vid) | vid == ""
  if (any(missing)) {
    vid[missing] <- rownames(rd)[missing]
  }
  vid
}

process_cohort <- function(
  sce_obj,
  cohort_label,
  output_prefix,
  sample_col = "sample",
  class_col = "cell_classification",
  somatic_ratio_threshold = 8,
  write_plots = TRUE
) {
  if (!sample_col %in% colnames(SummarizedExperiment::colData(sce_obj))) {
    stop(sprintf("Sample column '%s' not found for cohort %s", sample_col, cohort_label))
  }
  valid_cells <- !is.na(SummarizedExperiment::colData(sce_obj)[[sample_col]])
  if (!any(valid_cells)) {
    stop(sprintf("No cells retained for cohort %s after removing NA samples.", cohort_label))
  }
  sce_use <- sce_obj[, valid_cells, drop = FALSE]

  res <- classify_variants_and_collect(
    sce = sce_use,
    sample_col = sample_col,
    class_col  = class_col,
    vaf_assay  = "vaf", dp_assay = "dp", gq_assay = "gq", ngt_assay = "ngt",
    dp.threshold = 20, gq.threshold = 50, vaf.threshold = 20,
    malignant.prop.threshold = 0.00, non.malignant.prop.threshold = 0.10,
    somatic_ratio_threshold = somatic_ratio_threshold, diff.threshold = 0.01,
    dp.tumor.min = 20, dp.ref.min = 20,
    n_min_per_group = 20, q_main = 0.01, q_relaxed = 0.01
  )

  out <- make_variant_enrichment_plot(
    res$plot.df,
    somatic_ratio_threshold = somatic_ratio_threshold,
    label_somatic = TRUE,
    facet_ncol = 6
  )

  df <- out$data
  variant_df <- df[df$SomaticFlag | df$LOHFlag, , drop = FALSE]

  rd <- SummarizedExperiment::rowData(sce_use)
  variant_ids <- .variant_ids_from_rowdata(sce_use)
  source_ids <- if ("ID" %in% colnames(rd)) as.character(rd$ID) else rownames(rd)
  source_rownames <- rownames(rd)

  map_idx <- rep(NA_integer_, nrow(variant_df))
  if ("ID.hg38" %in% colnames(variant_df)) {
    map_idx <- match(as.character(variant_df$ID.hg38), source_ids)
  }
  missing_map <- is.na(map_idx)
  if (any(missing_map)) {
    alt_idx <- match(rownames(variant_df)[missing_map], source_rownames)
    map_idx[missing_map] <- alt_idx
  }

  variant_df$variant_id <- variant_ids[map_idx]
  missing_idx <- is.na(variant_df$variant_id) | variant_df$variant_id == ""
  if (any(missing_idx)) {
    variant_df$variant_id[missing_idx] <- rownames(variant_df)[missing_idx]
  }

  variant_df$Category <- ifelse(variant_df$LOHFlag, "LOH",
                           ifelse(variant_df$SomaticFlag, "Somatic", "Other"))

  out_csv <- subset(variant_df,
    select = c(
      variant_id,
      Gene.refGene, Sample,
      malignant_proportion, non_malignant_proportion,
      LFC, neglog10p, p_value, p_adj, Category
    )
  )

  write.csv(out_csv, paste0(output_prefix, ".csv"), row.names = FALSE)

  if (isTRUE(write_plots)) {
    ggplot2::ggsave(
      filename = paste0(output_prefix, ".pdf"),
      plot   = out$plot,
      width  = 12, height = 8, units = "in"
    )

    ggplot2::ggsave(
      filename = paste0(output_prefix, ".png"),
      plot   = out$plot,
      width  = 12, height = 8, units = "in"
    )
  }

  SummarizedExperiment::rowData(sce_obj)$variant_type <- ifelse(
    apply(res$variant.type.mat, 1, function(x) any(x == "somatic")),
    "Somatic", "Germline"
  )
  S4Vectors::metadata(sce_obj)$variant_type_matrix <- res$variant.type.mat

  list(
    sce = sce_obj,
    plot = out$plot,
    csv = out_csv
  )
}

cohorts_to_run <- c("I", "II")
write_plots <- tolower(Sys.getenv("WRITE_PLOTS", "false")) %in% c("1", "true", "yes")
cmd_args <- toupper(commandArgs(trailingOnly = TRUE))
if (length(cmd_args) > 0) {
  cohorts_to_run <- cmd_args
}

if ("I" %in% cohorts_to_run) {
  res_I <- process_cohort(sce_I, cohort_label = "I", output_prefix = "variants_cohortI", write_plots = write_plots)
  sce_I <- res_I$sce
  save(sce_I, file = "SCE_I.rda")
}

if ("II" %in% cohorts_to_run) {
  res_II <- process_cohort(sce_II, cohort_label = "II", output_prefix = "variants_cohortII", write_plots = write_plots)
  sce_II <- res_II$sce
  save(sce_II, file = "SCE_II.rda")
}
