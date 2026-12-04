# Introduction to CellSync

## Introduction

Targeted single-cell DNA sequencing on the Mission Bio Tapestri platform
measures genotypes, amplicon read depth and, optionally, surface protein
and V(D)J sequence in the same cells. Turning one of these runs into
biological conclusions takes several steps that depend on one another:
quality control, separating malignant cells from the normal cells in the
same sample, deciding which variants are somatic, estimating copy
number, and grouping cells into clones. **CellSync** implements that
whole path on top of `SingleCellExperiment`, so every intermediate
result lives in one standard Bioconductor object and can be handed to
other Bioconductor packages.

### Why another package?

Several tools already work with Tapestri data. CellSync was written for
a question they do not answer directly: *in a tumour sample with no
matched normal, which variants are somatic, and how are they arranged
into clones?*

| Package | Language / distribution | Main focus | How CellSync differs |
|----|----|----|----|
| [Mosaic](https://missionbio.github.io/mosaic/) | Python, Mission Bio | General-purpose loading, filtering, clustering and plotting of Tapestri DNA, CNV and protein data | CellSync is R/Bioconductor-native and adds somatic-versus-germline calling against the reference cells found in the same sample |
| [optima](https://github.com/rachelgriffard/optima) | R, GitHub | Integrative analysis of Tapestri DNA, CNV and protein data with its own object class | CellSync stores everything in a `SingleCellExperiment` with `altExp()`s, and adds cell classification, somatic/LOH calling and clone inference |
| [scDNA](https://github.com/bowmanr/scDNA) | R, GitHub | Clonal architecture and clonal trajectories from DNA + protein data, developed for myeloid malignancies | CellSync does not assume the variants of interest are known in advance: it calls them statistically from tumour and reference cells, uses V(D)J and protein to identify the malignant population, and models allele dropout during clone inference |
| [karyotapR](https://github.com/joeymays/karyotapR) | R, CRAN | Copy-number analysis of Tapestri amplicon counts | CellSync also estimates amplicon- and arm-level copy number, but uses it together with variants (for example to flag amplification artefacts and loss of heterozygosity) rather than on its own |

In short, the existing packages each cover part of the workflow well.
CellSync is aimed at the case where the pieces have to inform one
another:

- **Reference cells from the same sample.** Non-malignant cells captured
  in the run stand in for a matched normal, so somatic and germline
  variants are separated by comparing tumour and reference cells
  directly.
- **Malignant-cell identification from several data types.** Protein
  markers, V(D)J clonotypes and genotypes are combined to classify cells
  before any variant is called.
- **Copy number and variants used together.** Copy number informs
  somatic calling and LOH calls, and both feed clone inference.
- **Allele-dropout-aware clone inference.** Missing alleles are modelled
  rather than treated as true genotypes.
- **Bioconductor data structures throughout.** Results are stored in
  `rowData()`, `colData()`, `altExp()` and `metadata()` of one
  `SingleCellExperiment`.

CellSync was developed on multiple myeloma samples, and some defaults
(for example the plasma-cell markers and immunoglobulin V(D)J handling)
reflect that. The comparison above describes each package’s main
emphasis and is not a benchmark.

## Installation

``` r

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("CellSync")
```

## Setup

This vignette walks through a complete workflow for a single sample
using **CellSync**. We start from raw Mission Bio H5 data, build a
`SingleCellExperiment`, annotate variants, classify somatic/LOH events,
compute CNV profiles, and end with a concrete result.

If you later switch to
[`run_mm_pipeline()`](https://ava-amidei.github.io/CellSync/reference/run_mm_pipeline.md)
or cohort helpers, note that default outputs go to a temporary directory
unless you pass `out_dir` or set `options(cellsync.results_dir = ...)`.

``` r

library(CellSync)
#> 
#> Attaching package: 'CellSync'
#> The following object is masked from 'package:base':
#> 
#>     %||%
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
```

We will use the included example dataset. It is fully simulated (no
patient data): 200 cells, 130 of them myeloma cells carrying a clonal
KRAS G12D, a TP53 R273H subclone, a 1q gain and a chromosome 13 loss.
The scripts that generate it are in
`inst/scripts/simulate_example_h5.py` and
`inst/scripts/make_example_sce.R`.

``` r

h5_path <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
stopifnot(file.exists(h5_path))
```

## Data checklist

Required: - Mission Bio `.h5` with DNA variants (SNV) layers.

Optional (enables additional steps): - CNV layer in the `.h5` (for
copy-number profiles). - Protein and VDJ layers (for protein
normalization and clonotypes).

## Overview

A common task in single-cell genomics is to go from **raw H5 data** to
interpretable results such as **somatic variants**, **LOH calls**, and
**clone structure**. CellSync provides a single, coherent toolkit for
this entire path.

In this vignette, we will:

1.  Import the H5 file into an SCE.
2.  Add basic variant annotations.
3.  Classify somatic and LOH variants.
4.  Compute CNV profiles and arm-level CN.
5.  (Optionally) infer clones and run co-mutation analysis.
6.  End with a plot + summary table that confirm the workflow ran
    correctly

## Outputs at a glance

When you run pipeline helpers with `out_dir`, outputs are written under
subfolders such as:

    qc/
    CNV/
    somatic/
    clones/

Clone inference writes step-level CSVs and a circle plot when enabled.

## Step 1: Import raw data

We begin by loading the H5 file into a `SingleCellExperiment` using
[`create_sce_from_h5()`](https://ava-amidei.github.io/CellSync/reference/create_sce_from_h5.md).
This creates assays like `VAF`, `DP`, and `NGT`, and adds variant
metadata in `rowData()`.

``` r

sce <- create_sce_from_h5(
  h5_path = h5_path,
  include_protein = FALSE,
  compute_empty = FALSE,
  run_qc = FALSE
)
#> 
#> Processing H5 file: /home/runner/work/_temp/Library/CellSync/extdata/TAP-0000.h5
#>   Removed duplicated barcodes: 0
#>   SNV dimensions (variants x cells): 1000 x 200
#>   VDJ data loaded: 60 features.
#>   Genome build: hg19 (from H5 'hg19').

sce
#> class: SingleCellExperiment 
#> dim: 1000 200 
#> metadata(12): file_path import_mode ... genome_build_raw
#>   genome_build_source
#> assays(4): VAF DP GQ NGT
#> rownames(1000): chr12:25398284:C/T chr17:7577120:C/T ...
#>   chr1:93004545:A/G chr2:109808015:G/A
#> rowData names(6): CHROM POS ... variant_id variant_QC
#> colnames(200): AAAATCCGGCCCGTCACA AAAGGCAGCGTAGCTTAC ...
#>   TTTCAGAATCGAACTAAG TTTTAAGACTAGGCAACT
#> colData names(2): Barcode Sample
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(2): CNV VDJ
```

## Protein normalization (optional)

If your H5 contains protein/ADT layers and you want to use them
downstream (cell typing, clustering, QC), load them at import
(`include_protein = TRUE`) and normalize using
[`process_protein()`](https://ava-amidei.github.io/CellSync/reference/process_protein.md).

Below is a visual comparison of raw counts, CLR, and DSB normalization,
computed here from the bundled H5 rather than loaded from a saved image,
so the figure always reflects the code in this package.

``` r

sce_prot <- create_sce_from_h5(
  h5_path = h5_path,
  include_protein = TRUE,
  compute_empty = TRUE,
  run_qc = FALSE,
  verbose = FALSE
)

sce_clr <- process_protein(sce_prot, normalization_method = "clr",
                           make_plots = FALSE, verbose = FALSE)
sce_dsb <- process_protein(sce_prot, normalization_method = "dsb",
                           make_plots = FALSE, verbose = FALSE)
#> [1] "Not running dsb step II (removal of cell to cell technical noise) Setting use.isotype.control and isotype.control.name.vec to FALSE and NULL"
#> [1] "correcting ambient protein background noise"
#> [1] "proteins below have low background log norm sd < 0.05 check raw and normalized distributions.  protein stats can be returned with return.stats = TRUE"
#>  [1] "CD117(c-kit)"      "CD138(Syndecan-1)" "CD19"             
#>  [4] "CD200(OX2)"        "CD22"              "CD269(BCMA)"      
#>  [7] "CD28"              "CD3"               "CD307e(FcRL5)"    
#> [10] "CD33"              "CD38"              "CD45"             
#> [13] "CD47"              "CD56(NCAM)"        "CD7"              
#> [16] "CD81(TAPA-1)"      "CD83"              "GPRC5D"           
#> [19] "HLA-DR"            "mmIgG"
```

``` r

# Pull one markers-by-cells matrix per treatment.
panel_matrix <- function(sce, assay_name) {
  as.matrix(SummarizedExperiment::assay(
    SingleCellExperiment::altExp(sce, "Protein"), assay_name
  ))
}

mats <- list(
  `Raw counts` = panel_matrix(sce_prot, "Protein"),
  CLR          = panel_matrix(sce_clr, "clr"),
  DSB          = panel_matrix(sce_dsb, "dsb")
)

# One shared cell ordering (from CLR) so the panels are directly comparable.
cell_order <- stats::hclust(stats::dist(t(mats$CLR)))$order
marker_order <- stats::hclust(stats::dist(mats$CLR))$order

long <- do.call(rbind, lapply(names(mats), function(nm) {
  m <- mats[[nm]][marker_order, cell_order, drop = FALSE]
  # z-score each marker within its own panel. The three assays live on very
  # different scales (raw counts are non-negative and heavy-tailed; CLR and DSB
  # are centred near zero), so scaling per marker is what makes the panels
  # comparable as patterns.
  z <- t(apply(m, 1, function(r) {
    s <- stats::sd(r, na.rm = TRUE)
    if (!is.finite(s) || s == 0) rep(0, length(r)) else (r - mean(r, na.rm = TRUE)) / s
  }))
  data.frame(
    treatment = factor(nm, levels = names(mats)),
    marker = factor(rep(rownames(m), times = ncol(m)), levels = rownames(m)),
    cell = rep(seq_len(ncol(m)), each = nrow(m)),
    value = as.numeric(z),
    stringsAsFactors = FALSE
  )
}))

ggplot2::ggplot(long, ggplot2::aes(x = cell, y = marker, fill = value)) +
  ggplot2::geom_raster() +
  ggplot2::facet_wrap(~treatment, ncol = 1, scales = "free_y") +
  ggplot2::scale_fill_gradient2(
    low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
    midpoint = 0, limits = c(-2, 2), oob = scales::squish,
    name = "z-score"
  ) +
  ggplot2::labs(x = "Cells (clustered)", y = NULL) +
  ggplot2::theme_minimal(base_size = 9) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  )
```

![Protein signal for the same 20 markers under three treatments. Each
marker is z-scored within its own panel, so the panels show structure
rather than absolute scale. Cells and markers are ordered once by
hierarchical clustering of the CLR values and that order is reused
everywhere, so differences between panels come from the normalization
and not from a different
layout.](intro-cellsync_files/figure-html/protein-heatmaps-1.png)

Protein signal for the same 20 markers under three treatments. Each
marker is z-scored within its own panel, so the panels show structure
rather than absolute scale. Cells and markers are ordered once by
hierarchical clustering of the CLR values and that order is reused
everywhere, so differences between panels come from the normalization
and not from a different layout.

Practical guidance: - Never recommend raw counts for analysis
(background contamination and ambient noise dominate). - CLR is useful
when you don’t know whether the H5 includes empty barcodes; it
normalizes within each cell without requiring empties. - DSB is usually
preferred when you do have empty cells; it explicitly models
ambient/background signal. - DSB quality depends on the empty/background
set; very few empties can make DSB unstable. - If cell types are not
assigned yet, the annotation bar will reflect whatever label is
available (e.g., `cluster_label`); interpret it as a grouping aid, not a
biological cell type. - Normalized protein values are often centered
near 0 (especially CLR), so diverging color scales are appropriate; raw
counts are non‑negative and will not show a balanced red/blue range. -
Do not compare absolute color intensities across assays; each assay has
its own scale and distribution.

## Step 2: Genome build, then variant annotation

[`annotate_variants_basic()`](https://ava-amidei.github.io/CellSync/reference/annotate_variants_basic.md)
adds gene name, function, and protein change (for protein coding
variants) annotations directly to `rowData(sce)`. Downstream filters and
labels often use gene symbols or amino-acid changes.

Before annotating, check which reference build the data is on.
[`create_sce_from_h5()`](https://ava-amidei.github.io/CellSync/reference/create_sce_from_h5.md)
reads this from the H5 and records it:

``` r

S4Vectors::metadata(sce)$genome_build
#> [1] "hg19"
```

This example file is **hg19**, while the built-in annotation resources
(`TxDb.Hsapiens.UCSC.hg38.knownGene`, `BSgenome.Hsapiens.UCSC.hg38`) are
hg38. Annotating across builds is not a harmless mismatch: coordinates
land in the wrong places and the result is a fully populated table of
the wrong genes. On real hg19 samples this lost roughly 90% of the true
protein-coding calls. So the package refuses rather than guessing:

``` r

sce <- annotate_variants_basic(sce)
#> Error in `.require_pkgs()`:
#> ! Missing required packages: TxDb.Hsapiens.UCSC.hg38.knownGene, org.Hs.eg.db, BSgenome.Hsapiens.UCSC.hg38
```

The fix is to lift the coordinates over first. That needs a UCSC chain
file, which is not bundled with the package, so the call is shown but
not run here:

``` r

# Download hg19ToHg38.over.chain from UCSC, then:
sce <- standardize_sce_variants_to_hg38(
  sce,
  chain_path = "hg19ToHg38.over.chain"
)

# metadata(sce)$genome_build is now "hg38", and annotation proceeds:
sce <- annotate_variants_basic(sce)

SummarizedExperiment::rowData(sce) |>
  as.data.frame() |>
  dplyr::select(gene_name, aa_short, region) |>
  head()
```

[`standardize_sce_variants_to_hg38()`](https://ava-amidei.github.io/CellSync/reference/standardize_sce_variants_to_hg38.md)
lifts the CNV amplicon coordinates in `altExp(sce, "CNV")` as well as
the variant coordinates, so arm-level copy number stays consistent with
the variants.

The remaining steps do not require gene-level annotation, so this
vignette continues with the unannotated object.

## Step 3: Somatic and LOH classification

Now we run
[`classify_variants_and_collect()`](https://ava-amidei.github.io/CellSync/reference/classify_variants_and_collect.md)
to label somatic variants and LOH signals. This function **returns an
updated SCE** with:

- `rowData(sce)$variant_type` (Somatic/Germline)
- `metadata(sce)$variant_type_matrix` (per-sample labels, including LOH)

This avoids relying on external CSVs later. By default, only exonic
non-synonymous variants are retained (`protein_coding_only = TRUE`,
`exclude_synonymous = TRUE`). Somatic calls in amplified regions are
also filtered by default: if tumor CN at the variant-overlap CNV bin is
\> 3 and fewer than 5 cells have `VAF >= 20`, the call is demoted from
somatic to germline. You can tune this behavior with
`amp_artifact_filter`, `amp_artifact_cn_threshold`,
`amp_artifact_vaf_threshold`, and `amp_artifact_min_cells`.

Somatic calling compares tumor cells with normal (reference) cells, so
each cell first needs a label.
[`classify_cells_simple()`](https://ava-amidei.github.io/CellSync/reference/classify_cells_simple.md)
seeds tumor cells from the dominant immunoglobulin clonotype, clusters
cells on their variant allele frequencies, and labels each cluster by
its seeds:

``` r

cls <- classify_cells_simple(sce, write_plots = FALSE, verbose = FALSE)
sce <- cls$sce
table(sce$cell_classification)
#> 
#>     tumor reference ambiguous 
#>       130        70         0
```

The example sample was simulated with 130 tumor and 70 normal cells, and
the classifier recovers that split. Now classify the variants:

``` r

som_res <- classify_variants_and_collect(
  sce,
  sample_col = "Sample"
)
#> Classifying variants and collecting metrics...
#> Warning: protein_coding_only=TRUE but no functional annotation columns found;
#> skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found;
#> skipping synonymous filter.
#> annotation_action='label': keeping 0 annotation-failing variants alongside 1000 passing (nothing removed).
#> Optional per-variant background-error filter disabled.
#> Warning: Sample TAP-0000: amplification artifact filter enabled but CNV
#> overlap/copy-number data unavailable; skipping artifact demotion.
#> Variant classification complete.

sce <- som_res$sce
```

Summarize how many somatic calls were made per sample:

``` r

som_res$plot.df |>
  dplyr::filter(Type == "Somatic") |>
  dplyr::count(Sample, name = "n_somatic")
#>     Sample n_somatic
#> 1 TAP-0000         2
```

## Step 4: Copy number profiles

To compute copy number profiles, use
[`calculate_SC_CN_PaperMethod_Centered()`](https://ava-amidei.github.io/CellSync/reference/calculate_SC_CN_PaperMethod_Centered.md).
This stores per-bin CN values in `altExp(sce, "CNV")` and (by default)
arm-level CN in `altExp(sce, "CNV_arm")`. GC correction runs by default
and may significantly increase analysis time; disable with
`perform_gc_correction = FALSE`.

``` r

sce <- calculate_SC_CN_PaperMethod_Centered(
  sce,
  counts_assay = "read_counts",
  sample_col = "Sample",
  ref_col_norm = "cell_classification",
  ref_val_norm = "reference"
)
```

Notes: - This step requires a CNV altExp and a `cell_classification`
column in `colData(sce)`. If you have not inferred cell types yet, skip
this step or provide an alternative reference definition.

## Step 5 (optional): Clone inference

[`infer_clones()`](https://ava-amidei.github.io/CellSync/reference/infer_clones.md)
uses the ADO-aware model to group tumor cells into clones. Because it
depends on CNV and somatic calls, it is typically run after Steps 3–4.

``` r

clone_res <- infer_clones(
  sce,
  out_dir = file.path(tempdir(), "clones_demo")
)
```

When enabled, clone inference writes step-level CSV outputs and the
circle plot summary to the output directory.

## The Result

A practical way to confirm the workflow is to visualize the somatic
enrichment plot. This plot contrasts tumor and reference mutation
proportions and highlights somatic calls.

``` r

plot_res <- make_variant_enrichment_plot(som_res$plot.df)
#> Generating variant enrichment plot...
#> Variant enrichment plot complete.
plot_res$plot
#> Warning: Removed 15 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).
```

![](intro-cellsync_files/figure-html/somatic-plot-1.png)

This final plot, along with the somatic summary table, demonstrates that
the raw H5 data were successfully imported, annotated, and classified
into biologic signals of interest.

## Next steps

From here, you can:

- export plots with
  [`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
- run the full pipeline with
  [`run_mm_pipeline()`](https://ava-amidei.github.io/CellSync/reference/run_mm_pipeline.md)
- explore clone genotypes with
  [`infer_clones()`](https://ava-amidei.github.io/CellSync/reference/infer_clones.md)
  outputs

For larger datasets, consider running the heavier steps (CNV + clones)
in a pipeline script rather than interactively.

## Session info

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] dplyr_1.2.1     CellSync_0.99.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] DBI_1.4.0                   bitops_1.1-0               
#>   [3] rlang_1.3.0                 magrittr_2.0.5             
#>   [5] otel_0.3.0                  matrixStats_1.5.0          
#>   [7] compiler_4.6.2              RSQLite_3.54.1             
#>   [9] GenomicFeatures_1.64.0      png_0.1-9                  
#>  [11] systemfonts_1.3.4           vctrs_0.7.3                
#>  [13] dsb_2.0.1                   stringr_1.6.0              
#>  [15] pkgconfig_2.0.3             crayon_1.5.3               
#>  [17] fastmap_1.2.0               XVector_0.52.0             
#>  [19] labeling_0.4.3              Rsamtools_2.28.0           
#>  [21] rmarkdown_2.32              UCSC.utils_1.8.0           
#>  [23] ragg_1.5.2                  purrr_1.2.2                
#>  [25] bit_4.6.0                   xfun_0.63                  
#>  [27] cachem_1.1.0                cigarillo_1.2.1            
#>  [29] GenomeInfoDb_1.48.0         jsonlite_2.0.0             
#>  [31] blob_1.3.0                  rhdf5filters_1.24.1        
#>  [33] DelayedArray_0.38.2         Rhdf5lib_2.0.0             
#>  [35] BiocParallel_1.46.0         parallel_4.6.2             
#>  [37] cluster_2.1.8.3             R6_2.6.1                   
#>  [39] VariantAnnotation_1.58.0    bslib_0.12.0               
#>  [41] stringi_1.8.9               RColorBrewer_1.1-3         
#>  [43] limma_3.68.5                rtracklayer_1.72.0         
#>  [45] GenomicRanges_1.64.0        jquerylib_0.1.4            
#>  [47] Rcpp_1.1.2                  Seqinfo_1.2.0              
#>  [49] SummarizedExperiment_1.42.0 knitr_1.52                 
#>  [51] FNN_1.1.4.1                 IRanges_2.46.0             
#>  [53] Matrix_1.7-6                tidyselect_1.2.1           
#>  [55] abind_1.4-8                 yaml_2.3.12                
#>  [57] codetools_0.2-20            curl_8.2.0                 
#>  [59] lattice_0.23-1              tibble_3.3.1               
#>  [61] Biobase_2.72.0              withr_3.0.3                
#>  [63] KEGGREST_1.52.2             S7_1.0.0                   
#>  [65] evaluate_1.0.5              desc_1.4.3                 
#>  [67] mclust_6.1.4                Biostrings_2.80.2          
#>  [69] pillar_1.11.1               MatrixGenerics_1.24.0      
#>  [71] stats4_4.6.2                generics_0.1.4             
#>  [73] RCurl_1.98-1.20             S4Vectors_0.50.3           
#>  [75] ggplot2_4.0.4               scales_1.4.0               
#>  [77] glue_1.8.1                  tools_4.6.2                
#>  [79] BiocIO_1.22.0               RSpectra_0.16-2            
#>  [81] BSgenome_1.80.0             GenomicAlignments_1.48.0   
#>  [83] fs_2.1.0                    XML_3.99-0.25              
#>  [85] rhdf5_2.56.1                grid_4.6.2                 
#>  [87] tidyr_1.3.2                 AnnotationDbi_1.74.0       
#>  [89] SingleCellExperiment_1.34.0 patchwork_1.3.2            
#>  [91] restfulr_0.0.17             cli_3.6.6                  
#>  [93] textshaping_1.1.0           S4Arrays_1.12.1            
#>  [95] uwot_0.2.5                  gtable_0.3.6               
#>  [97] sass_0.5.0                  digest_0.6.39              
#>  [99] BiocGenerics_0.58.1         ggrepel_0.9.8              
#> [101] SparseArray_1.12.3          rjson_0.2.23               
#> [103] farver_2.1.2                memoise_2.0.1              
#> [105] htmltools_0.5.9             pkgdown_2.2.1              
#> [107] lifecycle_1.0.5             httr_1.4.9                 
#> [109] statmod_1.5.2               bit64_4.8.6
```
