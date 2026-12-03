# CellSync

Single-Cell Genomics Analysis Utilities for Mission Bio data.

CellSync provides end-to-end utilities for single-cell genomics
workflows, including QC, variant annotation, protein/VDJ processing, CNV
analysis, somatic/LOH classification, clone inference, and visualization
helpers.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("ava-amidei/CellSync")
```

Local install (from the package root):

``` r
R CMD INSTALL .
```

Or for development:

``` r

# install.packages("devtools")
devtools::load_all()
```

## Quick start

``` r

library(CellSync)

# Run the full pipeline
res <- run_mm_pipeline(
  h5_dir = "path/to/mission_bio_h5_or_dir",
  out_dir = "mm_outputs",
  run_qc = TRUE,
  run_cnv = TRUE,
  run_somatic = TRUE,
  run_clones = TRUE
)

# Access the updated SCE
sce <- res$sce

# Somatic results
som_res <- classify_variants_and_collect(
  sce,
  sample_col = "Sample",
  exclude_intronic = TRUE
)

# Clone inference (ADO mode)
clone_res <- infer_clones(sce, out_dir = "ADO")
```

## Output structure

When running the pipeline with `out_dir`, outputs are written under
subfolders (e.g., `qc/`, `CNV/`, `somatic/`, `clones/`). Clone inference
writes step-level CSV outputs and a circle plot when enabled.

Default results location (a temporary folder unless you set
`options(cellsync.results_dir = "path")`): - If `out_dir` is not
provided,
[`run_mm_pipeline()`](https://ava-amidei.github.io/CellSync/reference/run_mm_pipeline.md)
writes to `mm_pipeline_outputs/` there. - Cohort helpers default to
step-specific subfolders there (e.g., `01_import/`, `02_qc/`).

## License

MIT License (see `LICENSE`).
