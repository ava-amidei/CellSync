# SCynergy    !(https://github.com/ava-amidei/SCYNERGY/blob/main/SCYNERGY%20Integrative%20Single-Cell%20Analysis(1).png)

Single-Cell Genomics Analysis Utilities for Mission Bio data.


SCynergy provides end-to-end utilities for single-cell genomics workflows,
including QC, variant annotation, protein/VDJ processing, CNV analysis,
somatic/LOH classification, clone inference, and visualization helpers.

## Installation

After pushing to GitHub:

```r
# install.packages("remotes")
remotes::install_github("ava-amidei/SCYNERGY")
```

Local install (from the package root):

```r
R CMD INSTALL .
```

Or for development:

```r
# install.packages("devtools")
devtools::load_all()
```

## Quick start

```r
library(SCynergy)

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

When running the pipeline with `out_dir`, outputs are written under subfolders
(e.g., `qc/`, `CNV/`, `somatic/`, `clones/`). Clone inference writes step-level
CSV outputs and a circle plot when enabled.

Default results location:
- If `out_dir` is not provided, `run_mm_pipeline()` writes to `~/scynergy_results/mm_pipeline_outputs`.
- Cohort helpers default to `~/scynergy_results` with step-specific subfolders (e.g., `01_import/`, `02_qc/`).

## License

MIT License (see `LICENSE`).
