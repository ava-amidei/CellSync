# Run a simplified patient report pipeline

Convenience wrapper around \`run_mm_pipeline()\` for patient-level
reporting.

## Usage

``` r
make_patient_report(
  sce = NULL,
  h5_dir = NULL,
  out_dir = NULL,
  run_annovar = FALSE,
  run_cnv = TRUE,
  run_somatic = TRUE,
  run_clones = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment or NULL; input object.

- h5_dir:

  character(1) or NULL; H5 path or directory if \`sce\` is NULL.

- out_dir:

  character(1) or NULL; output directory.

- run_annovar:

  logical(1); run ANNOVAR annotation.

- run_cnv:

  logical(1); run CNV processing.

- run_somatic:

  logical(1); run somatic classification.

- run_clones:

  logical(1); run clone inference.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  forwarded to \`run_mm_pipeline()\`.

## Value

list as returned by \`run_mm_pipeline()\`.

## Details

\`make_patient_report()\` runs the same steps as \`run_mm_pipeline()\`
(QC, basic annotation, VDJ, protein normalization, and cell type
inference by default) and can optionally run ANNOVAR, CNV, somatic
calls, and clone inference. It writes outputs under \`out_dir\` and
returns the pipeline result list (including the updated SCE). It does
not render the PDF report; use \`render_patient_report()\` with the
returned outputs.

## Examples

``` r
# \donttest{
h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
res <- make_patient_report(h5_dir = h5, out_dir = tempfile(), run_cnv = FALSE,
                           run_basic_annotation = FALSE, verbose = FALSE)
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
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
#> Computing UMAP (n_neighbors=30, min_dist=0.25) ...
#> Saved protein UMAP panel: /tmp/RtmpBiRUzh/file1c5a3660d643/protein/protein_umap_facets.png
#> Warning: No finite marker expression values found for Biology QC plot; skipping marker panel.
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> Warning: Sample TAP-0000: amplification artifact filter enabled but CNV overlap/copy-number data unavailable; skipping artifact demotion.
#> Warning: Removed 15 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).
names(res)
#> [1] "paths"      "vdj"        "cell_types" "somatic"    "sce"       
# }
```
