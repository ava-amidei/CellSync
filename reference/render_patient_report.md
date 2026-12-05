# Render a patient report

Render a PDF patient report using results already computed by the
CellSync pipeline (cell classification, CNV, somatic/LOH, clone
inference). The report template mirrors the existing Patient Reports
layout but uses pipeline outputs instead of re-running analyses.

## Usage

``` r
render_patient_report(
  sce,
  sample_id = NULL,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = DEFAULT_REPORT_CLASS_COLS,
  out_dir = "reports",
  output_file = NULL,
  report_template = NULL,
  variant_plot_df = NULL,
  clone_info = NULL,
  clone_out_dir = NULL,
  clone_plot_path = NULL,
  clone_assignments = NULL,
  umap_df = NULL,
  umap_coords = NULL,
  compute_umap = TRUE,
  cnv_plot_path = NULL,
  cnv_plot_dir = NULL,
  tx_history = NULL,
  verbose = TRUE,
  render_args = list()
)
```

## Arguments

- sce:

  SingleCellExperiment with pipeline outputs.

- sample_id:

  character vector of sample IDs to render; defaults to all samples.

- sample_col:

  character vector of candidate sample columns in colData.

- class_col:

  character vector of candidate tumor/reference columns in colData.

- out_dir:

  output directory for rendered reports.

- output_file:

  optional file name for a single-sample report.

- report_template:

  optional path to a custom Rmd template.

- variant_plot_df:

  data.frame from \`classify_variants_and_collect()\`; used to build
  somatic/LOH tables without recomputing.

- clone_info:

  clone info list from \`infer_clones()\`.

- clone_out_dir:

  directory containing clone outputs (step6 CSVs/plots).

- clone_plot_path:

  explicit path to a clone circle plot.

- clone_assignments:

  optional data.frame with \`cell_id\` and \`clone_id\`.

- umap_df:

  optional data.frame with UMAP1/UMAP2 and cell IDs.

- umap_coords:

  optional matrix/data.frame of UMAP coordinates.

- compute_umap:

  logical; compute UMAP if not provided.

- cnv_plot_path:

  optional path to a CNV plot to include.

- cnv_plot_dir:

  optional directory to search for a CNV plot.

- tx_history:

  optional treatment history data.frame for the report.

- verbose:

  logical; whether to emit progress messages.

- render_args:

  named list forwarded to \`rmarkdown::render()\`.

## Value

Invisibly returns a named list of rendered report paths.

## Examples

``` r
# \donttest{
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
som <- classify_variants_and_collect(sce, sample_col = "Sample", verbose = FALSE)
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
if (rmarkdown::pandoc_available()) {
    out <- render_patient_report(som$sce, variant_plot_df = som$plot.df,
                                 out_dir = tempfile(), verbose = FALSE)
    file.exists(unlist(out))
}
#> 
#> 
#> processing file: patient_report.Rmd
#> 1/18                        
#> 2/18 [setup]                
#> 3/18                        
#> 4/18 [report_title]         
#> 5/18                        
#> 6/18 [umap_panel]           
#> 7/18                        
#> 8/18 [variants_tables]      
#> 9/18                        
#> 10/18 [cnv_plot]             
#> 11/18                        
#> 12/18 [clone_visualization]  
#> 13/18                        
#> 14/18 [clone_tables]         
#> 15/18                        
#> 16/18 [tx_history]           
#> 17/18                        
#> 18/18 [clone_assignment_plot]
#> output file: patient_report.knit.md
#> /opt/hostedtoolcache/pandoc/3.8.3/x64/pandoc +RTS -K512m -RTS patient_report.knit.md --to latex --from markdown+autolink_bare_uris+tex_math_single_backslash --output /tmp/RtmpbDvT4s/file1d7e75c8a418/TAP-0000_report.tex --lua-filter /home/runner/work/_temp/Library/rmarkdown/rmarkdown/lua/pagebreak.lua --lua-filter /home/runner/work/_temp/Library/rmarkdown/rmarkdown/lua/latex-div.lua --embed-resources --standalone --syntax-highlighting tango --pdf-engine pdflatex --variable graphics --lua-filter /home/runner/work/_temp/Library/rmarkdown/rmarkdown/lua/extract-data-uri.lua --include-in-header /tmp/RtmpbDvT4s/rmarkdown-str1d7e697667f9.html --variable 'geometry:margin=1in' 
#> Warning: error in running command
#> ! sh: 1: pdflatex: not found
#> Error: LaTeX failed to compile TAP-0000_report.tex. See https://yihui.org/tinytex/r/#debugging for debugging tips. See TAP-0000_report.log for more info.
# }
```
