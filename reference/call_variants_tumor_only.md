# Annotation-based variant calling without a reference arm

Fallback for samples where \`check_reference_arm()\` returns
\`no_reference\` or \`poor_separation\`. Classifies variants using
population allele frequency, COSMIC and ClinVar membership, and the
fraction of cells carrying the variant – no tumour-vs-reference
contrast.

The carrier fraction is what does most of the work, and it is
single-cell specific: a germline variant is present in essentially every
cell, whereas a subclonal somatic variant is present in a subset. A
variant in ~100% of cells is therefore germline OR a truncal somatic
driver, and those two cannot be told apart without a matched normal –
such variants are returned as \`germline_or_truncal\`, not as calls.

## Usage

``` r
call_variants_tumor_only(
  sce,
  sample_col = "Sample",
  class_col = "cell_classification",
  tumor_label = "tumor",
  pop_af_max = 0.001,
  pop_af_cols = c("gnomAD_exome_ALL", "gnomad41_exome_AF", "gnomAD_genome_ALL",
    "gnomad312_AF", "AF", "ExAC_ALL", "X1000g2015aug_all"),
  germline_carrier_min = 0.9,
  min_mut_cells = 3L,
  min_carrier_frac = 0.01,
  min_median_vaf = 35,
  min_af_consistency = 0,
  exclude_artifact_quadrant = TRUE,
  cluster_window_bp = 500L,
  min_eval_cells = 20L,
  dp.threshold = 10,
  gq.threshold = 30,
  vaf.threshold = 20,
  hotspot_rescue = TRUE,
  cosmic_col = "COSMIC99",
  clinvar_col = "CLNSIG",
  dbsnp_col = "avsnp150",
  panel = NULL,
  restrict_to_panel = FALSE,
  exclude_intronic = TRUE,
  protein_coding_only = TRUE,
  exclude_synonymous = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment with NGT/DP/GQ/VAF assays and ANNOVAR
  annotations.

- sample_col:

  character(1); colData column holding the sample ID.

- class_col:

  character(1) or NULL; classification column. When present, only cells
  labelled \`tumor_label\` are used; when absent or when the sample has
  no such cells, all cells are used and \`cells_used\` records that.

- tumor_label:

  character(1); label marking tumour cells in \`class_col\`.

- pop_af_max:

  numeric(1); population allele frequency above which a variant is
  called \`likely_germline\`.

- pop_af_cols:

  character vector; candidate frequency columns, best first.

- germline_carrier_min:

  numeric(1); carrier fraction at or above which a variant cannot be
  distinguished from germline.

- min_mut_cells:

  integer(1); minimum carrier cells for a candidate.

- min_carrier_frac:

  numeric(1); minimum fraction of evaluable cells carrying the variant.
  \*\*The most important specificity lever here.\*\* Without a reference
  arm nothing else stops a handful of stray genotype calls from becoming
  a "candidate": on a 3770-cell sample, \`min_mut_cells = 3\` alone
  leaves \>8000 of them. A real subclone occupies a meaningful share of
  the cells; three cells in four thousand is noise. Note the effective
  floor is \`max(min_mut_cells, min_carrier_frac \* n_eval)\`, so small
  samples are governed by \`min_mut_cells\`.

- min_median_vaf:

  numeric(1); minimum median VAF across carrier cells. A real
  heterozygous call sits near 50 and a hemizygous/LOH call near 100;
  amplicon and ambient artifacts pile up in the 20-30 band.

- min_af_consistency:

  numeric(1); minimum \`variant_AF_consistency_rate\` from
  \`qc_compute()\`. \*\*Off by default (0), deliberately.\*\* That
  metric is a mean over \*all\* cells rather than over callable ones, so
  it tracks the variant's call rate as much as its genotype coherence:
  on TAP-0117 a threshold of 0.80 discarded DIS3 \`chr13:72775941:T/C\`
  (COSMIC, 75% of cells, median VAF 66) purely because its amplicon has
  low coverage. It is exposed as a parameter, and reported as a column,
  but it is not a safe filter as currently computed.

- exclude_artifact_quadrant:

  logical(1); drop variants whose \`variant_qc_quadrant\` is "Technical
  artifact-prone" (call rate below 20%).

- cluster_window_bp:

  integer(1); candidates within this distance of another candidate in
  the same gene are marked \`clustered_in_gene\`. Several "mutations"
  packed into one amplicon window are usually one artifact, not several
  variants. Flagged for review, not filtered out.

- min_eval_cells:

  integer(1); minimum evaluable cells at the site.

- dp.threshold, gq.threshold, vaf.threshold:

  numeric(1); per-cell genotype quality thresholds. A cell counts as a
  carrier only if it clears all three.

- hotspot_rescue:

  logical(1); allow COSMIC/ClinVar sites past the carrier-fraction
  ceiling as \`hotspot_truncal\`.

- cosmic_col, clinvar_col, dbsnp_col:

  character(1); annotation columns.

- panel:

  character vector or NULL; gene panel.

- restrict_to_panel:

  logical(1); keep only panel genes.

- exclude_intronic, protein_coding_only, exclude_synonymous:

  logical(1); annotation gates, matching
  \`classify_variants_and_collect()\`.

- verbose:

  logical(1); print progress and a category tally.

## Value

list with \`calls\` (one row per variant per sample), \`summary\`
(per-sample category counts) and \`annotation_sources\` (the
\`check_annotation_sources()\` table).

## Output categories

- \`somatic_candidate\`:

  Carrier fraction below \`germline_carrier_min\`, population AF below
  \`pop_af_max\`, passes QC. Too few carriers to be germline. \*\*A
  candidate, not a validated somatic call.\*\*

- \`hotspot_truncal\`:

  Carrier fraction at or above \`germline_carrier_min\` but the site is
  COSMIC-listed or ClinVar pathogenic. Plausible truncal driver; confirm
  against bulk before reporting.

- \`germline_or_truncal\`:

  Carrier fraction at or above \`germline_carrier_min\`, no hotspot
  evidence. Unresolvable without a matched normal.

- \`likely_germline\`:

  Population AF above \`pop_af_max\`.

- \`fail_qc\`:

  Too few evaluable cells or carriers.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
res <- call_variants_tumor_only(sce, protein_coding_only = FALSE,
                                exclude_synonymous = FALSE,
                                exclude_intronic = FALSE, verbose = FALSE)
names(res)
#> [1] "calls"              "summary"            "annotation_sources"
```
