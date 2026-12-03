# Classify somatic variants and collect metrics

Compare tumor vs reference cells within each sample to label variants
and compute per-variant metrics used for enrichment plotting.

## Usage

``` r
classify_variants_and_collect(
  sce,
  sample_col = c("Sample", "sample", "Sample_ID", "SampleID"),
  class_col = c("cell_classification", "final_label", "cell_classification2",
    "tumor_call"),
  vaf_assay = c("VAF", "vaf"),
  dp_assay = c("DP", "dp"),
  gq_assay = c("GQ", "gq"),
  ngt_assay = c("NGT", "ngt"),
  dp.threshold = 0,
  gq.threshold = 0,
  vaf.threshold = 0,
  malignant.prop.threshold = 0.01,
  non.malignant.prop.threshold = 0.3,
  somatic_ratio_threshold = 3,
  diff.threshold = 0.01,
  min_mut_cells_tumor = 5,
  min_mut_cells_ref = 5,
  dp.tumor.min = NULL,
  dp.ref.min = NULL,
  n_min_per_group = 10,
  q_main = 0.05,
  q_relaxed = 0.1,
  pvalue_method = "wilcox",
  statistic = "q",
  germline_barrier = 0.05,
  bb_error_df = NULL,
  bb_q_cutoff = 0.01,
  het_vaf_threshold = 0.2,
  panel = NULL,
  restrict_to_panel = FALSE,
  loh_panel = NULL,
  panel_config_path = NULL,
  amp_artifact_filter = TRUE,
  amp_artifact_cn_threshold = 3,
  amp_artifact_vaf_threshold = 20,
  amp_artifact_min_cells = 5,
  artifact_gene_filter = TRUE,
  noise_prop_ratio_min = 2,
  noise_p_value_max = 0.2,
  noise_min_mut_cells_tumor = 2,
  noise_min_tumor_dp = 40,
  noise_min_ref_dp = 30,
  noise_gene_threshold = 3,
  strong_somatic_min_mut_cells_tumor = 8,
  strong_somatic_p_value_max = 0.01,
  strong_somatic_prop_ratio_min = 8,
  exclude_intronic = FALSE,
  exclude_synonymous = TRUE,
  protein_coding_only = TRUE,
  annotation_action = c("label", "filter", "call"),
  store_plot_df_in_metadata = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain assays \`VAF\`, \`DP\`, \`GQ\`,
  \`NGT\` (case-insensitive via \`\*\_assay\` args) and colData columns
  for sample IDs and cell classification ("tumor"/"reference").

- sample_col:

  character vector; candidate colData column names for sample IDs.

- class_col:

  character vector; candidate colData column names for cell class.

- vaf_assay:

  character vector; candidate assay names for VAF.

- dp_assay:

  character vector; candidate assay names for DP.

- gq_assay:

  character vector; candidate assay names for GQ.

- ngt_assay:

  character vector; candidate assay names for NGT.

- dp.threshold:

  numeric(1); default DP threshold.

- gq.threshold:

  numeric(1); default GQ threshold.

- vaf.threshold:

  numeric(1); default VAF threshold.

- malignant.prop.threshold:

  numeric(1); minimum tumor mutation proportion.

- non.malignant.prop.threshold:

  numeric(1); maximum reference mutation proportion.

- somatic_ratio_threshold:

  numeric(1); tumor/reference proportion ratio cutoff.

- diff.threshold:

  numeric(1); minimum tumor-minus-reference proportion.

- min_mut_cells_tumor:

  integer(1); minimum mutated tumor cells required for somatic calls.

- min_mut_cells_ref:

  integer(1); minimum heterozygous reference cells required for LOH
  calls.

- dp.tumor.min:

  numeric(1) or NULL; tumor DP threshold override.

- dp.ref.min:

  numeric(1) or NULL; reference DP threshold override.

- n_min_per_group:

  integer(1); minimum cells per group for powered tests.

- q_main:

  numeric(1); significance cutoff for powered tests (applied to the
  selected \`statistic\`).

- q_relaxed:

  numeric(1); significance cutoff for underpowered tests (applied to the
  selected \`statistic\`).

- pvalue_method:

  character(1); p-value test to use ("wilcox" or "fisher"). When
  \`"fisher"\`, the test uses all tumor/reference cells with observed
  genotype calls for each variant, excluding missing/unknown NGT calls
  but ignoring DP/GQ thresholds. DP/GQ thresholds still apply to somatic
  gating.

- statistic:

  character(1); significance metric for somatic gating: \`"q"\`
  (default, uses \`p_adj\`) or \`"p"\` (uses raw \`p_value\`).

- germline_barrier:

  numeric(1); half-width of the germline band around the Y = X line
  (default 0.05). Variants with reference proportion below tumor
  proportion minus this value are somatic candidates; those above tumor
  proportion plus this value are LOH candidates.

- bb_error_df:

  data.frame or NULL; beta-binomial error model table with columns
  \`variant_key\`, \`beta-binomial_a\`, \`beta-binomial_b\`, and \`Mean
  error\`. If NULL, the beta-binomial filter is disabled.

- bb_q_cutoff:

  numeric(1); FDR cutoff for beta-binomial error filter.

- het_vaf_threshold:

  numeric(1) in \[0, 1\]; VAF (as a fraction) at or above which a tumor
  cell counts as het-like in the descriptive \`CellsAtHetVAF\` and
  \`AltConcentration\` columns. Not used for calling.

- panel:

  character vector or NULL; optional gene list to restrict calls.

- restrict_to_panel:

  logical(1); if TRUE, restrict analysis to \`panel\` genes.

- loh_panel:

  character vector or NULL; ignored (kept for backwards compatibility).

- panel_config_path:

  character(1) or NULL; ignored (no external panels used).

- amp_artifact_filter:

  logical(1); when TRUE, demote somatic calls in amplified regions with
  low high-VAF support.

- amp_artifact_cn_threshold:

  numeric(1); amplified-region threshold on tumor median copy number at
  the variant-overlap CNV bin.

- amp_artifact_vaf_threshold:

  numeric(1); high-VAF threshold used to count supporting cells
  (supports both 0-1 and 0-100 VAF scales).

- amp_artifact_min_cells:

  integer(1); minimum number of cells with VAF \>=
  \`amp_artifact_vaf_threshold\` required to retain somatic status in
  amplified regions.

- artifact_gene_filter:

  logical(1); when TRUE, demote weak somatic calls in genes with more
  than \`noise_gene_threshold\` near-threshold noise variants.

- noise_prop_ratio_min:

  numeric(1); minimum tumor/reference proportion ratio for a failed
  variant to count toward gene-level noise burden.

- noise_p_value_max:

  numeric(1); maximum p-value for a failed variant to count toward
  gene-level noise burden.

- noise_min_mut_cells_tumor:

  integer(1); minimum tumor mutated cells for a failed variant to count
  toward gene-level noise burden.

- noise_min_tumor_dp:

  numeric(1); minimum tumor mean DP for a failed variant to count toward
  gene-level noise burden.

- noise_min_ref_dp:

  numeric(1); minimum reference mean DP for a failed variant to count
  toward gene-level noise burden.

- noise_gene_threshold:

  integer(1); genes with more than this many noise variants are marked
  artifact-prone.

- strong_somatic_min_mut_cells_tumor:

  integer(1); tumor mutated cell count sufficient to preserve a somatic
  call in an artifact-prone gene.

- strong_somatic_p_value_max:

  numeric(1); p-value sufficient to preserve a somatic call in an
  artifact-prone gene.

- strong_somatic_prop_ratio_min:

  numeric(1); tumor/reference ratio sufficient to preserve a somatic
  call in an artifact-prone gene.

- exclude_intronic:

  logical(1); drop variants labeled intronic.

- exclude_synonymous:

  logical(1); drop synonymous variants (default TRUE).

- protein_coding_only:

  logical(1); keep only exonic/splicing variants (default TRUE).

- annotation_action:

  character(1); what to do with variants that fail \`exclude_intronic\`,
  \`protein_coding_only\` or \`exclude_synonymous\`. \`"label"\`
  (default) keeps them in the output, with the reason in
  \`anno_filter_reason\`, but excludes them from multiple-testing
  correction and from somatic and LOH calls; \`"filter"\` removes them
  before testing; \`"call"\` treats them like any other variant.

- store_plot_df_in_metadata:

  logical(1); store \`plot.df\` in \`sce\` metadata (default TRUE). Set
  FALSE to reduce memory use.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`sce\` (updated with \`rowData\$variant_type\` and
\`metadata\$variant_type_matrix\`), \`variant.type.mat\` (character
matrix: variants x samples), and \`plot.df\` (data.frame of per-variant
metrics).

## Details

Uses rowData columns such as \`Gene.refGene\`, \`Func.refGene\`,
\`ExonicFunc.refGene\`, and \`AAChange.refGene\` when present for
filtering and labeling. By default, synonymous variants are excluded and
only exonic/splicing variants are retained (\`exclude_synonymous =
TRUE\`, \`protein_coding_only = TRUE\`). LOH labels are assigned for
variants with LFC \<= -3 and at least \`min_mut_cells_ref\` heterozygous
reference cells (no external panels required). When CNV copy-number data
are available, LOH labels are suffixed as \`LOH_DEL:\` (CN \< 1.8) or
\`LOH_CN:\` (CN 1.8-2.5); otherwise labels remain \`LOH:\`. When
\`amp_artifact_filter = TRUE\`, somatic calls in amplified regions
(\`tumor CN \> amp_artifact_cn_threshold\`) are demoted to germline when
fewer than \`amp_artifact_min_cells\` cells in the sample meet \`VAF \>=
amp_artifact_vaf_threshold\`. If \`restrict_to_panel = TRUE\`, only
variants matching \`panel\` genes are analyzed.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  vaf <- matrix(c(50, 50, 0, 0, 10, 10, 0, 0), nrow = 2, byrow = TRUE)
  dp <- matrix(20, nrow = 2, ncol = 4)
  gq <- matrix(40, nrow = 2, ncol = 4)
  ngt <- matrix(c(1, 1, 0, 0, 0, 0, 0, 0), nrow = 2, byrow = TRUE)
  coldata <- S4Vectors::DataFrame(
    sample = rep("S1", 4),
    cell_classification = c("tumor", "tumor", "reference", "reference")
  )
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(VAF = vaf, DP = dp, GQ = gq, NGT = ngt),
    rowData = S4Vectors::DataFrame(Gene.refGene = c("TP53", "KRAS")),
    colData = coldata
  )
  classify_variants_and_collect(
    sce,
    n_min_per_group = 1,
    dp.threshold = 0, gq.threshold = 0, vaf.threshold = 0,
    malignant.prop.threshold = 0, non.malignant.prop.threshold = 1,
    somatic_ratio_threshold = 1, diff.threshold = 0,
    dp.tumor.min = 0, dp.ref.min = 0
  )
}
#> Classifying variants and collecting metrics...
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> annotation_action='label': keeping 0 annotation-failing variants alongside 2 passing (nothing removed).
#> Optional per-variant background-error filter disabled.
#> Warning: Sample S1: amplification artifact filter enabled but CNV overlap/copy-number data unavailable; skipping artifact demotion.
#> Variant classification complete.
#> $sce
#> class: SingleCellExperiment 
#> dim: 2 4 
#> metadata(3): variant_type_matrix somatic_p_adjust_method
#>   variant_plot_df
#> assays(4): VAF DP GQ NGT
#> rownames: NULL
#> rowData names(6): Gene.refGene anno_filter_pass ... anno_exonic_func
#>   variant_type
#> colnames: NULL
#> colData names(2): sample cell_classification
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
#> 
#> $variant.type.mat
#>      S1        
#> [1,] "germline"
#> [2,] "germline"
#> 
#> $plot.df
#>   malignant_proportion non_malignant_proportion malignant_vaf
#> 1                  1.0                      0.5            50
#> 2                  0.5                      0.5            10
#>   malignant_dp_covered reference_dp_covered n_covered_tumor n_covered_ref
#> 1                   20                   20               2             2
#> 2                   20                   20               2             2
#>   malignant_dp reference_dp malignant_gq       LFC prop_ratio regression_lwr
#> 1           20           20           40 0.9999986   1.999998             NA
#> 2           20           20           40 0.0000000   1.000000             NA
#>   regression_upr regression_pass germline_barrier reg_intercept reg_slope
#> 1             NA            TRUE             0.05            NA        NA
#> 2             NA            TRUE             0.05            NA        NA
#>   n_mut_tumor n_sc_vaf_tumor single_cell_vaf_pass single_cell_vaf_cutoff
#> 1           2              2                FALSE                     30
#> 2           0              0                FALSE                     30
#>   n_mut_ref n_het_ref SomaticCandidate n_vaf_tumor n_vaf_ref   p_value p_adj
#> 1         0         0            FALSE           2         2 0.1939309     1
#> 2         0         0            FALSE           2         2 0.1939309     1
#>   statistic_used stat_value stat_cutoff_used stat_pass q_cutoff_used neglog10p
#> 1              q          1             0.05     FALSE          0.05 0.7123531
#> 2              q          1             0.05     FALSE          0.05 0.7123531
#>       Type SomaticCall VUSCall VUSMedianDepth VUSVAFThreshold VUSHighVAFCells
#> 1 Germline       FALSE   FALSE             20              25               2
#> 2 Germline       FALSE   FALSE            NaN              25               0
#>   AmpArtifactEligible AmpArtifactCall AmpArtifactCN AmpArtifactVAFHighCells
#> 1               FALSE           FALSE            NA                       2
#> 2               FALSE           FALSE            NA                       0
#>   AmpArtifactReason LOHCall CLNSIG bb_pval bb_qval bb_pass
#> 1                     FALSE   <NA>      NA      NA    TRUE
#> 2                     FALSE   <NA>      NA      NA    TRUE
#>   regression_lower_bound regression_upper_bound regression_pass.1
#> 1                     NA                     NA              TRUE
#> 2                     NA                     NA              TRUE
#>   gate_dp_tumor_pass gate_dp_ref_pass dp_tumor_min_used dp_ref_min_used
#> 1               TRUE             TRUE                 0               0
#> 2               TRUE             TRUE                 0               0
#>   annotation_action anno_filter_pass anno_filter_reason anno_func
#> 1             label             TRUE not_protein_coding      <NA>
#> 2             label             TRUE not_protein_coding      <NA>
#>   anno_exonic_func tumor_read_vaf ref_read_vaf bg_error_rate CellsAtHetVAF
#> 1             <NA>             NA           NA            NA            NA
#> 2             <NA>             NA           NA            NA            NA
#>   AltConcentration NoiseVariant NoiseGeneCount ArtifactGene StrongSomatic
#> 1               NA        FALSE              0        FALSE         FALSE
#> 2               NA        FALSE              0        FALSE         FALSE
#>   ArtifactGeneDemoted Gene.refGene gene_name ID.hg38 Func.refGene
#> 1               FALSE         TP53      TP53    <NA>         <NA>
#> 2               FALSE         KRAS      KRAS    <NA>         <NA>
#>   ExonicFunc.refGene AAChange.refGene aa_change aa_short mutation_label Sample
#> 1               <NA>             <NA>      <NA>     <NA>           <NA>     S1
#> 2               <NA>             <NA>      <NA>     <NA>           <NA>     S1
#> 
```
