# Changelog

## CellSync 0.99.0

- Initial Bioconductor submission.
- Imports Mission Bio Tapestri H5 files (SNV, CNV, protein and VDJ
  layers) into `SingleCellExperiment` objects.
- Classifies tumor and reference cells from protein, VDJ and genotype
  features.
- Calls copy number, somatic variants and LOH against the in-sample
  reference cells, with a tumor-only mode when no reference arm is
  available.
- Infers SNV clones and splits them further into copy-number subclones.
- Provides cohort-level steps, cohort reports, oncoprints and patient
  reports.
- Includes a fully simulated example sample (`TAP-0000`) and an
  introductory vignette.
