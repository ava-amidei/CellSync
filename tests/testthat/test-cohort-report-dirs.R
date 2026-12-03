## The cohort reports must read the folders the cohort_*() steps write.

test_that("cohort_cnv reads the cell-typed objects it needs", {
  expect_identical(deparse(formals(cohort_cnv)$qc_dir),
                   deparse(formals(cohort_assign_cell_types)$out_dir))
})

test_that("each report's default input folder is where its step writes", {
  default_of <- function(fn, arg) deparse(formals(fn)[[arg]])
  expect_identical(default_of(cohort_qc_report, "import_dir"),
                   default_of(cohort_import_h5, "out_dir"))
  expect_identical(default_of(cohort_qc_report, "qc_dir"),
                   default_of(cohort_qc, "out_dir"))
  expect_identical(default_of(cohort_qc_report, "celltypes_dir"),
                   default_of(cohort_assign_cell_types, "out_dir"))
  expect_identical(default_of(cohort_cnv_report, "cnv_dir"),
                   default_of(cohort_cnv, "out_dir"))
  expect_identical(default_of(cohort_genotype_protein_report, "somatic_dir"),
                   default_of(cohort_somatic, "out_dir"))
  expect_identical(default_of(cohort_clone_report, "clones_dir"),
                   default_of(cohort_clones, "out_dir"))
})

# Replace the four reports with recorders so the wrapper can be tested
# without building real cohort objects.
record_reports <- function(env = parent.frame()) {
  calls <- new.env()
  # Each recorder keeps the real report's arguments, because cohort_report_all()
  # only forwards `...` entries that the report actually accepts.
  rec <- function(name, real) {
    f <- function() {
      calls[[name]] <- as.list(environment())
      if (name == "cnv") list(sample_order = NULL) else list()
    }
    formals(f) <- formals(real)
    fenv <- new.env(parent = environment(real))
    fenv$calls <- calls
    fenv$name <- name
    environment(f) <- fenv
    f
  }
  testthat::local_mocked_bindings(
    cohort_qc_report = rec("qc", cohort_qc_report),
    cohort_cnv_report = rec("cnv", cohort_cnv_report),
    cohort_genotype_protein_report = rec("gp", cohort_genotype_protein_report),
    cohort_clone_report = rec("clones", cohort_clone_report),
    .env = env
  )
  calls
}

test_that("cohort_report_all reads the numbered step folders", {
  res <- withr::local_tempdir()
  for (d in c("01_import", "02_qc", "02_cell_types", "03_cnv", "04_somatic", "05_clones")) {
    dir.create(file.path(res, d))
  }
  calls <- record_reports()
  suppressMessages(cohort_report_all(results_dir = res, verbose = FALSE))

  expect_identical(calls$qc$celltypes_dir, file.path(res, "02_cell_types"))
  expect_identical(calls$cnv$cnv_dir, file.path(res, "03_cnv"))
  expect_identical(calls$gp$somatic_dir, file.path(res, "04_somatic"))
  expect_identical(calls$gp$clones_dir, file.path(res, "05_clones"))
  expect_identical(calls$clones$clones_dir, file.path(res, "05_clones"))
})

test_that("cohort_report_all still finds older unnumbered folders", {
  res <- withr::local_tempdir()
  for (d in c("cell_types", "cnv", "somatic", "clones")) dir.create(file.path(res, d))
  calls <- record_reports()
  suppressMessages(cohort_report_all(results_dir = res, verbose = FALSE))

  expect_identical(calls$qc$celltypes_dir, file.path(res, "cell_types"))
  expect_identical(calls$cnv$cnv_dir, file.path(res, "cnv"))
  expect_identical(calls$gp$somatic_dir, file.path(res, "somatic"))
  expect_identical(calls$clones$clones_dir, file.path(res, "clones"))
})

test_that("a folder passed to cohort_report_all overrides the default", {
  res <- withr::local_tempdir()
  mine <- file.path(res, "my_cnv")
  calls <- record_reports()
  expect_no_error(suppressMessages(
    cohort_report_all(results_dir = res, cnv_dir = mine, verbose = FALSE)
  ))
  expect_identical(calls$cnv$cnv_dir, mine)
})
