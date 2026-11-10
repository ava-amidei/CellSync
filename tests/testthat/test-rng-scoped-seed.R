library(testthat)

in_pkg <- function(f) {
  environment(f) <- asNamespace("CellSync")
  f
}

test_that("package seeding reproduces the stream of a plain seed", {
  expected <- withr::with_seed(5, c(runif(1), rnorm(1), sample(100, 1)))
  got <- in_pkg(function() {
    .local_pkg_seed(5)
    c(runif(1), rnorm(1), sample(100, 1))
  })()
  expect_identical(got, expected)
})

test_that("package seeding leaves the caller's RNG state untouched", {
  withr::local_preserve_seed()
  invisible(runif(1))
  before <- .Random.seed
  in_pkg(function() {
    .local_pkg_seed(5)
    runif(10)
  })()
  expect_identical(.Random.seed, before)
})

test_that("a seed set by an inner helper carries to the rest of the same call", {
  expected <- withr::with_seed(5, c(runif(1), rnorm(1)))
  inner <- in_pkg(function() {
    .local_pkg_seed(5)
    runif(1)
  })
  outer <- function() c(inner(), rnorm(1))
  environment(outer) <- list2env(list(inner = inner), parent = asNamespace("CellSync"))
  expect_identical(outer(), expected)
})
