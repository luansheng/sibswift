# Cross-platform contract for the FS stage-1 fixture.
#
# The fixture was generated on Linux. All structural, integer, logical and
# partition fields are exact. `DL` and `curve_DL` are sums of up to eight group
# likelihoods, each itself a sum of marker terms, so platform libm/summation
# can differ in the last few ULPs. The bound below is 64 double-precision ULPs
# per value: eight group terms, with the existing eight-ULP allowance used by
# `.fs_dl_tolerance()`. It is not a general numerical tolerance: any structural,
# group, evaluation or round difference still fails exactly.

.fs_stage1_value_ulps <- function(actual, expected) {
  scale <- pmax(1, abs(expected))
  abs(actual - expected) / (.Machine$double.eps * scale)
}

.fs_stage1_value_difference <- function(actual, expected, name, limit = 64) {
  if (!is.numeric(actual) || length(actual) != length(expected)) {
    return(paste0(name, " has a different type or length"))
  }
  ulps <- .fs_stage1_value_ulps(actual, expected)
  bad <- which(!is.finite(ulps) | ulps > limit)
  if (length(bad)) {
    first <- bad[[1L]]
    return(paste0(
      name, "[", first, "] differs by ",
      format(ulps[[first]], digits = 6), " ULP: ",
      format(actual[[first]], digits = 17), " vs ",
      format(expected[[first]], digits = 17)
    ))
  }
  NULL
}

.fs_stage1_fixture_difference <- function(actual, expected) {
  if (!identical(names(actual), names(expected))) {
    return("result field names differ")
  }
  exact <- setdiff(names(expected), c("DL", "curve_DL"))
  for (name in exact) {
    if (!identical(actual[[name]], expected[[name]],
                   num.eq = FALSE, single.NA = FALSE)) {
      return(paste0(name, " is not identical"))
    }
  }
  for (name in c("DL", "curve_DL")) {
    difference <- .fs_stage1_value_difference(
      actual[[name]], expected[[name]], name
    )
    if (!is.null(difference)) return(difference)
  }
  NULL
}

expect_fs_stage1_fixture <- function(actual, expected, info = NULL) {
  difference <- .fs_stage1_fixture_difference(actual, expected)
  if (!is.null(difference)) {
    testthat::fail(paste0(if (is.null(info)) "" else paste0(info, ": "),
                          difference))
  }
  testthat::succeed()
}
