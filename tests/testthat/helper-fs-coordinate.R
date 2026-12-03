# Cross-platform contract for the FS coordinate-search fixture.
#
# Structure, indices, decisions and stop reasons are exact. Two kinds of
# floating values may differ by the last few ULPs on another platform:
#
# * Every block's `ll`/`bits` leaf (`ll`, `bits`, `ll_hs`, `bits_hs`,
#   `ll_fs`, `bits_fs`) and the same leaves inside `path` are sums of group
#   likelihoods, so platform libm and summation order can move them by a few
#   ULPs. The observed Apple arm64 maxima are 1.679 ULP (`ll` leaves) and
#   1.626 ULP (`bits` leaves); the per-value bound is 64 ULP.
# * Each move's `delta` subtracts two large, nearly equal description lengths,
#   so cancellation amplifies a few ULPs in DL into many ULPs in the
#   difference. The observed Apple arm64 maximum is 91.58 ULP; the per-value
#   bound is 128 ULP.
# * The final coordinate `DL`, itself a sum of block description lengths, is
#   bounded at 64 ULP; the observed Apple arm64 maximum is 1.592 ULP.
#
# This is not a general tolerance: block membership/index fields, `path$kb`,
# move membership/decision fields, sweeps, guards, stop reason and every other
# field are compared strictly. Failures report the path, both values and the
# ULP distance.

.fs_coord_numeric_leaves <- c(
  "ll", "bits", "ll_hs", "bits_hs", "ll_fs", "bits_fs"
)

.fs_coord_leaf_name <- function(path) {
  sub("^.*\\$", "", path)
}

.fs_coord_numeric_ulps <- function(actual, expected) {
  abs(actual - expected) / (.Machine$double.eps * pmax(1, abs(expected)))
}

.fs_coord_numeric_diff <- function(actual, expected, path, limit) {
  if (!is.numeric(actual) || !is.numeric(expected) ||
      typeof(actual) != typeof(expected)) {
    return(paste0(path, " has a different type"))
  }
  if (length(actual) != length(expected) ||
      !identical(attributes(actual), attributes(expected))) {
    return(paste0(path, " has different attributes or length"))
  }
  ulps <- .fs_coord_numeric_ulps(actual, expected)
  bad <- which(!is.finite(ulps) | ulps > limit)
  if (!length(bad)) return(NULL)
  first <- bad[[1L]]
  where <- if (length(actual) > 1L) {
    paste0(path, "[", first, "]")
  } else {
    path
  }
  paste0(
    where, " differs by ", format(ulps[[first]], digits = 6), " ULP: ",
    format(actual[[first]], digits = 17), " vs ",
    format(expected[[first]], digits = 17)
  )
}

.fs_coord_frame_diff <- function(actual, expected, path) {
  if (!is.data.frame(actual) || !is.data.frame(expected)) {
    return(paste0(path, " has a different type"))
  }
  if (!identical(class(actual), class(expected))) {
    return(paste0(path, " has a different class"))
  }
  if (!identical(names(actual), names(expected))) {
    return(paste0(path, " field names differ"))
  }
  if (!identical(row.names(actual), row.names(expected))) {
    return(paste0(path, " row names differ"))
  }
  if (!identical(attributes(actual), attributes(expected))) {
    return(paste0(path, " attributes differ"))
  }
  for (name in names(expected)) {
    difference <- .fs_coord_value_diff(
      actual[[name]], expected[[name]], paste0(path, "$", name)
    )
    if (!is.null(difference)) return(difference)
  }
  NULL
}

.fs_coord_list_diff <- function(actual, expected, path) {
  if (!is.list(actual) || !is.list(expected)) {
    return(paste0(path, " has a different type"))
  }
  if (!identical(names(actual), names(expected))) {
    return(paste0(path, " field names differ"))
  }
  if (!identical(attributes(actual), attributes(expected))) {
    return(paste0(path, " attributes differ"))
  }
  if (length(actual) != length(expected)) {
    return(paste0(path, " has a different length"))
  }
  labels <- names(expected)
  for (i in seq_along(expected)) {
    child <- if (is.null(labels)) {
      paste0(path, "[[", i, "]]")
    } else {
      paste0(path, "$", labels[[i]])
    }
    difference <- .fs_coord_value_diff(
      actual[[i]], expected[[i]], child
    )
    if (!is.null(difference)) return(difference)
  }
  NULL
}

.fs_coord_value_diff <- function(actual, expected, path) {
  if (is.data.frame(actual) || is.data.frame(expected)) {
    return(.fs_coord_frame_diff(actual, expected, path))
  }
  if (is.list(actual) || is.list(expected)) {
    return(.fs_coord_list_diff(actual, expected, path))
  }
  if (is.numeric(actual) && is.numeric(expected) &&
      .fs_coord_leaf_name(path) %in% .fs_coord_numeric_leaves) {
    return(.fs_coord_numeric_diff(actual, expected, path, 64L))
  }
  if (!identical(actual, expected, num.eq = FALSE, single.NA = FALSE)) {
    return(paste0(path, " is not identical"))
  }
  NULL
}

.fs_coord_delta_diff <- function(actual, expected, i) {
  .fs_coord_numeric_diff(
    actual, expected, paste0("moves[[", i, "]]$delta"), 128L
  )
}

.fs_coord_move_diff <- function(actual, expected, i) {
  if (!is.list(actual) || is.null(names(expected)) ||
      !identical(names(actual), names(expected)) ||
      length(actual) != length(expected)) {
    return(paste0("moves[[", i, "]] field names differ"))
  }
  for (name in setdiff(names(expected), "delta")) {
    if (!identical(actual[[name]], expected[[name]],
                   num.eq = FALSE, single.NA = FALSE)) {
      return(paste0("moves[[", i, "]]$", name, " is not identical"))
    }
  }
  .fs_coord_delta_diff(actual$delta, expected$delta, i)
}

.fs_coord_strict_diff <- function(actual, expected, fields) {
  for (name in fields) {
    if (!identical(actual[[name]], expected[[name]],
                   num.eq = FALSE, single.NA = FALSE)) {
      return(paste0(name, " is not identical"))
    }
  }
  NULL
}

.fs_coord_moves_diff <- function(actual, expected) {
  if (!is.list(actual) || !is.list(expected) ||
      !identical(names(actual), names(expected)) ||
      length(actual) != length(expected)) {
    return("moves has a different type, names or length")
  }
  for (i in seq_along(expected)) {
    difference <- .fs_coord_move_diff(actual[[i]], expected[[i]], i)
    if (!is.null(difference)) return(difference)
  }
  NULL
}

.fs_coord_diff <- function(actual, expected) {
  if (!is.list(actual) || !is.list(expected)) {
    return("result has a different type")
  }
  if (!identical(names(actual), names(expected))) {
    return("result field names differ")
  }
  if (!identical(attributes(actual), attributes(expected))) {
    return("result attributes differ")
  }
  difference <- .fs_coord_value_diff(actual$blocks, expected$blocks, "blocks")
  if (!is.null(difference)) return(difference)
  difference <- .fs_coord_numeric_diff(actual$DL, expected$DL, "DL", 64L)
  if (!is.null(difference)) return(difference)
  difference <- .fs_coord_strict_diff(
    actual, expected, c("sweeps", "last_guard", "stop_reason")
  )
  if (!is.null(difference)) return(difference)
  .fs_coord_moves_diff(actual$moves, expected$moves)
}

expect_fs_coord <- function(actual, expected, info = NULL) {
  difference <- .fs_coord_diff(actual, expected)
  if (!is.null(difference)) {
    testthat::fail(paste0(if (is.null(info)) "" else paste0(info, ": "),
                          difference))
  }
  testthat::succeed()
}
