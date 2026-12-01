.fs_native_exact <- function(x, y) {
  if (!identical(x, y, num.eq = FALSE, single.NA = FALSE)) {
    return(FALSE)
  }
  same_bytes <- function(a, b) {
    if (is.double(a)) {
      av <- a
      bv <- b
      attributes(av) <- attributes(bv) <- NULL
      if (!identical(writeBin(av, raw(), size = 8L), writeBin(bv, raw(), size = 8L))) {
        return(FALSE)
      }
    }
    if (is.list(a) && !all(vapply(seq_along(a), function(i) same_bytes(a[[i]], b[[i]]), logical(1)))) {
      return(FALSE)
    }
    aa <- attributes(a)
    bb <- attributes(b)
    is.null(aa) || all(vapply(seq_along(aa), function(i) same_bytes(aa[[i]], bb[[i]]), logical(1)))
  }
  same_bytes(x, y)
}

test_that("standalone reductions remain R and missing symbols stop the default backend", {
  x <- matrix(c(0, -53, -53), 1L)
  expect_null(.fs_fused_state$pointer)
  expect_true(.fs_native_exact(.fs_logsumexp2(x), .fs_logsumexp2_r(x)))
  missing <- .fs_fused_check("fs_reduction_symbol_that_does_not_exist")
  expect_false(missing$eligible)
  local_mocked_bindings(.fs_fused_info = function() NULL, .package = "sibswift")
  expect_false(.fs_fused_check()$eligible)
  expect_error(
    .fs_fused_scope(.fs_logsumexp2(x)),
    "sibship reconstruction"
  )
  expect_null(.fs_fused_state$pointer)
  expect_true(.fs_native_exact(.fs_logsumexp2(x), .fs_logsumexp2_r(x)))
})

test_that("symbol availability and compile-time build safety gate native use", {
  actual <- .fs_fused_info()
  fs_test_require_reduction()
  altered <- actual
  altered$libc_version <- "unverified"
  altered$clang <- TRUE
  altered$long_size <- 8L
  altered$long_digits <- 53L
  local_mocked_bindings(.fs_fused_info = function() altered, .package = "sibswift")
  expect_true(.fs_fused_check()$eligible)
  altered$safe_build <- FALSE
  local_mocked_bindings(.fs_fused_info = function() altered, .package = "sibswift")
  expect_false(.fs_fused_check()$eligible)
  expect_identical(.fs_fused_check()$reason, "unsafe_native_build")
})

test_that("native info exposes no runtime probe or platform verdict", {
  fs_test_require_reduction()
  fs_test_require_pair()
  fs_test_require_split()
  for (info in list(.fs_fused_info(), .fs_pair_info(), .fs_split_info())) {
    expect_false("platform_supported" %in% names(info))
    expect_false("rounding_ok" %in% names(info))
    expect_false("mxcsr" %in% names(info))
    expect_false("x87_control" %in% names(info))
  }
})

test_that("ordinary admission performs no runtime R/C++ numerical probe", {
  fs_test_require_reduction()
  fs_test_require_pair()
  fs_test_require_split()
  local_mocked_bindings(
    .fs_logsumexp2_r = function(...) stop("PROBE_SENTINEL"),
    .package = "sibswift"
  )
  expect_true(.fs_fused_check()$eligible)
  expect_true(.fs_pair_capability()$eligible)
  expect_true(.fs_split_capability()$eligible)
})

test_that("verified native candidate is reached and matches adversarial R reductions", {
  status <- .fs_fused_check()
  fs_test_require_reduction(check = status)
  force_native_siblings()
  .fs_fused_scope({
  expect_false(is.null(.fs_fused_state$pointer))
  fixtures <- list(matrix(c(0, -53, -53), 1L), matrix(c(0, rep(-54, 8L)), 1L),
    matrix(c(0, -1074, -1075, -0, -2^-1074, -.Machine$double.xmin), 2L),
    matrix(c(NA_real_, NaN, Inf, -Inf, 0, -0, NaN, NA_real_, 1), 3L),
    matrix(rep(-Inf, 9L), 1L), matrix(c(.Machine$double.xmax, -.Machine$double.xmax, 0), 1L),
    matrix(numeric(), 0L, 3L), matrix(-seq_len(9L) + 0.0, 3L))
  for (q in c(3L, 9L)) {
    x <- matrix(sin(seq_len(5741L * q)) * 73.123 - 51.275, 5741L, q)
    dimnames(x) <- list(sprintf("M%d", seq_len(nrow(x))), sprintf("S%d", seq_len(q)))
    fixtures[[length(fixtures) + 1L]] <- x
  }
  fixtures[[length(fixtures) + 1L]] <- matrix(c(-1, -2, -3), 1L, dimnames = list(NULL, c("a", "b", "c")))
  payload <- writeBin(NaN, raw(), size = 8L, endian = "little")
  payload[1L] <- as.raw(37L)
  other_nan <- readBin(payload, "double", n = 1L, size = 8L, endian = "little")
  fixtures[[length(fixtures) + 1L]] <- rbind(c(NaN, other_nan, 1), c(NA_real_, NaN, other_nan))
  for (x in fixtures) expect_true(.fs_native_exact(.fs_logsumexp2(x), .fs_logsumexp2_r(x)))
  expected <- .fs_logsumexp2_r(fixtures[[1L]])
  local_mocked_bindings(.fs_logsumexp2_r = function(...) stop("R_FALLBACK_SENTINEL"), .package = "sibswift")
  expect_true(.fs_native_exact(.fs_logsumexp2(fixtures[[1L]]), expected))
  for (x in list(1:3, matrix(1:9, 3L), matrix(1, 3L, 1L), matrix(NA_integer_, 2L, 3L))) {
    expect_error(.fs_logsumexp2(x), "R_FALLBACK_SENTINEL")
  }
  expect_gt(.fs_fused_state$calls$reduction, 0L)
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("a native reduction error stops without a pure-R retry", {
  fs_test_require_reduction()
  force_native_siblings()
  .fs_fused_scope({
    env <- new.env(parent = asNamespace("sibswift"))
    env[[".Call"]] <- function(name, ...) {
      if (identical(name, "fs_reduction_cpp")) return(NULL)
      base::.Call(name, ...)
    }
    reduce <- .fs_logsumexp2
    environment(reduce) <- env
    expect_error(reduce(matrix(c(0, -53, -53), 1L)), "No pure-R retry")
  })
  expect_null(.fs_fused_state$pointer)
})
