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

test_that("standalone reductions remain R and missing symbols keep the fallback", {
  x <- matrix(c(0, -53, -53), 1L)
  expect_null(.fs_fused_state$pointer)
  expect_true(.fs_native_exact(.fs_logsumexp2(x), .fs_logsumexp2_r(x)))
  missing <- .fs_fused_check("fs_reduction_symbol_that_does_not_exist")
  expect_false(missing$eligible)
  local_mocked_bindings(.fs_fused_info = function() NULL, .package = "sibswift")
  expect_false(.fs_fused_check()$eligible)
  expect_true(.fs_native_exact(suppressWarnings(.fs_fused_scope(.fs_logsumexp2(x))),
                               .fs_logsumexp2_r(x)))
  expect_null(.fs_fused_state$pointer)
  expect_true(.fs_native_exact(.fs_logsumexp2(x), .fs_logsumexp2_r(x)))
})

test_that("capability checks, not exact runtime identity, gate the general path", {
  actual <- .fs_fused_info()
  skip_if(is.null(actual), "Native information symbol is unavailable")
  altered <- actual
  altered$libc_version <- "unverified"
  local_mocked_bindings(.fs_fused_info = function() altered, .package = "sibswift")
  expect_true(.fs_fused_check()$eligible)
  altered$safe_build <- FALSE
  local_mocked_bindings(.fs_fused_info = function() altered, .package = "sibswift")
  expect_false(.fs_fused_check()$eligible)
  altered <- actual
  altered$rounding_ok <- FALSE
  local_mocked_bindings(.fs_fused_info = function() altered, .package = "sibswift")
  expect_false(.fs_fused_check()$eligible)
})

test_that("verified native candidate is reached and matches adversarial R reductions", {
  status <- .fs_fused_check()
  skip_if_not(isTRUE(status$eligible), "Native candidate envelope is unverified on this host")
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
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("a native reduction error stops without a pure-R retry", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native candidate envelope is unverified on this host")
  force_native_siblings()
  .fs_fused_scope({
    env <- new.env(parent = asNamespace("sibswift"))
    env[[".Call"]] <- function(name, ...) {
      if (inherits(name, "NativeSymbol")) return(NULL)
      base::.Call(name, ...)
    }
    reduce <- .fs_logsumexp2
    environment(reduce) <- env
    expect_error(reduce(matrix(c(0, -53, -53), 1L)), "No pure-R retry")
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("R-math probe corruption and comparator negative controls are detected", {
  status <- .fs_fused_check()
  skip_if_not(isTRUE(status$eligible), "Native candidate envelope is unverified on this host")
  original <- .fs_logsumexp2_r
  local_mocked_bindings(.fs_logsumexp2_r = function(x) {
    out <- original(x)
    if (length(out) && is.finite(out[1L])) out[1L] <- out[1L] + .Machine$double.eps
    out
  }, .package = "sibswift")
  expect_identical(.fs_fused_check()$reason, "numeric_probe_mismatch")
  expect_false(.fs_native_exact(1, 1 + .Machine$double.eps))
  expect_false(.fs_native_exact(0, -0))
  expect_false(.fs_native_exact(NA_real_, NaN))
})
