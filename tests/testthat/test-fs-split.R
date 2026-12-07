testthat::skip_on_cran()
.fs_split_fixture <- function(size = 8L, markers = 5L, e = .001, delta = .001) {
  codes <- matrix(rep(1:4, length.out = size * markers), size, markers)
  list(kern = .fs_kernels(rep(.5, markers), size, e, delta, 996, codes),
    f = seq_len(size), other_fams = list(), cnt1 = lapply(seq_len(size), function(i) .fs_counts(codes, i)),
    stirling = .fs_stirling_table(size, 1024L), nb = size, max_size = 16L)
}

# Cross-platform contract for native vs pure-R binary split scoring:
# structural fields (`g1`, `g2`, names, attributes, nullness) are always
# compared with `identical(..., num.eq = FALSE, single.NA = FALSE)`. Floating
# log-likelihood and description-length leaves (`ll`, `bits`, `all_ll`) can
# differ by a few ULPs across BLAS/libm/long-double implementations (e.g. 1 ULP
# on macOS arm64 / Apple clang 21), so default checks bound finite differences
# at 16 ULPs while keeping exact bitwise checks opt-in via
# `SIBSWIFT_STRICT_BITWISE=true`.
.fs_split_strict_bitwise <- function() {
  identical(tolower(Sys.getenv("SIBSWIFT_STRICT_BITWISE")), "true")
}

.fs_split_value_ulps <- function(actual, expected) {
  abs(actual - expected) / (.Machine$double.eps * pmax(1, abs(expected)))
}

.fs_split_nonfinite_diff <- function(actual, expected, name) {
  if (!identical(is.na(actual), is.na(expected)) ||
      !identical(is.nan(actual), is.nan(expected))) {
    return(paste0(name, " NA/NaN mask differs"))
  }
  nonfinite <- !is.finite(actual) | !is.finite(expected)
  if (any(nonfinite) &&
      !identical(actual[nonfinite], expected[nonfinite],
                 num.eq = FALSE, single.NA = FALSE)) {
    return(paste0(name, " non-finite values differ"))
  }
  NULL
}

.fs_split_values_diff <- function(actual, expected, name, limit = 16,
                                  bitwise = .fs_split_strict_bitwise()) {
  if (!is.double(actual) || !is.double(expected)) {
    return(paste0(name, " is not a double vector"))
  }
  if (length(actual) != length(expected) ||
      !identical(attributes(actual), attributes(expected))) {
    return(paste0(name, " has different length or attributes"))
  }
  nonfinite_diff <- .fs_split_nonfinite_diff(actual, expected, name)
  if (!is.null(nonfinite_diff)) return(nonfinite_diff)
  if (isTRUE(bitwise)) {
    raw_actual <- writeBin(as.vector(actual), raw(), size = 8L)
    raw_expected <- writeBin(as.vector(expected), raw(), size = 8L)
    if (!identical(actual, expected, num.eq = FALSE, single.NA = FALSE) ||
        !identical(raw_actual, raw_expected)) {
      return(paste0(name, " is not bitwise identical"))
    }
    return(NULL)
  }
  finite <- which(is.finite(actual))
  if (!length(finite)) return(NULL)
  ulps <- .fs_split_value_ulps(actual[finite], expected[finite])
  bad <- which(!is.finite(ulps) | ulps > limit)
  if (!length(bad)) return(NULL)
  idx <- finite[[bad[[1L]]]]
  where <- if (length(actual) > 1L) paste0(name, "[", idx, "]") else name
  paste0(
    where, " differs by ", format(ulps[[bad[[1L]]]], digits = 6), " ULP: ",
    format(actual[[idx]], digits = 17), " vs ",
    format(expected[[idx]], digits = 17)
  )
}

.fs_split_container_diff <- function(actual, expected) {
  if (!is.list(actual) || !is.list(expected)) {
    return("split container structure differs")
  }
  same_meta <- identical(names(actual), names(expected)) &&
    identical(attributes(actual), attributes(expected))
  if (!same_meta) return("split container structure differs")
  for (name in setdiff(names(expected), c("ll", "bits"))) {
    if (!identical(actual[[name]], expected[[name]],
                   num.eq = FALSE, single.NA = FALSE)) {
      return(paste0(name, " is not identical"))
    }
  }
  NULL
}

.fs_split_diff <- function(actual, expected, limit = 16,
                           bitwise = .fs_split_strict_bitwise()) {
  if (is.null(actual) || is.null(expected)) {
    same_null <- identical(actual, expected, num.eq = FALSE, single.NA = FALSE)
    return(if (same_null) NULL else "split nullness differs")
  }
  container_diff <- .fs_split_container_diff(actual, expected)
  if (!is.null(container_diff)) return(container_diff)
  for (name in intersect(c("ll", "bits"), names(expected))) {
    diff <- .fs_split_values_diff(
      actual[[name]], expected[[name]], name, limit = limit, bitwise = bitwise
    )
    if (!is.null(diff)) return(diff)
  }
  NULL
}

expect_fs_split <- function(actual, expected, info = NULL, limit = 16,
                            bitwise = .fs_split_strict_bitwise()) {
  diff <- .fs_split_diff(actual, expected, limit = limit, bitwise = bitwise)
  if (!is.null(diff)) {
    prefix <- if (is.null(info)) "" else paste0(info, ": ")
    testthat::fail(paste0(prefix, diff))
  }
  testthat::succeed()
}

expect_fs_split_values <- function(actual, expected, name = "all_ll",
                                   info = NULL, limit = 16,
                                   bitwise = .fs_split_strict_bitwise()) {
  diff <- .fs_split_values_diff(
    actual, expected, name = name, limit = limit, bitwise = bitwise
  )
  if (!is.null(diff)) {
    prefix <- if (is.null(info)) "" else paste0(info, ": ")
    testthat::fail(paste0(prefix, diff))
  }
  testthat::succeed()
}

test_that("standalone binary scoring retains the R path and no split pointer is stored", {
  input <- .fs_split_fixture(4L)
  expect_null(.fs_fused_state$pointer)
  expect_null(.fs_split_pointer())
  expect_fs_split(
    do.call(.fs_best_binary_split, input),
    do.call(.fs_best_binary_split_r, input),
    bitwise = TRUE
  )
  expect_false(exists(".fs_split_state", asNamespace("sibswift"), inherits = FALSE))
  local_mocked_bindings(.fs_best_binary_split_r = function(...) stop("R_SPLIT_SENTINEL"), .package = "sibswift")
  expect_error(do.call(.fs_best_binary_split, input), "R_SPLIT_SENTINEL")
})

test_that("verified native split dispatch admits the e = 0.01 default", {
  fs_test_require_reduction()
  force_native_siblings()
  .fs_fused_scope({
    fs_test_require_split()
    for (size in c(8L, 16L)) {
      input <- .fs_split_fixture(size, e = .01, delta = .001)
      input$f <- setNames(rev(input$f), paste0("member", seq_len(size)))
      expected <- do.call(.fs_best_binary_split_r, input)
      expect_fs_split(do.call(.fs_best_binary_split, input), expected)
    }
    expect_gt(.fs_fused_state$calls$split, 0L)
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("verified native dispatch preserves boundaries and labelled split outputs", {
  fs_test_require_reduction()
  force_native_siblings()
  .fs_fused_scope({
    fs_test_require_split()
    for (size in c(4L, 8L, 16L)) {
      input <- .fs_split_fixture(size)
      input$f <- setNames(rev(input$f), paste0("member", seq_len(size)))
      expected <- do.call(.fs_best_binary_split_r, input)
      expect_fs_split(do.call(.fs_best_binary_split, input), expected)
    }
    input <- .fs_split_fixture(4L, 1L)
    expected <- do.call(.fs_best_binary_split_r, input)
    local_mocked_bindings(.fs_best_binary_split_r = function(...) stop("R_SPLIT_SENTINEL"), .package = "sibswift")
    expect_fs_split(do.call(.fs_best_binary_split, input), expected)
    expect_gt(.fs_fused_state$calls$split, 0L)
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("canonical tied masks and registered native shape guards are preserved", {
  fs_test_require_reduction()
  force_native_siblings()
  .fs_fused_scope({
    pointer <- .fs_split_pointer()
    fs_test_require(!is.null(pointer), "FS split", "split pointer is NULL")
    input <- .fs_split_fixture(4L)
    input$kern$codes[, ] <- 1L
    input$cnt1 <- lapply(1:4, function(i) .fs_counts(input$kern$codes, i))
    prepared <- do.call(.fs_split_inputs, input)
    score <- function(codes = prepared$codes, lh = prepared$lh, audit = TRUE) {
      .Call("fs_split_cpp", codes, lh, prepared$other, prepared$dots,
            as.double(prepared$price), audit, PACKAGE = test_pkg_name())
    }
    result <- score()
    expect_identical(result$evaluated, 3L)
    expect_identical(result$mask, 1L)
    expect_identical(length(result$all_ll), 3L)
    winner <- do.call(.fs_best_binary_split, input)
    expect_identical(winner$g1, 1:2)
    expect_identical(winner$g2, 3:4)
    expect_fs_split(winner, do.call(.fs_best_binary_split_r, input))
    expect_null(score(codes = prepared$codes + 0.0))
    bad <- prepared$codes
    bad[1L] <- 5L
    expect_null(score(codes = bad))
    bad_lh <- prepared$lh
    bad_lh[1L] <- NaN
    expect_null(score(lh = bad_lh))
    expect_null(score(audit = NA))
  })
})

test_that("unsupported model and count inputs execute the actual R scorer", {
  fs_test_require_reduction()
  fs_test_require_split()
  original <- .fs_best_binary_split_r
  calls <- 0L
  local_mocked_bindings(.fs_best_binary_split_r = function(...) {
    calls <<- calls + 1L
    original(...)
  }, .package = "sibswift")
  # A family outside the enumerable size range is not a scoring request, so it
  # stays silent. Arbitrary error rates also stay native because the kernel
  # receives precomputed tables. Invalid model and count inputs warn once.
  for (mode in c("small", "large", "unfloored", "error", "counts", "nonfinite")) {
    input <- .fs_split_fixture(if (mode == "small") 3L else if (mode == "large") 17L else 4L)
    if (mode == "unfloored") input$kern$floor_bits <- Inf
    if (mode == "error") input$kern$e <- .002
    if (mode == "counts") input$cnt1[[1L]][, 1L] <- c(1, 1, 0, 0)
    if (mode == "nonfinite") input$kern$lh[1L, ] <- -Inf
    .fs_fused_scope({
      if (mode %in% c("small", "large", "error")) {
        expect_no_warning(value <- do.call(.fs_best_binary_split, input))
        expect_null(.fs_fused_state$fallbacks$split)
      } else {
        expect_warning(
          value <- do.call(.fs_best_binary_split, input),
          "pure-R split scoring"
        )
        expect_true(nzchar(.fs_fused_state$fallbacks$split))
        expect_no_warning(do.call(.fs_best_binary_split, input))
      }
    })
    expect_fs_split(value, do.call(original, input), info = mode)
  }
  expect_identical(calls, 8L)
})

test_that("split status follows symbol availability and build safety", {
  fs_test_require_reduction()
  fs_test_require_split()
  info <- .fs_split_info()
  altered <- info
  altered$safe_build <- FALSE
  local_mocked_bindings(.fs_split_info = function() altered, .package = "sibswift")
  status <- .fs_split_capability()
  expect_false(status$eligible)
  expect_identical(status$reason, "unsafe_native_build")
  expect_null(status$pointer)
  local_mocked_bindings(.fs_split_info = function() NULL, .package = "sibswift")
  expect_identical(.fs_split_capability()$reason, "native_symbol_unavailable")
})

test_that("explicit R uses reference split scoring", {
  input <- .fs_split_fixture(4L)
  local_mocked_bindings(
    .fs_split_pointer = function(...) NULL,
    .package = "sibswift"
  )
  .fs_fused_scope({
    expect_null(.fs_split_pointer())
    expect_fs_split(
      do.call(.fs_best_binary_split, input),
      do.call(.fs_best_binary_split_r, input),
      bitwise = TRUE
    )
  }, backend = "R")
})

test_that("split remains native under non-default matprod", {
  input <- .fs_split_fixture(4L)
  withr::with_options(list(matprod = "internal"), {
    .fs_fused_scope({
      fs_test_require_split()
      expect_false(is.null(.fs_split_pointer()))
      expect_fs_split(
        do.call(.fs_best_binary_split, input),
        do.call(.fs_best_binary_split_r, input)
      )
    })
  })
})

test_that("split interrupts unwind the reconstruction scope", {
  input <- .fs_split_fixture(4L)
  fs_test_require_reduction()
  force_native_siblings(split = FALSE)
  local_mocked_bindings(.fs_split_inputs = function(...) {
    stop(structure(list(message = "SPLIT_TEST_INTERRUPT"), class = c("interrupt", "condition")))
  }, .package = "sibswift")
  caught <- tryCatch(.fs_fused_scope(do.call(.fs_best_binary_split, input)), interrupt = function(e) TRUE)
  expect_true(caught)
  expect_null(.fs_fused_state$pointer)
})

test_that("a native split computation error does not retry in R", {
  fs_test_require_reduction()
  fs_test_require_split()
  force_native_siblings(split = FALSE)
  input <- .fs_split_fixture(4L)
  prepared <- do.call(.fs_split_inputs, input)
  .fs_fused_scope({
    fs_test_require(!is.null(.fs_split_pointer()), "FS split",
                    "split pointer is NULL")
    local_mocked_bindings(.fs_split_inputs = function(...) prepared, .package = "sibswift")
    env <- new.env(parent = asNamespace("sibswift"))
    env[[".Call"]] <- function(name, ...) {
      if (identical(name, "fs_split_cpp")) return(NULL)
      base::.Call(name, ...)
    }
    score <- .fs_best_binary_split
    environment(score) <- env
    expect_error(do.call(score, input), "No pure-R retry")
  })
})

test_that("directional final contributions preserve every candidate across markers and calls", {
  fs_test_require_reduction()
  force_native_siblings()
  .fs_fused_scope({
    pointer <- .fs_split_pointer()
    fs_test_require(!is.null(pointer), "FS split", "split pointer is NULL")
    codes <- matrix(rep(c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 2L, 3L), 7L), 10L)
    codes[, 2L] <- rev(codes[, 2L])
    codes[, 4L] <- 4L
    codes[, 6L] <- c(3L, 3L, 2L, 2L, 1L, 1L, 4L, 4L, 1L, 2L)
    for (p in list(c(0, .1, .3, .5, .7, .9, 1), c(1, .9, .7, .5, .3, .1, 0))) {
      input <- list(kern = .fs_kernels(p, 10L, .001, .001, 996, codes), f = 1:8,
                    other_fams = list(9:10), cnt1 = lapply(1:10, function(i) .fs_counts(codes, i)),
                    stirling = .fs_stirling_table(10L, 1024L), nb = 10L, max_size = 16L)
      for (f in list(1:8, stats::setNames(8:1, paste0("member", 1:8)))) {
        input$f <- f
        prepared <- do.call(.fs_split_inputs, input)
        actual <- .Call(
          "fs_split_cpp", prepared$codes, prepared$lh, prepared$other,
          prepared$dots, as.double(prepared$price), TRUE,
          PACKAGE = test_pkg_name()
        )
        log_a <- function(g) .fs_log_a_family(input$kern, Reduce(`+`, input$cnt1[g]))
        other <- log_a(9:10)
        reference <- numeric()
        rest <- f[-1L]
        for (mask in 1:(2^length(rest) - 2L)) {
          selected <- bitwAnd(mask, 2^(seq_along(rest) - 1L)) > 0L
          g1 <- c(f[1L], rest[selected])
          g2 <- rest[!selected]
          if (length(g1) < 2L || length(g2) < 2L) next
          acc <- other + log_a(sort(g1)) + log_a(g2)
          reference <- c(reference, sum(.fs_logsumexp2(input$kern$lh + acc)))
        }
        expect_identical(actual$evaluated, length(reference))
        expect_fs_split_values(actual$all_ll, reference, "all_ll")
        expect_fs_split(
          do.call(.fs_best_binary_split, input),
          do.call(.fs_best_binary_split_r, input)
        )
      }
    }
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("split contract accepts 1-ULP rounding, enforces strict structure, and gates bitwise checks", {
  ref_ll <- readBin(
    as.raw(c(0x11, 0xd9, 0x16, 0xa1, 0xc3, 0xe8, 0x79, 0xc0)),
    what = "double", n = 1L, size = 8L, endian = "little"
  )
  arm64_ll <- readBin(
    as.raw(c(0x10, 0xd9, 0x16, 0xa1, 0xc3, 0xe8, 0x79, 0xc0)),
    what = "double", n = 1L, size = 8L, endian = "little"
  )
  expect_false(identical(arm64_ll, ref_ll, num.eq = FALSE, single.NA = FALSE))

  expected <- list(
    g1 = stats::setNames(c(1L, 3L), c("m1", "m3")),
    g2 = stats::setNames(c(2L, 4L), c("m2", "m4")),
    ll = ref_ll,
    bits = -ref_ll
  )
  actual_1ulp <- expected
  actual_1ulp$ll <- arm64_ll
  actual_1ulp$bits <- -arm64_ll

  withr::with_envvar(c(SIBSWIFT_STRICT_BITWISE = ""), {
    expect_null(.fs_split_values_diff(c(-100, arm64_ll), c(-100, ref_ll), "all_ll"))
    expect_null(.fs_split_diff(actual_1ulp, expected))
    expect_null(.fs_split_diff(NULL, NULL))
    drifted <- expected
    drifted$ll <- ref_ll + 20 * .Machine$double.eps * abs(ref_ll)
    expect_match(.fs_split_diff(drifted, expected), "differs by")
  })

  withr::with_envvar(c(SIBSWIFT_STRICT_BITWISE = "true"), {
    expect_match(
      .fs_split_values_diff(c(-100, arm64_ll), c(-100, ref_ll), "all_ll"),
      "not bitwise identical"
    )
    expect_match(.fs_split_diff(actual_1ulp, expected), "not bitwise identical")
    expect_null(.fs_split_diff(expected, expected))
  })

  swapped <- expected
  swapped$g1 <- stats::setNames(c(1L, 2L), c("m1", "m3"))
  expect_identical(.fs_split_diff(swapped, expected), "g1 is not identical")

  renamed <- expected
  names(renamed$g2) <- c("m2", "other")
  expect_identical(.fs_split_diff(renamed, expected), "g2 is not identical")

  expect_identical(.fs_split_diff(NULL, expected), "split nullness differs")
  expect_match(
    .fs_split_values_diff(c(NA_real_, 1), c(NaN, 1), "all_ll"),
    "NA/NaN mask differs"
  )
})
