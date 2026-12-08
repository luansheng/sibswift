testthat::skip_on_cran()
.fs_split_fixture <- function(size = 8L, markers = 5L, e = .001, delta = .001) {
  codes <- matrix(rep(1:4, length.out = size * markers), size, markers)
  list(kern = .fs_kernels(rep(.5, markers), size, e, delta, 996, codes),
    f = seq_len(size), other_fams = list(), cnt1 = lapply(seq_len(size), function(i) .fs_counts(codes, i)),
    stirling = .fs_stirling_table(size, 1024L), nb = size, max_size = 16L)
}

# Native vs pure-R binary split contract on one machine: every field, including
# the floating log-likelihood and description-length leaves (`ll`, `bits`,
# `all_ll`), must be byte identical. Neither path calls BLAS, so no tolerance is
# needed; cross-platform fixtures use their own ULP helpers.
.fs_split_values_equal <- function(actual, expected) {
  is.double(actual) && is.double(expected) &&
    identical(actual, expected, num.eq = FALSE, single.NA = FALSE)
}

.fs_split_equal <- function(actual, expected) {
  identical(actual, expected, num.eq = FALSE, single.NA = FALSE)
}

expect_fs_split <- function(actual, expected, info = NULL) {
  testthat::expect_true(.fs_split_equal(actual, expected), info = info)
}

expect_fs_split_values <- function(actual, expected, info = NULL) {
  testthat::expect_true(.fs_split_values_equal(actual, expected), info = info)
}

test_that("standalone binary scoring retains the R path and no split pointer is stored", {
  input <- .fs_split_fixture(4L)
  expect_null(.fs_fused_state$pointer)
  expect_null(.fs_split_pointer())
  expect_identical(
    do.call(.fs_best_binary_split, input),
    do.call(.fs_best_binary_split_r, input)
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
    expect_identical(
      do.call(.fs_best_binary_split, input),
      do.call(.fs_best_binary_split_r, input)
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
        expect_fs_split_values(actual$all_ll, reference)
        expect_fs_split(
          do.call(.fs_best_binary_split, input),
          do.call(.fs_best_binary_split_r, input)
        )
      }
    }
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("split helper rejects a one-ULP difference and any structural change", {
  ref_ll <- readBin(
    as.raw(c(0x11, 0xd9, 0x16, 0xa1, 0xc3, 0xe8, 0x79, 0xc0)),
    what = "double", n = 1L, size = 8L, endian = "little"
  )
  one_ulp_ll <- readBin(
    as.raw(c(0x10, 0xd9, 0x16, 0xa1, 0xc3, 0xe8, 0x79, 0xc0)),
    what = "double", n = 1L, size = 8L, endian = "little"
  )
  expect_false(identical(one_ulp_ll, ref_ll, num.eq = FALSE, single.NA = FALSE))

  expected <- list(
    g1 = stats::setNames(c(1L, 3L), c("m1", "m3")),
    g2 = stats::setNames(c(2L, 4L), c("m2", "m4")),
    ll = ref_ll,
    bits = -ref_ll
  )
  actual_1ulp <- expected
  actual_1ulp$ll <- one_ulp_ll
  actual_1ulp$bits <- -one_ulp_ll

  expect_true(.fs_split_values_equal(c(-100, ref_ll), c(-100, ref_ll)))
  expect_false(.fs_split_values_equal(c(-100, one_ulp_ll), c(-100, ref_ll)))
  expect_true(.fs_split_equal(expected, expected))
  expect_false(.fs_split_equal(actual_1ulp, expected))
  expect_true(.fs_split_equal(NULL, NULL))

  swapped <- expected
  swapped$g1 <- stats::setNames(c(1L, 2L), c("m1", "m3"))
  expect_false(.fs_split_equal(swapped, expected))

  renamed <- expected
  names(renamed$g2) <- c("m2", "other")
  expect_false(.fs_split_equal(renamed, expected))

  expect_false(.fs_split_equal(NULL, expected))
  expect_false(.fs_split_values_equal(c(NA_real_, 1), c(NaN, 1)))
  expect_false(.fs_split_values_equal(c(Inf, 1), c(-Inf, 1)))
})

test_that("count log-sums do not depend on matprod or column position", {
  set.seed(161)
  m <- 23L
  cnt <- matrix(sample(0:16, 4L * m, replace = TRUE), 4L, m)
  storage.mode(cnt) <- "double"
  weights <- log(c(0.4999, 0.0002, 0.25, 0.2499))
  default <- withr::with_options(
    list(matprod = "default"), .fs_count_log_sum(cnt, weights)
  )
  internal <- withr::with_options(
    list(matprod = "internal"), .fs_count_log_sum(cnt, weights)
  )
  expect_identical(default, internal)
  for (column in seq_len(m)) {
    expect_identical(
      .fs_count_log_sum(cnt[, column, drop = FALSE], weights),
      default[[column]]
    )
  }
  with_zero <- cnt
  with_zero[2L, ] <- 0
  expect_true(all(is.finite(.fs_count_log_sum(with_zero, c(-1, -Inf, -2, -3)))))
})

test_that("native split equals the R reference byte for byte on random codes", {
  fs_test_require_reduction()
  force_native_siblings()
  set.seed(1610)
  for (size in c(9L, 12L)) {
    markers <- 23L
    codes <- matrix(sample(1:4, size * markers, replace = TRUE), size, markers)
    p <- stats::runif(markers, 0.05, 0.95)
    input <- list(
      kern = .fs_kernels(p, size, .01, .001, 996, codes), f = seq_len(size),
      other_fams = list(), cnt1 = lapply(seq_len(size), function(i) .fs_counts(codes, i)),
      stirling = .fs_stirling_table(size, 1024L), nb = size, max_size = 16L
    )
    reference <- .fs_fused_scope(do.call(.fs_best_binary_split_r, input), backend = "R")
    .fs_fused_scope({
      fs_test_require_split()
      expect_fs_split(do.call(.fs_best_binary_split, input), reference, info = size)
    })
  }
})

test_that("size = 16 rev()-named tied splits keep canonical mask across backends and BLAS", {
  fs_test_require_reduction()
  force_native_siblings()
  input <- .fs_split_fixture(16L)
  input$f <- stats::setNames(rev(input$f), paste0("member", seq_len(16L)))

  expected_g1 <- stats::setNames(
    c(3L, 7L, 11L, 15L, 16L),
    c("member14", "member10", "member6", "member2", "member1")
  )

  r_pure <- .fs_fused_scope(
    do.call(.fs_best_binary_split_r, input),
    backend = "R"
  )
  expect_identical(r_pure$g1, expected_g1)

  .fs_fused_scope({
    fs_test_require_split()
    native_default <- do.call(.fs_best_binary_split, input)
    r_scoped <- do.call(.fs_best_binary_split_r, input)
    expect_identical(native_default$g1, expected_g1)
    expect_fs_split(native_default, r_scoped)
    expect_fs_split(native_default, r_pure)

    prepared_default <- do.call(.fs_split_inputs, input)
    raw_default <- .Call(
      "fs_split_cpp", prepared_default$codes, prepared_default$lh,
      prepared_default$other, prepared_default$dots,
      as.double(prepared_default$price), FALSE,
      PACKAGE = test_pkg_name()
    )
    expect_identical(raw_default$mask, 4369L)

    withr::with_options(list(matprod = "internal"), {
      native_internal <- do.call(.fs_best_binary_split, input)
      r_internal <- do.call(.fs_best_binary_split_r, input)
      expect_identical(native_internal$g1, expected_g1)
      expect_fs_split(native_internal, native_default)
      expect_fs_split(r_internal, native_default)

      prepared_internal <- do.call(.fs_split_inputs, input)
      raw_internal <- .Call(
        "fs_split_cpp", prepared_internal$codes, prepared_internal$lh,
        prepared_internal$other, prepared_internal$dots,
        as.double(prepared_internal$price), FALSE,
        PACKAGE = test_pkg_name()
      )
      expect_identical(raw_internal$mask, 4369L)
    })

    # Explicitly exercise 2-lane pairwise SIMD reduction order (Apple Accelerate
    # arm64 `fmla` + `faddp`), which differs by 1 ULP on tied count patterns.
    idx <- 0:(17L^4L - 1L)
    cnt <- t(vapply(0:3, function(j) (idx %/% 17L^j) %% 17L, numeric(length(idx))))
    dots_simd <- matrix(0, length(idx), 9L)
    for (a in 1:3) {
      for (b in 1:3) {
        w <- input$kern$lTE[, a, b]
        dots_simd[, (a - 1L) * 3L + b] <-
          (cnt[1L, ] * w[1L] + cnt[3L, ] * w[3L]) +
          (cnt[2L, ] * w[2L] + cnt[4L, ] * w[4L])
      }
    }
    raw_simd <- .Call(
      "fs_split_cpp", prepared_default$codes, prepared_default$lh,
      prepared_default$other, dots_simd,
      as.double(prepared_default$price), FALSE,
      PACKAGE = test_pkg_name()
    )
    expect_identical(raw_simd$mask, 4369L)
  })
})
