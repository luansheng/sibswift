.fs_split_fixture <- function(size = 8L, markers = 5L) {
  codes <- matrix(rep(1:4, length.out = size * markers), size, markers)
  list(kern = .fs_kernels(rep(.5, markers), size, .001, .001, 996, codes),
    f = seq_len(size), other_fams = list(), cnt1 = lapply(seq_len(size), function(i) .fs_counts(codes, i)),
    stirling = .fs_stirling_table(size, 1024L), nb = size, max_size = 16L)
}

.fs_split_same <- function(x, y) {
  if (!identical(x, y, num.eq = FALSE, single.NA = FALSE)) return(FALSE)
  if (is.null(x)) return(TRUE)
  identical(writeBin(x$ll, raw(), size = 8L), writeBin(y$ll, raw(), size = 8L)) &&
    identical(writeBin(x$bits, raw(), size = 8L), writeBin(y$bits, raw(), size = 8L))
}

test_that("standalone binary scoring retains the R path and no split pointer is stored", {
  input <- .fs_split_fixture(4L)
  expect_null(.fs_fused_state$pointer)
  expect_null(.fs_split_pointer())
  expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), do.call(.fs_best_binary_split_r, input)))
  expect_false(exists(".fs_split_state", asNamespace("sibswift"), inherits = FALSE))
  local_mocked_bindings(.fs_best_binary_split_r = function(...) stop("R_SPLIT_SENTINEL"), .package = "sibswift")
  expect_error(do.call(.fs_best_binary_split, input), "R_SPLIT_SENTINEL")
})

test_that("verified native dispatch preserves boundaries and labelled split outputs", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native reduction envelope is unverified")
  force_native_siblings()
  .fs_fused_scope({
    skip_if(is.null(.fs_split_pointer()), "Native split envelope is unverified")
    for (size in c(4L, 8L, 16L)) {
      input <- .fs_split_fixture(size)
      input$f <- setNames(rev(input$f), paste0("member", seq_len(size)))
      expected <- do.call(.fs_best_binary_split_r, input)
      expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), expected))
    }
    input <- .fs_split_fixture(4L, 1L)
    expected <- do.call(.fs_best_binary_split_r, input)
    local_mocked_bindings(.fs_best_binary_split_r = function(...) stop("R_SPLIT_SENTINEL"), .package = "sibswift")
    expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), expected))
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("canonical tied masks and registered native shape guards are preserved", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native reduction envelope is unverified")
  force_native_siblings()
  .fs_fused_scope({
    pointer <- .fs_split_pointer()
    skip_if(is.null(pointer), "Native split envelope is unverified")
    input <- .fs_split_fixture(4L)
    input$kern$codes[, ] <- 1L
    input$cnt1 <- lapply(1:4, function(i) .fs_counts(input$kern$codes, i))
    prepared <- do.call(.fs_split_inputs, input)
    score <- function(codes = prepared$codes, lh = prepared$lh, audit = TRUE) {
      .Call(pointer, codes, lh, prepared$other, prepared$dots, as.double(prepared$price), audit)
    }
    result <- score()
    expect_identical(result$evaluated, 3L)
    expect_identical(result$mask, 1L)
    expect_identical(length(result$all_ll), 3L)
    winner <- do.call(.fs_best_binary_split, input)
    expect_identical(winner$g1, 1:2)
    expect_identical(winner$g2, 3:4)
    expect_true(.fs_split_same(winner, do.call(.fs_best_binary_split_r, input)))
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
  original <- .fs_best_binary_split_r
  calls <- 0L
  local_mocked_bindings(.fs_best_binary_split_r = function(...) {
    calls <<- calls + 1L
    original(...)
  }, .package = "sibswift")
  .fs_fused_scope({
    for (mode in c("small", "large", "unfloored", "error", "counts", "nonfinite")) {
      input <- .fs_split_fixture(if (mode == "small") 3L else if (mode == "large") 17L else 4L)
      if (mode == "unfloored") input$kern$floor_bits <- Inf
      if (mode == "error") input$kern$e <- .002
      if (mode == "counts") input$cnt1[[1L]][, 1L] <- c(1, 1, 0, 0)
      if (mode == "nonfinite") input$kern$lh[1L, ] <- -Inf
      expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), do.call(original, input)))
    }
  })
  expect_identical(calls, 6L)
})

test_that("missing symbols and unverified metadata keep native reduction with R split scoring", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native reduction envelope is unverified")
  force_native_siblings(split = FALSE)
  .fs_fused_scope({
    expect_null(.fs_split_pointer("fs_split_symbol_that_does_not_exist"))
    input <- .fs_split_fixture(4L)
    expected <- do.call(.fs_best_binary_split_r, input)
    actual <- .fs_split_info()
    skip_if(is.null(actual), "Native split information is unavailable")
    for (field in c("safe_build", "rounding_ok", "platform_supported")) {
      altered <- actual
      altered[[field]] <- FALSE
      local_mocked_bindings(.fs_split_info = function() altered, .package = "sibswift")
      expect_null(.fs_split_pointer())
      expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), expected))
    }
    local_mocked_bindings(.fs_split_info = function() NULL, .package = "sibswift")
    expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), expected))
    local_mocked_bindings(.fs_split_info = function() stop("SPLIT_ADMISSION_ERROR"), .package = "sibswift")
    expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), expected))
    expect_false(is.null(.fs_fused_state$pointer))
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("unsupported matrix runtime uses R and interrupts unwind the reconstruction scope", {
  input <- .fs_split_fixture(4L)
  withr::local_options(matprod = "internal")
  .fs_fused_scope({
    expect_null(.fs_split_pointer())
    expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), do.call(.fs_best_binary_split_r, input)))
  })
  options(matprod = "default")
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native reduction envelope is unverified")
  force_native_siblings(split = FALSE)
  local_mocked_bindings(.fs_split_inputs = function(...) {
    stop(structure(list(message = "SPLIT_TEST_INTERRUPT"), class = c("interrupt", "condition")))
  }, .package = "sibswift")
  caught <- tryCatch(.fs_fused_scope(do.call(.fs_best_binary_split, input)), interrupt = function(e) TRUE)
  expect_true(caught)
  expect_null(.fs_fused_state$pointer)
})

test_that("split numerical probe compares every candidate and reports its fields", {
  probe <- .fs_split_probe()
  skip_if_not(isTRUE(probe$eligible), "Native split numerical probe is not available")
  expect_identical(probe$reason, "split_numeric_probe_ok")
  expect_match(probe$details, "all_ll=TRUE")
  expect_match(probe$details, "best=TRUE")
  expect_match(probe$details, "cases=[0-9]+")
})

test_that("a failed split probe blocks admission", {
  skip_if_not(isTRUE(.fs_capability_check(.fs_split_info())$eligible),
              "Native split capability is not available")
  local_mocked_bindings(.fs_split_probe = function() {
    list(eligible = FALSE, reason = "split_numeric_probe_mismatch", details = "test")
  }, .package = "sibswift")
  status <- .fs_split_capability()
  expect_false(status$eligible)
  expect_identical(status$reason, "split_numeric_probe_mismatch")
  expect_null(status$pointer)
})

test_that("a native split computation error does not retry in R", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native reduction envelope is unverified")
  skip_if_not(isTRUE(.fs_split_probe()$eligible), "Native split numerical probe is not available")
  force_native_siblings(split = FALSE)
  input <- .fs_split_fixture(4L)
  prepared <- do.call(.fs_split_inputs, input)
  .fs_fused_scope({
    skip_if(is.null(.fs_split_pointer()), "Native split envelope is unverified")
    local_mocked_bindings(.fs_split_inputs = function(...) prepared, .package = "sibswift")
    env <- new.env(parent = asNamespace("sibswift"))
    env[[".Call"]] <- function(name, ...) {
      if (inherits(name, "NativeSymbol")) return(NULL)
      base::.Call(name, ...)
    }
    score <- .fs_best_binary_split
    environment(score) <- env
    expect_error(do.call(score, input), "No pure-R retry")
  })
})

test_that("directional final contributions preserve every candidate across markers and calls", {
  skip_if_not(isTRUE(.fs_fused_check()$eligible), "Native reduction envelope is unverified")
  force_native_siblings()
  .fs_fused_scope({
    pointer <- .fs_split_pointer()
    skip_if(is.null(pointer), "Native split envelope is unverified")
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
        actual <- .Call(pointer, prepared$codes, prepared$lh, prepared$other,
                        prepared$dots, as.double(prepared$price), TRUE)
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
        expect_true(identical(actual$all_ll, reference, num.eq = FALSE, single.NA = FALSE))
        expect_identical(writeBin(actual$all_ll, raw(), size = 8L), writeBin(reference, raw(), size = 8L))
        expect_identical(actual$evaluated, length(reference))
        expect_true(.fs_split_same(do.call(.fs_best_binary_split, input), do.call(.fs_best_binary_split_r, input)))
      }
    }
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("split probe preserves the caller RNG, including absent seed and errors", {
  set.seed(42)
  seed <- .Random.seed
  expected <- stats::runif(3L)
  set.seed(42)
  invisible(.fs_split_probe())
  expect_identical(.Random.seed, seed)
  expect_identical(stats::runif(3L), expected)
  set.seed(42)
  invisible(.fs_split_probe())
  invisible(.fs_split_probe())
  expect_identical(.Random.seed, seed)

  rng_name <- ".Random.seed"
  had_seed <- exists(rng_name, envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(rng_name, envir = .GlobalEnv, inherits = FALSE)
    rm(list = rng_name, envir = .GlobalEnv)
  }
  invisible(.fs_split_probe())
  expect_false(exists(rng_name, envir = .GlobalEnv, inherits = FALSE))
  if (had_seed) {
    assign(rng_name, old_seed, envir = .GlobalEnv)
  }

  set.seed(42)
  seed <- .Random.seed
  local_mocked_bindings(
    .fs_split_probe_impl = function() stop("split probe error"),
    .package = "sibswift"
  )
  expect_error(.fs_split_probe(), "split probe error")
  expect_identical(.Random.seed, seed)

  set.seed(42)
  seed <- .Random.seed
  local_mocked_bindings(
    .fs_split_probe_impl = function() {
      stop(structure(list(message = "split probe interrupt"),
                     class = c("interrupt", "condition")))
    },
    .package = "sibswift"
  )
  interrupted <- tryCatch(.fs_split_probe(), interrupt = function(e) TRUE)
  expect_true(interrupted)
  expect_identical(.Random.seed, seed)
})
