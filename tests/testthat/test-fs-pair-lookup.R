.fs_pair_test_route <- function() {
  env <- new.env(parent = asNamespace("sibswift"))
  calls <- 0L
  env[[".Call"]] <- function(name, ...) {
    if (identical(name, "fs_pairs_cpp")) calls <<- calls + 1L
    base::.Call(name, ...)
  }
  score <- .fs_pair_lookup
  environment(score) <- env
  list(score = score, calls = function() calls)
}

.fs_pair_test_exact <- function(a, b) identical(a, b, num.eq = FALSE, single.NA = FALSE)

test_that("guarded pair lookup matches complete reference matrices across sizes", {
  fs_test_require_reduction()
  fs_test_require_pair()
  force_native_siblings()
  route <- .fs_pair_test_route()
  set.seed(34019)
  make <- function(n, m = 7L) {
    codes <- matrix(sample.int(4L, n * m, replace = TRUE), n, m)
    p <- rep(c(0, 1, .163, .417, .731, .99, .01), length.out = m)
    .fs_kernels(p, n, .001, .001, 996, codes)
  }
  cfg <- .fs_config()
  threshold_masks <- function(pm) {
    unrelated <- outer(pm$llU, pm$llU, "+")
    list(fs = pm$llFS - unrelated > cfg$screen_fs, hs = pm$llHS - unrelated > cfg$screen_hs)
  }
  sizes <- c(1:4, 15:17, 31:33, 255:257, 270:272, 511:513, 1023:1024)
  .fs_fused_scope({
    expect_true(.fs_pair_admitted())
    native_increment <- 1L
    for (n in sizes) {
      kern <- make(n)
      reference <- .fs_pair_matrices(kern)
      prior_calls <- route$calls()
      value <- route$score(kern)
      expect_true(.fs_pair_test_exact(reference, value), info = paste("whole pair matrix", n))
      expect_identical(route$calls(), prior_calls + native_increment)
      expect_gt(.fs_fused_state$calls$pair, 0L)
      expect_true(.fs_pair_test_exact(diag(reference$llFS), diag(value$llFS)))
      expect_true(.fs_pair_test_exact(diag(reference$llHS), diag(value$llHS)))
      expect_identical(reference$floor_hits, value$floor_hits)
      expect_true(.fs_pair_test_exact(reference$llFS - t(reference$llFS), value$llFS - t(value$llFS)))
      if (n > 1L) {
        a <- .fs_hs_screen(reference, cfg)
        b <- .fs_hs_screen(value, cfg)
        expect_true(.fs_pair_test_exact(a, b))
        expect_true(.fs_pair_test_exact(threshold_masks(reference), threshold_masks(value)))
      }
    }
    for (n in c(1L, 17L, 257L, 270L)) {
      kern <- make(n, 3L)
      kern$TE[] <- 0
      kern$giE[] <- 0
      reference <- .fs_pair_matrices(kern)
      value <- route$score(kern)
      expect_true(.fs_pair_test_exact(reference, value))
      expect_identical(value$floor_hits, c(FS = as.integer(3 * n * n), HS = as.integer(3 * n * n)))
    }
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("the e = 0.01 default is admitted by native pair scoring", {
  fs_test_require_reduction()
  fs_test_require_pair()
  force_native_siblings()
  route <- .fs_pair_test_route()
  set.seed(34019)
  p <- rep(c(0, 1, .163, .417, .731, .99, .01), length.out = 7L)
  .fs_fused_scope({
    for (n in c(16:31, 257L)) {
      codes <- matrix(sample.int(4L, n * 7L, replace = TRUE), n, 7L)
      kern <- .fs_kernels(p, n, .01, .001, 996, codes)
      reference <- .fs_pair_matrices(kern)
      before <- route$calls()
      native <- route$score(kern)
      expect_identical(route$calls(), before + 1L, info = paste("n", n))
      expect_true(.fs_pair_test_exact(reference, native), info = paste("n", n))
    }
  })
})

test_that("pair tables and the R reference do not depend on matrix products", {
  set.seed(34019)
  n <- 270L
  m <- 7L
  codes <- matrix(sample.int(4L, n * m, replace = TRUE), n, m)
  p <- rep(c(0, 1, .163, .417, .731, .99, .01), length.out = m)
  kern <- .fs_kernels(p, n, .01, .001, 996, codes)
  tables <- .fs_pair_tables(kern)
  reference <- .fs_pair_matrices(kern)
  # The internal matrix product accumulates in extended precision, so any
  # matrix product left in the pair path would change result bits here.
  withr::with_options(list(matprod = "internal"), {
    expect_true(.fs_pair_test_exact(.fs_pair_tables(kern), tables))
    expect_true(.fs_pair_test_exact(.fs_pair_matrices(kern), reference))
  })
  expect_true(tables$symmetric)
  idx <- c(270L, 3L, 257L, 17L, 256L)
  subset <- .fs_pair_matrices(kern, idx)
  expect_true(.fs_pair_test_exact(subset$llFS, reference$llFS[idx, idx]))
  expect_true(.fs_pair_test_exact(subset$llHS, reference$llHS[idx, idx]))
  expect_true(.fs_pair_test_exact(subset$llU, reference$llU[idx]))
})

test_that("pair lookup uses the genuine R reference outside the admitted envelope", {
  make <- function(n = 24L) {
    .fs_kernels(c(.13, .77, .5), n, .001, .001, 996, matrix(rep(1:4, length.out = n * 3L), n, 3L))
  }
  expect_reference <- function(kern, idx = NULL, reason = NULL) {
    route <- .fs_pair_test_route()
    if (is.null(reason)) {
      expect_no_warning(value <- route$score(kern, idx))
    } else {
      expect_warning(value <- route$score(kern, idx), "pure-R pair scoring")
      expect_match(.fs_fused_state$fallbacks$pair, reason, fixed = TRUE)
    }
    expect_true(.fs_pair_test_exact(.fs_pair_matrices(kern, idx), value))
    expect_identical(route$calls(), 0L)
  }
  kern <- make()
  fs_test_require_reduction()
  fs_test_require_pair()
  force_native_siblings()
  # A subset lookup is pure R by design and must not warn; every refused
  # whole-cohort request warns once per scope, so each case gets its own scope.
  .fs_fused_scope(expect_reference(kern, c(24L, 2L, 1L)))
  grid <- kern
  grid$floor_bits <- Inf
  .fs_fused_scope(expect_reference(grid, reason = "dropout rate or floor"))
  .fs_fused_scope({
    route <- .fs_pair_test_route()
    nondefault <- .fs_kernels(kern$p, kern$n, .002, .001, 996, kern$codes)
    expect_no_warning(value <- route$score(nondefault))
    expect_true(.fs_pair_test_exact(.fs_pair_matrices(nondefault), value))
    expect_identical(route$calls(), 1L)
    expect_null(.fs_fused_state$fallbacks$pair)
  })
  expect_reference(kern)
  oversized <- make(1025L)
  oversized$max_individuals <- 1024L
  .fs_fused_scope(expect_reference(oversized, reason = "individual count"))
  expect_null(.fs_fused_state$pointer)
})

test_that("a whole-cohort pair request beyond the native marker limit warns once", {
  fs_test_require_reduction()
  fs_test_require_pair()
  m <- .fs_native_max_markers + 1L
  n <- 8L
  codes <- matrix(rep(1:4, length.out = n * m), n, m)
  kern <- .fs_kernels(rep(.3, m), n, .001, .001, 996, codes)
  # The pure-R reference loops over every marker; a sentinel keeps this test
  # about the dispatch and its reporting rather than the reference's run time.
  sentinel <- list(llU = numeric(n))
  local_mocked_bindings(
    .fs_pair_matrices = function(kern, idx = NULL) sentinel,
    .package = "sibswift"
  )
  route <- .fs_pair_test_route()
  .fs_fused_scope({
    expect_true(.fs_pair_admitted())
    expect_warning(value <- route$score(kern), "pure-R pair scoring")
    expect_identical(value, sentinel)
    expect_no_warning(route$score(kern))
    expect_identical(route$calls(), 0L)
    status <- .fs_native_public_status(.fs_fused_state$status)
    expect_identical(status$components$pair$dispatch, "R")
    expect_identical(status$components$pair$calls, 0L)
    expect_match(status$components$pair$fallback, "exceeds the native limit")
    expect_true(is.na(status$components$split$fallback))
  })
  expect_identical(.fs_fused_state$fallbacks, list())
})

test_that("an explicit R scope runs pair scoring in R without a fallback warning", {
  kern <- .fs_kernels(
    c(.13, .77, .5), 24L, .001, .001, 996,
    matrix(rep(1:4, length.out = 24L * 3L), 24L, 3L)
  )
  .fs_fused_scope({
    expect_no_warning(value <- .fs_pair_lookup(kern))
    expect_true(.fs_pair_test_exact(.fs_pair_matrices(kern), value))
    expect_identical(.fs_fused_state$fallbacks, list())
  }, backend = "R")
})

test_that("pair lookup remains native under non-default matprod", {
  make <- function(n = 24L) {
    .fs_kernels(c(.13, .77, .5), n, .001, .001, 996,
                matrix(rep(1:4, length.out = n * 3L), n, 3L))
  }
  withr::with_options(list(matprod = "internal"), {
    fs_test_require_reduction()
    fs_test_require_pair()
    .fs_fused_scope({
      expect_true(.fs_pair_admitted())
      kern <- make()
      route <- .fs_pair_test_route()
      value <- route$score(kern)
      expect_true(.fs_pair_test_exact(.fs_pair_matrices(kern), value))
      expect_gt(route$calls(), 0L)
    })
  })
})

test_that("pair lookup is bitwise exact across OpenMP thread counts", {
  fs_test_require_reduction()
  fs_test_require_pair()
  force_native_siblings()
  lanes <- unique(test_lanes(c(1L, 2L, 4L)))
  set.seed(9301)
  .fs_fused_scope({
    for (n in c(1L, 3L, 4L, 5L, 15L, 16L, 17L, 33L)) {
      codes <- matrix(sample.int(4L, n * 11L, replace = TRUE), n, 11L)
      kern <- .fs_kernels(rep(.37, 11L), n, .001, .001, 996, codes)
      reference <- .fs_pair_matrices(kern)
      for (threads in lanes) {
        kern$fs_pair_threads <- threads
        value <- .fs_pair_lookup(kern)
        expect_true(
          .fs_pair_test_exact(reference, value),
          info = paste("threads", threads, "individuals", n)
        )
      }
    }
  })
})

test_that("directed pair scoring and large-marker hit counts are thread invariant", {
  fs_test_require_pair()
  lanes <- unique(test_lanes(c(1L, 2L, 4L)))
  set.seed(9302)
  n <- 7L
  m <- 11L
  codes <- matrix(sample.int(4L, n * m, replace = TRUE), n, m)
  ft <- matrix(stats::runif(16L * m, -12, -.01), 16L, m)
  ht <- matrix(stats::runif(16L * m, -12, -.01), 16L, m)
  ff <- matrix(sample(c(TRUE, FALSE), 16L * m, replace = TRUE), 16L, m)
  hf <- matrix(sample(c(TRUE, FALSE), 16L * m, replace = TRUE), 16L, m)
  lp <- matrix(stats::runif(4L * m, -12, -.01), 4L, m)
  native <- function(threads) {
    .Call("fs_pairs_cpp", codes, ft, ht, ff, hf, lp, FALSE, n, threads, PACKAGE = "sibswift")
  }
  serial <- native(1L)
  for (threads in lanes[-1L]) {
    expect_true(.fs_pair_test_exact(serial, native(threads)))
  }

  m <- 100000L
  codes <- matrix(rep(1:4, length.out = 5L * m), 5L, m)
  ft <- matrix(0, 16L, m)
  ht <- matrix(0, 16L, m)
  ff <- matrix(TRUE, 16L, m)
  hf <- matrix(TRUE, 16L, m)
  lp <- matrix(0, 4L, m)
  for (symmetric in c(TRUE, FALSE)) {
    for (threads in lanes) {
      value <- .Call(
        "fs_pairs_cpp", codes, ft, ht, ff, hf, lp, symmetric, 5L, threads,
        PACKAGE = "sibswift"
      )
      expect_identical(value$floor_hits, c(FS = 2500000L, HS = 2500000L))
    }
  }

  n <- 147L
  codes <- matrix(rep(1:4, length.out = n * m), n, m)
  expect_null(.Call(
    "fs_pairs_cpp", codes, ft, ht, ff, hf, lp, TRUE, n, lanes[length(lanes)],
    PACKAGE = "sibswift"
  ))
})

test_that("multithread pair scoring is safe before forked closure dispatch", {
  skip_if_not(.parallel_can_fork())
  skip_if_not(isTRUE(.fs_pair_info()$openmp), "OpenMP is unavailable")
  fs_test_require_reduction()
  fs_test_require_pair()
  force_native_siblings()
  lanes <- test_lanes(2L, tasks = 11L)
  skip_if(lanes < 2L, "two lanes are unavailable")
  withr::local_options(sibswift.parallel_backend = "fork")
  .fs_fused_scope({
    codes <- matrix(rep(1:4, length.out = 17L * 11L), 17L, 11L)
    kern <- .fs_kernels(rep(.37, 11L), 17L, .001, .001, 996, codes)
    kern$fs_pair_threads <- lanes
    expect_true(.fs_pair_test_exact(.fs_pair_matrices(kern), .fs_pair_lookup(kern)))
    score <- function(q) {
      list(
        q = q, key = as.character(q), dc = if (q %in% c(2L, 7L)) -1 else 0,
        kb = 2L, mg = list(selected = q)
      )
    }
    reference <- .fs_closure_dispatch(1:11, score, 0, 1L)
    expect_identical(.fs_closure_dispatch(1:11, score, 0, lanes), reference)
  })
})

test_that("linked BLAS probe remains a test-only numerical check", {
  a <- matrix(c(1, -2, 3, 4, 0.5, 1.5, -0.5, 2, 3, 1, -1, 0.25), 3L, 4L)
  b <- matrix(c(0.5, -1, 2, 1.5, 0.25, -2, 3, 0.75, 1, -0.5, 2, 0.5), 4L, 3L)
  native <- .Call("fs_pair_blas_probe_cpp", a, b, PACKAGE = "sibswift")
  expect_true(.fs_pair_test_exact(native, a %*% b))
})

test_that("pair status follows symbol availability and build safety", {
  fs_test_require_reduction()
  fs_test_require_pair()
  info <- .fs_pair_info()
  altered <- info
  altered$safe_build <- FALSE
  local_mocked_bindings(.fs_pair_info = function() altered, .package = "sibswift")
  expect_identical(.fs_pair_capability()$reason, "unsafe_native_build")
  local_mocked_bindings(.fs_pair_info = function() NULL, .package = "sibswift")
  expect_identical(.fs_pair_capability()$reason, "native_symbol_unavailable")
})

test_that("native decline stops without a pure-R retry", {
  fs_test_require_reduction()
  fs_test_require_pair()
  force_native_siblings()
  local_mocked_bindings(.fs_pair_admitted = function() TRUE, .package = "sibswift")
  kern <- .fs_kernels(c(.13, .77, .5), 24L, .001, .001, 996,
                      matrix(rep(1:4, length.out = 72L), 24L, 3L))
  .fs_fused_scope({
    env <- new.env(parent = asNamespace("sibswift"))
    calls <- 0L
    env[[".Call"]] <- function(name, ...) {
      if (identical(name, "fs_pairs_cpp")) {
        calls <<- calls + 1L
        return(NULL)
      }
      base::.Call(name, ...)
    }
    score <- .fs_pair_lookup
    environment(score) <- env
    expect_error(score(kern), "No pure-R retry")
    expect_identical(calls, 1L)

    tab <- .fs_pair_tables(kern)
    expect_null(.Call("fs_pairs_cpp", kern$codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp, NA,
                      10000L, 1L, PACKAGE = "sibswift"))
    bad_codes <- kern$codes
    bad_codes[1L] <- 5L
    expect_null(.Call("fs_pairs_cpp", bad_codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp,
                      tab$symmetric, 10000L, 1L, PACKAGE = "sibswift"))
    bad_table <- tab
    bad_table$fs[1L] <- Inf
    expect_null(.Call("fs_pairs_cpp", kern$codes, bad_table$fs, bad_table$hs, bad_table$ff,
                      bad_table$hf, bad_table$lp, bad_table$symmetric, 10000L, 1L,
                      PACKAGE = "sibswift"))
    expect_null(.Call("fs_pairs_cpp", kern$codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp,
                      tab$symmetric, 10000L, 0L, PACKAGE = "sibswift"))
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("pair lookup and public reconstruction follow admission in a base-only process", {
  fs_test_require_reduction()
  fs_test_require_pair()
  directory <- withr::local_tempdir()
  package_path <- test_installed_package_path()
  genotype <- matrix(c(0L, 0L, 2L, 2L, 0L, 0L, 2L, 2L), 4L, 2L,
                     dimnames = list(paste0("O", 1:4), c("SNP1", "SNP2")))
  config_path <- file.path(directory, "config.rds")
  output_path <- file.path(directory, "result.rds")
  log_path <- file.path(directory, "child.log")
  script_path <- file.path(directory, "child.R")
  saveRDS(list(package_path = package_path, library_paths = .libPaths(), genotype = genotype,
               af = c(SNP1 = 0.5, SNP2 = 0.5)), config_path)
  writeLines(c(
    "args <- commandArgs(trailingOnly = TRUE)",
    "config <- readRDS(args[1L])",
    "stopifnot(identical(Sys.getenv('R_DEFAULT_PACKAGES'), 'base'), !'package:utils' %in% search())",
    ".libPaths(unique(c(dirname(config$package_path), config$library_paths)))",
    "library(sibswift, lib.loc = dirname(config$package_path))",
    "ns <- asNamespace('sibswift')",
    "f <- function(name) get(name, ns)",
    "exact <- function(a, z) identical(a, z, num.eq = FALSE, single.NA = FALSE) &&",
    "  identical(serialize(a, NULL, version = 2L), serialize(z, NULL, version = 2L))",
    "original <- f('.fs_pair_lookup')",
    "restore <- function() {",
    "  unlockBinding('.fs_pair_lookup', ns)",
    "  assign('.fs_pair_lookup', original, envir = ns)",
    "}",
    "bind <- function(value) {",
    "  unlockBinding('.fs_pair_lookup', ns)",
    "  assign('.fs_pair_lookup', value, envir = ns)",
    "}",
    "result <- local({",
    "  on.exit(restore(), add = TRUE)",
    "  calls <- 0L",
    "  env <- new.env(parent = ns)",
    "  env[['.Call']] <- function(name, ...) {",
    "    if (identical(name, 'fs_pairs_cpp')) calls <<- calls + 1L",
    "    base::.Call(name, ...)",
    "  }",
    "  observed <- original",
    "  environment(observed) <- env",
    "  bind(observed)",
    "  f('.fs_fused_scope')({",
    "    admitted <- f('.fs_pair_admitted')()",
    "    stopifnot(admitted)",
    "    expected_direct <- 1L",
    "    expected_total <- 2L",
    "    prepared <- f('.fs_prepare')(config$genotype, config$af, list())",
    "    kern <- f('.fs_kernels')(prepared$p, nrow(prepared$codes), prepared$cfg$e,",
    "                             prepared$cfg$delta, prepared$cfg$floor_bits, prepared$codes)",
    "    reference_pair <- f('.fs_pair_matrices')(kern)",
    "    native_pair <- observed(kern)",
    "    stopifnot(calls == expected_direct, exact(reference_pair, native_pair))",
    "    native_public <- reconstruct_sibships(config$genotype, config$af, pairs = 'all', verbose = FALSE)",
    "    stopifnot(calls == expected_total)",
    "    r_lookup <- function(kern, idx = NULL) .fs_pair_matrices(kern, idx)",
    "    environment(r_lookup) <- ns",
    "    bind(r_lookup)",
    "    reference_public <- reconstruct_sibships(config$genotype, config$af, pairs = 'all', verbose = FALSE)",
    "    core <- function(x) x[c('membership', 'fs_groups', 'hs_groups', 'pairs', 'diagnostics')]",
    "    stopifnot(calls == expected_total, exact(core(native_public), core(reference_public)))",
    "  })",
    "  list(default_packages = Sys.getenv('R_DEFAULT_PACKAGES'), utils_attached = 'package:utils' %in% search(),",
    "       admitted = admitted, native_pair_calls = calls, direct_pair_exact = TRUE, public_exact = TRUE,",
    "       scope_clean = is.null(f('.fs_fused_state')$pointer))",
    "})",
    "restore()",
    "saveRDS(result, args[2L])"
  ), script_path)
  status <- withr::with_envvar(c(R_DEFAULT_PACKAGES = "base", OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1"), {
    system2(file.path(R.home("bin"), "Rscript"),
            c("--vanilla", "--default-packages=base", shQuote(script_path),
              shQuote(config_path), shQuote(output_path)), stdout = log_path, stderr = log_path)
  })
  expect_identical(status, 0L, info = paste(readLines(log_path, warn = FALSE), collapse = "\n"))
  if (identical(status, 0L)) {
    result <- readRDS(output_path)
    expect_identical(result$default_packages, "base")
    expect_false(result$utils_attached)
    expect_true(result$admitted)
    expect_identical(result$native_pair_calls, 2L)
    expect_true(result$direct_pair_exact)
    expect_true(result$public_exact)
    expect_true(result$scope_clean)
  }
})
