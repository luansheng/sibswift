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

test_that("guarded pair lookup preserves directed edge rows and complete matrices", {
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
    native_increment <- if (.fs_pair_admitted()) 1L else 0L
    for (n in sizes) {
      kern <- make(n)
      reference <- .fs_pair_matrices(kern)
      prior_calls <- route$calls()
      value <- route$score(kern)
      expect_true(.fs_pair_test_exact(reference, value), info = paste("whole pair matrix", n))
      expect_identical(route$calls(), prior_calls + native_increment)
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

test_that("pair lookup uses the genuine R reference outside the admitted envelope", {
  make <- function(n = 24L) {
    .fs_kernels(c(.13, .77, .5), n, .001, .001, 996, matrix(rep(1:4, length.out = n * 3L), n, 3L))
  }
  expect_reference <- function(kern, idx = NULL) {
    route <- .fs_pair_test_route()
    value <- route$score(kern, idx)
    expect_true(.fs_pair_test_exact(.fs_pair_matrices(kern, idx), value))
    expect_identical(route$calls(), 0L)
  }
  kern <- make()
  force_native_siblings()
  .fs_fused_scope({
    expect_reference(kern, c(24L, 2L, 1L))
    grid <- kern
    grid$floor_bits <- Inf
    expect_reference(grid)
    expect_reference(.fs_kernels(kern$p, kern$n, .002, .001, 996, kern$codes))
    withr::local_options(matprod = "internal")
    expect_reference(kern)
  })
  expect_reference(kern)
  oversized <- make(1025L)
  oversized$max_individuals <- 1024L
  .fs_fused_scope(expect_reference(oversized))
  expect_null(.fs_fused_state$pointer)
})

test_that("pair admission reports capability, probe and BLAS identity failures", {
  info <- .fs_pair_info()
  skip_if(is.null(info), "Native pair information is unavailable")
  actual_backend <- .fs_pair_backend()
  skip_if(is.null(actual_backend), "Native pair backend information is unavailable")
  good <- actual_backend
  good$same_library <- TRUE
  good$threads <- 1L
  good$parallel <- 1L

  altered <- info
  altered$safe_build <- FALSE
  local_mocked_bindings(.fs_pair_info = function() altered, .package = "sibswift")
  expect_identical(.fs_pair_capability()$reason, "unsafe_native_build")

  local_mocked_bindings(.fs_pair_info = function() info, .package = "sibswift")
  bad <- good
  bad$same_library <- FALSE
  bad$wrapper_library <- FALSE
  local_mocked_bindings(.fs_pair_backend = function() bad, .package = "sibswift")
  expect_identical(.fs_pair_capability()$reason, "dgemm_library_mismatch")

  bad <- good
  bad$md5[1L] <- strrep("0", 32L)
  local_mocked_bindings(.fs_pair_backend = function() bad, .package = "sibswift")
  status <- .fs_pair_capability()
  expect_true(status$eligible)
  expect_false(status$certified)

  bad <- good
  bad$threads <- 2L
  local_mocked_bindings(.fs_pair_backend = function() bad, .package = "sibswift")
  expect_identical(.fs_pair_capability()$reason, "pair_backend_not_single_threaded")

  local_mocked_bindings(.fs_pair_backend = function() good, .package = "sibswift")
  probe <- .fs_pair_probe()
  skip_if_not(isTRUE(probe$eligible), "Native pair numerical probe is not available")
  local_mocked_bindings(.fs_pair_probe = function() {
    list(eligible = FALSE, reason = "pair_numeric_probe_mismatch", details = "test")
  }, .package = "sibswift")
  expect_identical(.fs_pair_capability()$reason, "pair_numeric_probe_mismatch")
})

test_that("a verified forwarding BLAS wrapper is admitted, not a mixed backend", {
  backend <- .fs_pair_backend()
  skip_if(is.null(backend), "Native pair backend information is unavailable")
  skip_if_not(isTRUE(backend$wrapper_library), "No forwarding BLAS wrapper on this host")
  wrapper <- backend
  wrapper$same_library <- FALSE
  wrapper$threads <- 1L
  wrapper$parallel <- 1L
  local_mocked_bindings(.fs_pair_backend = function() wrapper, .package = "sibswift")
  status <- .fs_pair_capability()
  expect_true(status$eligible)
  expect_true(status$certified)
  expect_false(status$backend$same_library)
  expect_true(status$backend$wrapper_library)
})

test_that("native decline stops without a pure-R retry", {
  skip_if_not(isTRUE(.fs_pair_probe()$eligible), "Native pair scorer is not admitted")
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

    tab <- .fs_pair_prepare(kern, .fs_pair_layout(kern$n))
    expect_null(.Call("fs_pairs_cpp", kern$codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp, NA,
                      9999L, PACKAGE = "sibswift"))
    bad_codes <- kern$codes
    bad_codes[1L] <- 5L
    expect_null(.Call("fs_pairs_cpp", bad_codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp,
                      tab$symmetric, 9999L, PACKAGE = "sibswift"))
    bad_table <- tab
    bad_table$fs[1L] <- Inf
    expect_null(.Call("fs_pairs_cpp", kern$codes, bad_table$fs, bad_table$hs, bad_table$ff,
                      bad_table$hf, bad_table$lp, bad_table$symmetric, 9999L,
                      PACKAGE = "sibswift"))
  })
  expect_null(.fs_fused_state$pointer)
})

test_that("pair lookup and public reconstruction follow admission in a base-only process", {
  directory <- withr::local_tempdir()
  package_path <- normalizePath(getNamespaceInfo(asNamespace("sibswift"), "path"), winslash = "/")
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
    "    expected_direct <- if (admitted) 1L else 0L",
    "    expected_total <- if (admitted) 2L else 0L",
    "    prepared <- f('.fs_prepare')(config$genotype, config$af, list())",
    "    kern <- f('.fs_kernels')(prepared$p, nrow(prepared$codes), prepared$cfg$e,",
    "                             prepared$cfg$delta, prepared$cfg$floor_bits, prepared$codes)",
    "    reference_pair <- f('.fs_pair_matrices')(kern)",
    "    native_pair <- observed(kern)",
    "    stopifnot(calls == expected_direct, exact(reference_pair, native_pair))",
    "    native_public <- sibswift_reconstruct_sibs(config$genotype, config$af, pairs = 'all', verbose = FALSE)",
    "    stopifnot(calls == expected_total)",
    "    r_lookup <- function(kern, idx = NULL) .fs_pair_matrices(kern, idx)",
    "    environment(r_lookup) <- ns",
    "    bind(r_lookup)",
    "    reference_public <- sibswift_reconstruct_sibs(config$genotype, config$af, pairs = 'all', verbose = FALSE)",
    "    stopifnot(calls == expected_total, exact(native_public, reference_public))",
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
    expect_identical(result$native_pair_calls, if (result$admitted) 2L else 0L)
    expect_true(result$direct_pair_exact)
    expect_true(result$public_exact)
    expect_true(result$scope_clean)
  }
})

test_that("pair admission rejects native NULL fixtures instead of failing open", {
  skip_if(is.null(.fs_pair_info()), "Native pair information is unavailable")
  normal <- .fs_pair_probe()
  skip_if_not(isTRUE(normal$eligible), "Native pair numerical probe is unavailable")
  expect_identical(normal$reason, "pair_numeric_probe_ok")

  real_native <- .fs_pair_probe_native
  local_mocked_bindings(
    .fs_pair_probe_native = function(kern) NULL,
    .package = "sibswift"
  )
  all_null <- .fs_pair_probe()
  expect_false(all_null$eligible)
  expect_identical(all_null$reason, "pair_native_null")
  expect_true(all(grepl("=native_null", all_null$details)))

  local_mocked_bindings(
    .fs_pair_probe_native = function(kern) {
      if (identical(kern$n, 2L)) NULL else real_native(kern)
    },
    .package = "sibswift"
  )
  one_null <- .fs_pair_probe()
  expect_false(one_null$eligible)
  expect_identical(one_null$reason, "pair_native_null")
  expect_true(any(grepl("boundary_n2=native_null", one_null$details)))
  expect_true(any(grepl("base=ok", one_null$details)))
})

test_that("pair probe preserves the caller RNG, including absent seed and errors", {
  set.seed(42)
  seed <- .Random.seed
  expected <- stats::runif(3L)
  set.seed(42)
  invisible(.fs_pair_probe())
  expect_identical(.Random.seed, seed)
  expect_identical(stats::runif(3L), expected)
  set.seed(42)
  invisible(.fs_pair_probe())
  invisible(.fs_pair_probe())
  expect_identical(.Random.seed, seed)

  rng_name <- ".Random.seed"
  had_seed <- exists(rng_name, envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(rng_name, envir = .GlobalEnv, inherits = FALSE)
    rm(list = rng_name, envir = .GlobalEnv)
  }
  invisible(.fs_pair_probe())
  expect_false(exists(rng_name, envir = .GlobalEnv, inherits = FALSE))
  if (had_seed) {
    assign(rng_name, old_seed, envir = .GlobalEnv)
  }

  set.seed(42)
  seed <- .Random.seed
  local_mocked_bindings(
    .fs_pair_probe_impl = function() stop("pair probe error"),
    .package = "sibswift"
  )
  expect_error(.fs_pair_probe(), "pair probe error")
  expect_identical(.Random.seed, seed)

  set.seed(42)
  seed <- .Random.seed
  local_mocked_bindings(
    .fs_pair_probe_impl = function() {
      stop(structure(list(message = "pair probe interrupt"),
                     class = c("interrupt", "condition")))
    },
    .package = "sibswift"
  )
  interrupted <- tryCatch(.fs_pair_probe(), interrupt = function(e) TRUE)
  expect_true(interrupted)
  expect_identical(.Random.seed, seed)
})
