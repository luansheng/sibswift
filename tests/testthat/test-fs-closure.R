.fs_closure_test_score <- function(q) {
  list(q = q, key = as.character(q), dc = if (q %in% c(2L, 7L)) -1 else 0,
       kb = 2L, mg = list(selected = q))
}

test_that("closure dispatch preserves complete canonical batches and the first tied winner", {
  lanes <- unique(test_lanes(c(1L, 2L, 4L, 8L)))
  dispatched <- integer()
  original <- .parallel_fork
  local_mocked_bindings(.parallel_fork = function(jobs, ...) {
    dispatched <<- c(dispatched, length(jobs))
    original(jobs, ...)
  }, .package = "sibswift")
  answers <- lapply(lanes, function(w) .fs_closure_dispatch(1:11, .fs_closure_test_score, 0, w))
  for (answer in answers) {
    expect_identical(vapply(answer, `[[`, integer(1), "q"), 1:11)
    expect_identical(answer[[2L]]$mg, list(selected = 2L))
    expect_identical(sum(vapply(answer, function(z) !is.null(z$mg), logical(1))), 1L)
    expect_true(identical(answer, answers[[1L]], num.eq = FALSE, single.NA = FALSE))
  }
  if (.parallel_can_fork() && .parallel_backend() %in% c("auto", "fork")) {
    expect_identical(dispatched, lanes[lanes > 1L])
  } else {
    expect_length(dispatched, 0L)
  }
  expect_identical(.fs_closure_dispatch(integer(), .fs_closure_test_score, 0), list())
})

test_that("closure rejects worker failures and incomplete or duplicated batches", {
  for (w in unique(test_lanes(c(1L, 2L, 4L)))) {
    expect_error(.fs_closure_dispatch(1:11, function(q) {
      if (q == 2L) stop("worker error")
      .fs_closure_test_score(q)
    }, 0, w), "C02.*no partial results applied")
  }
  original <- .parallel_map_blocks
  for (mode in c("missing", "duplicate", "malformed")) {
    run <- function() {
      local_mocked_bindings(.parallel_map_blocks = function(...) {
        out <- original(...)
        if (mode == "missing") out[[1L]]$scores[[1L]] <- NULL else if (mode == "duplicate") {
          out[[1L]]$scores[[1L]] <- out[[1L]]$scores[[2L]]
        } else {
          out[[1L]]$scores[[1L]]$q <- NULL
        }
        out
      }, .package = "sibswift")
      expect_error(.fs_closure_dispatch(1:11, .fs_closure_test_score, 0, 2L),
                   "C02.*(incomplete or duplicated|malformed).*no partial results applied")
    }
    run()
  }
})

test_that("closure matches under serial, fork and PSOCK and refuses nested dispatch", {
  testthat::skip_on_cran()
  reference <- .fs_closure_dispatch(1:11, .fs_closure_test_score, 0, 1L)
  lanes <- test_lanes(4L)
  withr::local_options(sibswift.parallel_backend = "serial")
  expect_identical(.fs_closure_dispatch(1:11, .fs_closure_test_score, 0, lanes), reference)
  if (.parallel_can_fork()) {
    withr::local_options(sibswift.parallel_backend = "fork")
    expect_identical(.fs_closure_dispatch(1:11, .fs_closure_test_score, 0, lanes), reference)
  }
  withr::local_options(sibswift.parallel_backend = "psock")
  expect_identical(.fs_closure_dispatch(1:11, .fs_closure_test_score, 0, lanes), reference)
  local_mocked_bindings(.parallel_can_fork = function(...) FALSE, .package = "sibswift")
  withr::local_options(sibswift.parallel_backend = "fork")
  expect_error(
    .fs_closure_dispatch(1:11, .fs_closure_test_score, 0, 4L),
    "not supported on this platform"
  )
  local_mocked_bindings(.parallel_worker_active = function() TRUE, .package = "sibswift")
  expect_error(.fs_closure_dispatch(1:11, .fs_closure_test_score, 0, 2L),
               "inside.*worker")
})

.fs_closure_native_score <- function(q) {
  state <- get(".fs_fused_state", envir = asNamespace("sibswift"))
  list(q = q, key = as.character(q), dc = 0, kb = 2L,
       mg = list(pointer = !is.null(state$pointer)))
}

test_that("PSOCK closure uses multiple workers with their own native pointers", {
  withr::local_options(sibswift.parallel_backend = "psock")
  pids_dir <- tempfile("closure-pids-")
  dir.create(pids_dir)
  withr::defer(unlink(pids_dir, recursive = TRUE))
  worker <- function(q) {
    pid <- as.character(Sys.getpid())
    answer <- .fs_closure_native_score(q)
    writeLines(as.character(answer$mg$pointer), file.path(pids_dir, pid))
    answer
  }
  answers <- .fs_closure_dispatch(1:8, worker, 0, 2L)
  pointer_files <- list.files(pids_dir, full.names = TRUE)
  expect_length(pointer_files, 2L)
  expect_identical(
    unname(vapply(pointer_files, function(path) readLines(path, warn = FALSE), character(1))),
    rep("TRUE", 2L)
  )
  expect_identical(vapply(answers, `[[`, integer(1), "q"), 1:8)
  winners <- Filter(Negate(is.null), lapply(answers, `[[`, "mg"))
  expect_length(winners, 1L)
  expect_true(isTRUE(winners[[1L]]$pointer))
})

test_that("weak joint evidence admits the reference merge without a cross-block edge", {
  set.seed(1)
  p <- stats::runif(16L, .2, .8)
  dad <- stats::rbinom(16L, 2L, p)
  mum <- stats::rbinom(16L, 2L, p)
  codes <- t(vapply(1:8, function(i) {
    1L + stats::rbinom(16L, 1L, dad / 2) + stats::rbinom(16L, 1L, mum / 2)
  }, integer(16L)))
  cfg <- .fs_config(e = .001, delta = .001)
  tab <- .fs_stirling_table(8L, cfg$k_max)
  kern <- .fs_kernels(p, 8L, cfg$e, cfg$delta, cfg$floor_bits, codes)
  pm <- .fs_pair_matrices(kern)
  pool <- .fs_hs_screen(pm, cfg)
  sub <- function(g) pm$llFS[g, g, drop = FALSE] - pm$llHS[g, g, drop = FALSE]
  blocks <- lapply(list(1:4, 5:8), function(g) {
    ll <- .fs_ll_nested(kern, list(.fs_log_a_family(kern, .fs_counts(codes, g))))
    list(members = g, nb = length(g), kb = 1L, ll = ll,
         bits = -ll + .fs_block_bits(tab, length(g), 1L), families = list(g))
  })
  args <- list(blocks, kern, sub, cfg, tab, 8L, .fs_single_ll(kern))
  reference <- do.call(.fs_closure_pass, args)
  for (w in unique(test_lanes(c(1L, 2L, 4L)))) {
    args[[4L]]$closure_policy <- "screened"
    args[[4L]]$closure_workers <- w
    actual <- do.call(.fs_closure_pass, c(args, list(pool = pool)))
    expect_identical(actual$n_screen_edge, 0L)
    expect_identical(actual$n_rescued, 1L)
    expect_identical(actual$n_evaluated, 1L)
    expect_true(identical(actual$applied, reference$applied, num.eq = FALSE, single.NA = FALSE))
    expect_true(identical(actual$curve, reference$curve, num.eq = FALSE, single.NA = FALSE))
    expect_true(identical(actual$blocks, reference$blocks, num.eq = FALSE, single.NA = FALSE))
  }
  expect_equal(unname(reference$applied[[1L]]$delta), -24.442, tolerance = .001)
  expect_error(do.call(.fs_closure_pass, args), "requires the current pair pool")
})

test_that("screened-out pairs are unscored and caches are isolated between calls", {
  cfg <- .fs_config()
  cfg$closure_policy <- "screened"
  cfg$closure_workers <- 2L
  # Opposite homozygotes provide a non-improving pair with no retained edge.
  codes <- matrix(rep(c(1L, 1L, 3L, 3L), 30L), 4L)
  tab <- .fs_stirling_table(4L, cfg$k_max)
  kern <- .fs_kernels(rep(.5, 30L), 4L, cfg$e, cfg$delta, cfg$floor_bits, codes)
  pm <- .fs_pair_matrices(kern)
  pool <- .fs_hs_screen(pm, cfg)
  sub <- function(g) pm$llFS[g, g, drop = FALSE] - pm$llHS[g, g, drop = FALSE]
  blocks <- lapply(list(1:2, 3:4), function(g) .fs_refine(kern, g, sub(g), cfg, tab))
  args <- list(blocks, kern, sub, cfg, tab, 4L, .fs_single_ll(kern), pool = pool)
  first <- do.call(.fs_closure_pass, args)
  expect_identical(first$n_evaluated, 0L)
  expect_identical(first$n_screened_out, 1L)
  expect_true(all(is.na(first$log$delta_dl)))
  expect_true(all(is.na(first$log$kb_union)))
  expect_identical(first$log$decision, "screened_out")
  expect_identical(first$log$reason, "NO_SCREEN_EDGE_OR_CHEAP_JOINT_GAIN")
  expect_identical(first$stop_reason, "no_admitted_pairs")
  expect_true(identical(do.call(.fs_closure_pass, args), first, num.eq = FALSE, single.NA = FALSE))
  args$cap <- 0L
  empty <- do.call(.fs_closure_pass, args)
  expect_identical(names(empty$log), names(first$log))
  expect_identical(empty$iterations, 0L)
})

test_that("screened closure retains canonical ties across merges and worker counts", {
  testthat::skip_on_cran()
  cfg <- .fs_config()
  cfg$closure_policy <- "screened"
  codes <- matrix(1L, 12L, 16L)
  tab <- .fs_stirling_table(12L, cfg$k_max)
  kern <- .fs_kernels(rep(.5, 16L), 12L, cfg$e, cfg$delta, cfg$floor_bits, codes)
  pm <- .fs_pair_matrices(kern)
  pool <- .fs_hs_screen(pm, cfg)
  sub <- function(g) pm$llFS[g, g, drop = FALSE] - pm$llHS[g, g, drop = FALSE]
  blocks <- lapply(list(1:3, 4:6, 7:9, 10:12), function(g) .fs_refine(kern, g, sub(g), cfg, tab))
  answers <- lapply(unique(test_lanes(c(1L, 2L, 4L))), function(w) {
    cfg$closure_workers <- w
    .fs_closure_pass(blocks, kern, sub, cfg, tab, 12L, .fs_single_ll(kern), pool = pool, save_every = 5L)
  })
  expect_identical(answers[[1L]]$applied[[1L]]$members_i, 1:3)
  expect_identical(answers[[1L]]$applied[[1L]]$members_j, 4:6)
  for (answer in answers) expect_true(identical(answer, answers[[1L]], num.eq = FALSE, single.NA = FALSE))
  cfg$closure_workers <- test_lanes(3L)
  three <- .fs_closure_pass(
    blocks, kern, sub, cfg, tab, 12L, .fs_single_ll(kern), pool = pool
  )
  expect_true(identical(three, answers[[1L]], num.eq = FALSE, single.NA = FALSE))
})

test_that("closure terms bypass long keys and retain short and boundary hits", {
  codes <- matrix(rep(1:3, length.out = 5000L), 5000L, 1L)
  cfg <- .fs_config()
  kern <- .fs_kernels(0.5, 5000L, cfg$e, cfg$delta, cfg$floor_bits, codes)
  original_counts <- .fs_counts
  original_nested <- .fs_ll_nested
  calls <- 0L
  local_mocked_bindings(
    .fs_counts = function(...) {
      calls <<- calls + 1L
      original_counts(...)
    },
    .fs_log2_stirling = function(...) 0,
    .fs_block_bits = function(...) 0,
    .package = "sibswift"
  )
  make_blocks <- function(first, second) {
    lapply(list(first, second), function(g) {
      list(members = g, nb = length(g), kb = 1L, bits = 0, families = list(g))
    })
  }
  terms <- function(block) {
    list(
      cnt = original_counts(kern$codes, block$members),
      logA = lapply(block$families, function(g) .fs_log_a_family(kern, original_counts(kern$codes, g)))
    )
  }
  reference <- function(blocks) {
    tx <- terms(blocks[[1L]])
    ty <- terms(blocks[[2L]])
    ll_fs <- original_nested(kern, list(.fs_log_a_family(kern, tx$cnt + ty$cnt)))
    ll_intact <- original_nested(kern, c(tx$logA, ty$logA))
    fs <- -ll_fs
    intact <- -ll_intact
    edge <- FALSE
    rescued <- (!is.na(fs) & fs < 0) | (!is.na(intact) & intact < 0)
    list(admitted = edge | rescued, edge = edge, rescued = rescued,
         delta_all_fs = fs, delta_intact = intact, delta_split_merge = -ll_fs,
         tested = 1L, terms = list(tx, ty))
  }
  run <- function(blocks, cache) {
    .fs_closure_screen(blocks, list(i = 1L, j = 2L), kern, NULL, 5000L, 2L, 1L, 2L, cache)
  }
  exact <- function(a, z) identical(a, z, num.eq = FALSE, single.NA = FALSE)

  blocks <- make_blocks(1:2500, 2501:5000)
  expected <- reference(blocks)
  expect_false(exact(expected$terms[[1L]]$cnt, expected$terms[[2L]]$cnt))
  cache <- new.env(hash = TRUE, parent = emptyenv())
  calls <- 0L
  first <- run(blocks, cache)
  expect_true(exact(first, expected[names(first)]))
  expect_identical(calls, 4L)
  second <- run(blocks, cache)
  expect_true(exact(second, first))
  expect_identical(calls, 8L)
  expect_length(ls(cache), 0L)
  lockEnvironment(cache, bindings = TRUE)
  expect_true(exact(run(blocks, cache), first))
  expect_identical(calls, 12L)
  expect_length(ls(cache), 0L)

  exact_key <- setdiff(1:2500, c(1L, 1000:1277))
  over_key <- setdiff(1:2500, c(1L, 100L, 1000:1276))
  blocks <- make_blocks(exact_key, 2501:2502)
  expected <- reference(blocks)
  cache <- new.env(hash = TRUE, parent = emptyenv())
  calls <- 0L
  first <- run(blocks, cache)
  expect_true(exact(first, expected[names(first)]))
  expect_identical(calls, 4L)
  expect_true(exists(paste(exact_key, collapse = ","), cache, inherits = FALSE))
  expect_identical(run(blocks, cache), first)
  expect_identical(calls, 4L)
  lockEnvironment(cache, bindings = TRUE)
  expect_identical(run(blocks, cache), first)
  expect_identical(calls, 4L)

  blocks <- make_blocks(over_key, 2501:2502)
  expected <- reference(blocks)
  long <- run(blocks, cache)
  expect_true(exact(long, expected[names(long)]))
  expect_identical(calls, 6L)
  expect_identical(run(blocks, cache), long)
  expect_identical(calls, 8L)
  expect_false(paste(over_key, collapse = ",") %in% ls(cache))
  expect_length(ls(cache), 2L)
})
