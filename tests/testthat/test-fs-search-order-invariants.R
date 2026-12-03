# FINAL-003: focused regressions for the refactored FS search control flow.
# These tests pin candidate enumeration, the first accepted tied move, pool
# exhaustion and evaluation budgets.  Serial/parallel closure and coordinate
# equivalence remain pinned by test-fs-closure.R and
# test-fs-coordinate-prefetch.R; missing/fixed markers by
# test-fs-stage1-index.R and test-fs-coordinate-prefetch.R.

.fs_order_fixture <- function() {
  set.seed(3301)
  n <- 4L
  m <- 12L
  g <- matrix(
    sample(0:2, n * m, replace = TRUE), n, m,
    dimnames = list(sprintf("I%d", seq_len(n)), sprintf("M%02d", seq_len(m)))
  )
  p <- stats::setNames(rep(0.5, m), colnames(g))
  prep <- .fs_prepare(g, p, list())
  cfg <- prep$cfg
  cfg$block_eval_budget <- 1L
  tab <- .fs_stirling_table(n, cfg$k_max)
  kern <- .fs_kernels(prep$p, n, cfg$e, cfg$delta, cfg$floor_bits, prep$codes)
  list(cfg = cfg, tab = tab, kern = kern, n = n)
}

test_that("stage-1 accepts the first eligible edge under an exact tied merge", {
  fx <- .fs_order_fixture()
  run <- function(pool, cfg = fx$cfg) {
    testthat::with_mocked_bindings(
      .fs_stage1(fx$kern, pool, cfg, fx$tab, fx$n),
      .fs_ll_hs = function(...) -100,
      .package = test_pkg_name()
    )
  }
  first <- run(list(i = c(2L, 1L, 3L), j = c(1L, 4L, 4L)))
  expect_identical(first$groups, list(c(1L, 2L), 3L, 4L))
  expect_identical(first$K, 3L)
  expect_identical(first$curve_K, c(4L, 3L))
  expect_identical(first$rounds, 1L)
  expect_identical(first$evals, 1L)
  expect_identical(first$stop_reason, "budget")

  second <- run(list(i = c(3L, 1L, 2L), j = c(4L, 3L, 1L)))
  expect_identical(second$groups, list(1L, 2L, c(3L, 4L)))
  expect_identical(second$K, 3L)
  expect_identical(second$evals, 1L)
})

test_that("stage-1 preserves empty-pool and zero-budget exits", {
  fx <- .fs_order_fixture()
  cfg0 <- fx$cfg
  cfg0$block_eval_budget <- 0L
  run <- function(pool, cfg) {
    testthat::with_mocked_bindings(
      .fs_stage1(fx$kern, pool, cfg, fx$tab, fx$n),
      .fs_ll_hs = function(...) -100,
      .package = test_pkg_name()
    )
  }
  budget <- run(list(i = c(2L, 1L, 3L), j = c(1L, 4L, 4L)), cfg0)
  expect_identical(budget$groups, as.list(seq_len(fx$n)))
  expect_identical(budget$K, fx$n)
  expect_identical(budget$rounds, 0L)
  expect_identical(budget$evals, 0L)
  expect_identical(budget$stop_reason, "budget")

  empty <- run(list(i = integer(), j = integer()), fx$cfg)
  expect_identical(empty$groups, as.list(seq_len(fx$n)))
  expect_identical(empty$K, fx$n)
  expect_identical(empty$rounds, 0L)
  expect_identical(empty$evals, 0L)
  expect_identical(empty$stop_reason, "pool_exhausted")
})

test_that("refine candidate enumeration skips same-family and duplicate pairs in order", {
  fam <- list(1L, 2L, 3L, 4L)
  ut <- rbind(
    c(1L, 2L), c(1L, 3L), c(4L, 4L), c(2L, 3L),
    c(1L, 2L), c(1L, 4L)
  )
  expect_identical(
    .fs_refine_candidates(fam, ut, 4L, 10L),
    list(c(1L, 2L), c(1L, 3L), c(2L, 3L), c(1L, 4L))
  )
  expect_identical(
    .fs_refine_candidates(fam, ut, 4L, 2L),
    list(c(1L, 2L), c(1L, 3L))
  )

  fam <- c(list(c(1L, 2L)), as.list(3:20))
  ut <- rbind(
    matrix(c(1L, 2L), 299L, 2L, byrow = TRUE),
    c(1L, 3L), c(2L, 3L), c(1L, 4L), c(1L, 2L)
  )
  expected <- list(c(1L, 2L), c(1L, 3L))
  expect_identical(.fs_refine_candidates(fam, ut, 20L, 2L), expected)
  expect_identical(.fs_refine_candidates(fam, ut, 20L, 2L, start = 300L), expected)
})

test_that("closure and relocation tie breaking keeps the first eligible candidate", {
  closure <- .fs_closure_choose(c(-1, -1, 0))
  expect_identical(closure$qbest, 1L)
  expect_identical(closure$acc, 1L)
  expect_identical(closure$best, -1)

  lg <- data.frame(
    delta_dl = c(-1, -1, 0), iteration = 1L,
    source_iter_pos = 1:3, target_iter_pos = 4:6,
    atom_index = 1L, hs_pairs_delta = 1L, decision = "refuse",
    reason = "DL_NOT_LOWER", stringsAsFactors = FALSE
  )
  reloc <- .fs_reloc_choose(lg)
  expect_identical(reloc$acc_q, 1L)
  expect_identical(reloc$best, -1)
  expect_identical(reloc$lg$decision, c("accept", "refuse", "refuse"))
  expect_identical(reloc$lg$reason[1L], "IMPROVING_RELOCATION_APPLIED")
})

test_that("capped screen restores the base candidate order and partition", {
  set.seed(3)
  n <- 6L
  m <- 80L
  af <- stats::runif(m, .25, .75)
  sire <- stats::rbinom(m, 2L, af)
  dam <- stats::rbinom(m, 2L, af)
  child <- function() {
    t(vapply(seq_len(3L), function(i) {
      stats::rbinom(m, 1L, sire / 2) + stats::rbinom(m, 1L, dam / 2)
    }, numeric(m)))
  }
  sire2 <- stats::rbinom(m, 2L, af)
  dam2 <- stats::rbinom(m, 2L, af)
  child2 <- function() {
    t(vapply(seq_len(3L), function(i) {
      stats::rbinom(m, 1L, sire2 / 2) + stats::rbinom(m, 1L, dam2 / 2)
    }, numeric(m)))
  }
  g <- rbind(child(), child2())
  rownames(g) <- sprintf("I%d", seq_len(n))
  colnames(g) <- sprintf("M%02d", seq_len(m))
  prep <- .fs_prepare(g, stats::setNames(af, colnames(g)), list())
  cfg <- prep$cfg
  cfg$pool_cap <- 3L
  cfg$block_eval_budget <- 1L
  cfg$candidates_per_sweep <- 1L
  kern <- .fs_kernels(prep$p, n, cfg$e, cfg$delta,
                      cfg$floor_bits, prep$codes)
  kern$max_individuals <- cfg$max_individuals
  tab <- .fs_stirling_table(n, cfg$k_max)
  pool <- .fs_hs_screen(.fs_pair_lookup(kern), cfg)
  expect_identical(paste(pool$i, pool$j, sep = "-"),
                   c("1-2", "4-6", "5-6"))
  expect_identical(pool$capped, TRUE)
  fit <- .fs_stage1(kern, pool, cfg, tab, n)
  expect_identical(fit$groups, list(c(1L, 2L), 3L, 4L, 5L, 6L))

  cfg_default <- cfg
  cfg_default$block_eval_budget <- 15000L
  cfg_default$candidates_per_sweep <- 20L
  pool_default <- .fs_hs_screen(.fs_pair_lookup(kern), cfg_default)
  fit_default <- .fs_stage1(kern, pool_default, cfg_default, tab, n)
  expect_identical(fit_default$groups,
                   list(c(1L, 2L), 3L, c(4L, 5L, 6L)))
})
