.fs_memo_fixture <- function() {
  codes <- matrix(rep(1:4, 24L), 8L)
  cfg <- .fs_config()
  kern <- .fs_kernels(seq(.2, .8, length.out = 12L), 8L, .001, .001, 996, codes)
  tab <- .fs_stirling_table(8L, cfg$k_max)
  pm <- .fs_pair_matrices(kern)
  sub <- function(g) pm$llFS[g, g, drop = FALSE] - pm$llHS[g, g, drop = FALSE]
  list(kern = kern, cfg = cfg, tab = tab, sub = sub)
}

.fs_memo_state <- function(memo) get("state", environment(memo$run))

test_that("refinement memo preserves exact ordered inputs and immutable returned values", {
  x <- .fs_memo_fixture()
  memo <- .fs_refinement_memo(x$kern, x$cfg, x$tab, x$sub)
  on.exit(memo$clear(), add = TRUE)
  original <- .fs_refine
  calls <- 0L
  local_mocked_bindings(
    .fs_refine = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "sibswift"
  )
  run <- function(g = 1:8) memo$run(x$kern, g, x$sub(g), x$cfg, x$tab, x$sub)
  a <- run()
  expect_identical(run(), a)
  expect_identical(calls, 1L)
  changed <- run()
  changed$members[1L] <- -99L
  expect_identical(run(), a)
  expect_identical(calls, 1L)
  run(8:1)
  run(as.double(1:8))
  run(stats::setNames(1:8, paste0("member", 1:8)))
  expect_identical(.fs_memo_state(memo)$entries, 4L)
  expect_identical(calls, 4L)
  memo$clear()
  expect_null(.fs_memo_state(memo)$bound)
  expect_identical(.fs_memo_state(memo)$entries, 0L)
  expect_length(ls(.fs_memo_state(memo)$store), 0L)
  fresh <- .fs_refinement_memo(x$kern, x$cfg, x$tab, x$sub)
  on.exit(fresh$clear(), add = TRUE)
  expect_identical(fresh$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub), a)
  expect_identical(calls, 5L)
})

test_that("changed input and numerical context bypass refinement reuse exactly", {
  x <- .fs_memo_fixture()
  memo <- .fs_refinement_memo(x$kern, x$cfg, x$tab, x$sub)
  on.exit(memo$clear(), add = TRUE)
  original <- .fs_refine
  calls <- 0L
  local_mocked_bindings(
    .fs_refine = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "sibswift"
  )
  run <- function(k = x$kern, s = x$sub(1:8), c = x$cfg, t = x$tab, supplier = x$sub) {
    actual <- memo$run(k, 1:8, s, c, t, supplier)
    expect_true(identical(actual, original(k, 1:8, s, c, t), num.eq = FALSE, single.NA = FALSE))
    actual
  }
  baseline <- run()
  s <- x$sub(1:8)
  s[1L, 2L] <- s[1L, 2L] + 1
  run(s = s)
  cfg <- x$cfg
  cfg$refine_candidates <- cfg$refine_candidates + 1L
  run(c = cfg)
  kern <- x$kern
  kern$lh[1L, 1L] <- kern$lh[1L, 1L] + .01
  run(k = kern)
  tab <- x$tab
  tab[4L, 2L] <- tab[4L, 2L] + .01
  run(t = tab)
  run(supplier = function(g) x$sub(g))
  withr::with_options(list(matprod = "internal"), run())
  expect_identical(calls, 7L)
  expect_identical(run(), baseline)
  expect_identical(calls, 7L)
  expect_identical(.fs_memo_state(memo)$entries, 1L)
})

test_that("payload and entry limits recompute without eviction or incorrect reuse", {
  x <- .fs_memo_fixture()
  original <- .fs_refine
  calls <- 0L
  local_mocked_bindings(
    .fs_refine = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "sibswift"
  )
  tiny <- .fs_refinement_memo(x$kern, x$cfg, x$tab, x$sub, cap_bytes = 1)
  a <- tiny$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub)
  expect_identical(tiny$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub), a)
  expect_identical(calls, 2L)
  expect_identical(.fs_memo_state(tiny)$entries, 0L)
  tiny$clear()
  one <- .fs_refinement_memo(x$kern, x$cfg, x$tab, x$sub, cap_entries = 1L)
  on.exit(one$clear(), add = TRUE)
  one$run(x$kern, 1:4, x$sub(1:4), x$cfg, x$tab, x$sub)
  one$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub)
  one$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub)
  expect_identical(.fs_memo_state(one)$entries, 1L)
  expect_identical(calls, 5L)
  one$run(x$kern, 1:4, x$sub(1:4), x$cfg, x$tab, x$sub)
  expect_identical(calls, 5L)
})

test_that("closure freezes refinement reuse and misses never write", {
  x <- .fs_memo_fixture()
  memo <- .fs_refinement_memo(x$kern, x$cfg, x$tab, x$sub)
  on.exit(memo$clear(), add = TRUE)
  original <- .fs_refine
  calls <- 0L
  local_mocked_bindings(
    .fs_refine = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "sibswift"
  )
  a <- memo$run(x$kern, 1:4, x$sub(1:4), x$cfg, x$tab, x$sub)
  memo$freeze(x$kern, x$cfg, x$tab, x$sub)
  expect_identical(.fs_memo_state(memo)$mode, "closure_readonly")
  before <- serialize(as.list(.fs_memo_state(memo)$store), NULL)
  expect_identical(memo$run(x$kern, 1:4, x$sub(1:4), x$cfg, x$tab, x$sub), a)
  expect_identical(calls, 1L)
  memo$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub)
  memo$run(x$kern, 1:8, x$sub(1:8), x$cfg, x$tab, x$sub)
  expect_identical(calls, 3L)
  expect_identical(serialize(as.list(.fs_memo_state(memo)$store), NULL), before)
  expect_identical(.fs_memo_state(memo)$entries, 1L)
  bad <- x$cfg
  bad$exact_max <- 0L
  memo$freeze(x$kern, bad, x$tab, x$sub)
  expect_identical(.fs_memo_state(memo)$mode, "off")
  memo$run(x$kern, 1:4, x$sub(1:4), x$cfg, x$tab, x$sub)
  expect_identical(calls, 4L)
})

test_that("oversized member keys use ordinary refinement without disturbing the memo or scope", {
  original <- .fs_refine
  calls <- 0L
  local_mocked_bindings(
    .fs_refine = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "sibswift"
  )
  .fs_fused_scope({
    codes <- matrix(rep(1:3, length.out = 1300L), 1300L, 1L)
    cfg <- .fs_config()
    kern <- .fs_kernels(.5, 1300L, .001, .001, 996, codes)
    tab <- .fs_stirling_table(1300L, 1300L)
    # No proposed pairs keeps the actual reference callback linear in member count.
    sub <- function(g) matrix(numeric(), 0L, 0L)
    memo <- .fs_refinement_memo(kern, cfg, tab, sub)
    on.exit(memo$clear(), add = TRUE)
    run <- function(g) memo$run(kern, g, sub(g), cfg, tab, sub)
    cached <- run(1:2)
    state <- .fs_memo_state(memo)
    before <- serialize(as.list(state$store), NULL, version = 2L)
    payload <- state$payload
    pointer <- .fs_fused_state$pointer
    members <- seq_len(1300L)
    expect_identical(length(serialize(members, NULL, version = 2L)) * 2L, 10444L)
    named <- stats::setNames(1:2, c(paste(rep("x", 6000L), collapse = ""), "second"))
    for (g in list(members, as.double(members), named)) {
      expect_gt(length(serialize(g, NULL, version = 2L)), 5000L)
      expected <- original(kern, g, sub(g), cfg, tab)
      prior <- calls
      expect_true(identical(run(g), expected, num.eq = FALSE, single.NA = FALSE))
      expect_identical(calls, prior + 1L)
      expect_identical(state$entries, 1L)
      expect_identical(state$payload, payload)
      expect_identical(serialize(as.list(state$store), NULL, version = 2L), before)
      expect_identical(.fs_fused_state$pointer, pointer)
    }
    prior <- calls
    expect_identical(run(1:2), cached)
    expect_identical(calls, prior)
    memo$freeze(kern, cfg, tab, sub)
    expect_identical(run(members), original(kern, members, sub(members), cfg, tab))
    expect_identical(serialize(as.list(state$store), NULL, version = 2L), before)
    memo$clear()
    expect_null(state$bound)
    expect_identical(state$entries, 0L)
  })
  expect_null(.fs_fused_state$pointer)
})
