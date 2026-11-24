# FS-057: screened candidate retention diagnostics.

.fs_screen_expected_ord2 <- function(pm, cfg, keys) {
  screen <- .fs_screen_edges(pm, cfg)
  ut <- screen$edges
  ll_u2 <- unname(pm$llU[ut[, 1L]] + pm$llU[ut[, 2L]])
  pe <- pm$llHS[ut] - ll_u2
  ord <- order(-pe, ut[, 1L], ut[, 2L])
  ut <- ut[ord, , drop = FALSE]
  ll_u2 <- ll_u2[ord]
  ord2 <- order(-pmax(pm$llFS[ut], pm$llHS[ut]) + ll_u2,
                ut[, 1L], ut[, 2L])
  ordered <- ut[ord2, , drop = FALSE]
  ordered[paste(ordered[, 1L], ordered[, 2L]) %in% keys, , drop = FALSE]
}

test_that("capped retention returns the established ord2 order", {
  n <- 100L
  pm <- list(
    llU = rep(0, n),
    llFS = matrix(50, n, n),
    llHS = matrix(0, n, n)
  )
  diag(pm$llFS) <- 0
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "screened"
  cfg$pool_cap <- 10L
  cfg$screen_fs_per_individual <- 3L
  cfg$screen_hs_per_individual <- 2L
  pool <- .fs_hs_screen(pm, cfg)
  expected <- .fs_screen_expected_ord2(
    pm, cfg, paste(pool$i, pool$j)
  )
  expect_identical(paste(pool$i, pool$j), paste(expected[, 1L], expected[, 2L]))
  expect_identical(pool$n_pairs_screened, nrow(expected))
})

test_that("per-individual additions also use the ord2 order", {
  set.seed(1)
  n <- 20L
  ll_u <- stats::runif(n)
  ll_fs <- matrix(0, n, n)
  ll_hs <- matrix(0, n, n)
  for (i in seq_len(n - 1L)) {
    for (j in seq.int(i + 1L, n)) {
      ll_fs[i, j] <- ll_fs[j, i] <- stats::runif(1L, 0, 30)
      ll_hs[i, j] <- ll_hs[j, i] <- stats::runif(1L, 0, 30)
    }
  }
  pm <- list(llU = ll_u, llFS = ll_fs, llHS = ll_hs)
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "screened"
  cfg$pool_cap <- 5L
  cfg$screen_fs_per_individual <- 1L
  cfg$screen_hs_per_individual <- 1L
  pool <- .fs_hs_screen(pm, cfg)
  expect_true(pool$capped)
  expect_gt(pool$n_per_individual_added, 0L)
  expected <- .fs_screen_expected_ord2(
    pm, cfg, paste(pool$i, pool$j)
  )
  expect_identical(
    paste(pool$i, pool$j),
    paste(expected[, 1L], expected[, 2L])
  )

  screen <- .fs_screen_edges(pm, cfg)
  ut <- screen$edges
  ll_u2 <- unname(pm$llU[ut[, 1L]] + pm$llU[ut[, 2L]])
  pe <- pm$llHS[ut] - ll_u2
  ord <- order(-pe, ut[, 1L], ut[, 2L])
  pre <- ut[ord, , drop = FALSE]
  pre_keys <- paste(pre[, 1L], pre[, 2L])
  pre_retained <- pre_keys[pre_keys %in% paste(pool$i, pool$j)]
  expect_false(identical(paste(pool$i, pool$j), pre_retained))
})

test_that("capped retention preserves the 40,000/40,001 boundary and order", {
  n <- 284L
  all_pairs <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  pair_key <- paste(all_pairs[, 1L], all_pairs[, 2L])
  ring_i <- seq_len(n)
  ring_j <- c(seq_len(n - 1L) + 1L, 1L)
  base_key <- unique(paste(pmin(ring_i, ring_j), pmax(ring_i, ring_j)))
  base_idx <- match(base_key, pair_key)
  extras <- setdiff(seq_len(nrow(all_pairs)), base_idx)
  make_pm <- function(count) {
    selected <- c(
      base_idx,
      extras[seq_len(count - length(base_idx))]
    )
    ll_fs <- matrix(0, n, n)
    ll_fs[all_pairs[selected, , drop = FALSE]] <- 50
    ll_fs[cbind(all_pairs[selected, 2L], all_pairs[selected, 1L])] <- 50
    list(llU = numeric(n), llFS = ll_fs, llHS = matrix(0, n, n))
  }
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "screened"
  cfg$pool_cap <- 40000L
  cfg$screen_fs_per_individual <- 0L
  cfg$screen_hs_per_individual <- 0L

  pm_40000 <- make_pm(40000L)
  pool_40000 <- .fs_hs_screen(pm_40000, cfg)
  expect_false(pool_40000$capped)
  expect_identical(pool_40000$n_candidates_before_cap, 40000L)
  expect_identical(pool_40000$n_pairs_screened, 40000L)
  expect_identical(pool_40000$n_global_kept, 40000L)
  expect_identical(pool_40000$n_per_individual_added, 0L)
  expect_identical(pool_40000$n_no_retained, 0L)

  pm_40001 <- make_pm(40001L)
  pool_40001 <- .fs_hs_screen(pm_40001, cfg)
  expect_true(pool_40001$capped)
  expect_identical(pool_40001$n_candidates_before_cap, 40001L)
  expect_identical(pool_40001$n_pairs_screened, 40000L)
  expect_identical(pool_40001$n_global_kept, 40000L)
  expect_identical(pool_40001$n_per_individual_added, 0L)
  expected <- .fs_screen_expected_ord2(
    pm_40001, cfg, paste(pool_40001$i, pool_40001$j)
  )
  expect_identical(
    paste(pool_40001$i, pool_40001$j),
    paste(expected[, 1L], expected[, 2L])
  )
})

test_that("empty screened input has no pairs and reports no retained individuals", {
  n <- 4L
  pm <- list(llU = numeric(n), llFS = matrix(0, n, n),
             llHS = matrix(0, n, n))
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "screened"
  cfg$pool_cap <- 3L
  pool <- .fs_hs_screen(pm, cfg)
  expect_false(pool$capped)
  expect_identical(pool$n_candidates_before_cap, 0L)
  expect_identical(pool$n_pairs_screened, 0L)
  expect_identical(pool$n_no_retained, n)
  expect_identical(pool$no_retained, seq_len(n))
})

test_that("screened cap keeps global edges plus per-individual FS/HS edges", {
  n <- 100L
  ll_u <- rep(0, n)
  ll_fs <- matrix(50, n, n)
  ll_hs <- matrix(0, n, n)
  diag(ll_fs) <- 0
  pm <- list(llU = ll_u, llFS = ll_fs, llHS = ll_hs)
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "screened"
  cfg$pool_cap <- 10L
  cfg$screen_fs_per_individual <- 3L
  cfg$screen_hs_per_individual <- 2L
  pool <- .fs_hs_screen(pm, cfg)
  pool_again <- .fs_hs_screen(pm, cfg)

  expect_equal(pool$n_candidates_before_cap, n * (n - 1) / 2)
  expect_identical(pool$n_global_kept, 10L)
  expect_gt(pool$n_per_individual_added, 0L)
  expect_identical(pool$n_pairs_screened, nrow(cbind(pool$i, pool$j)))
  expect_identical(pool$n_no_retained, 0L)
  expect_identical(anyDuplicated(paste(pool$i, pool$j)), 0L)
  expect_setequal(unique(c(pool$i, pool$j)), seq_len(n))
  expect_lte(pool$n_per_individual_added, 2L * 3L * n)
  expect_identical(pool$i, pool_again$i)
  expect_identical(pool$j, pool_again$j)
  expect_identical(pool$pe, pool_again$pe)
})

test_that("screened individual retention reports uncovered individuals", {
  n <- 4L
  ll_u <- rep(0, n)
  ll_fs <- matrix(0, n, n)
  ll_fs[1L, 2L] <- ll_fs[2L, 1L] <- 50
  pm <- list(llU = ll_u, llFS = ll_fs, llHS = matrix(0, n, n))
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "screened"
  cfg$pool_cap <- 1L
  cfg$screen_fs_per_individual <- 12L
  pool <- .fs_hs_screen(pm, cfg)
  expect_identical(pool$n_global_kept, 1L)
  expect_identical(pool$n_per_individual_added, 0L)
  expect_identical(pool$n_no_retained, 2L)
  expect_identical(pool$no_retained, 3:4)
})

test_that("the global cap path is exclusive to screened mode", {
  n <- 100L
  ll_u <- rep(0, n)
  ll_fs <- matrix(50, n, n)
  diag(ll_fs) <- 0
  pm <- list(llU = ll_u, llFS = ll_fs, llHS = matrix(0, n, n))
  cfg <- .fs_config(n = n)
  cfg$closure_policy <- "exhaustive"
  cfg$pool_cap <- 10L
  pool <- .fs_hs_screen(pm, cfg)
  expect_identical(pool$n_pairs_screened, 10L)
  expect_identical(pool$n_per_individual_added, 0L)
  expect_identical(pool$n_global_kept, 10L)
})

test_that("screen blocks preserve directed support, missing scores and threshold ties", {
  n <- 257L
  ll_fs <- ll_hs <- matrix(0, n, n)
  diag(ll_fs) <- 100
  ll_fs[1L, 129L] <- 11
  ll_fs[2L, 130L] <- 11
  ll_hs[3L, 129L] <- 6
  ll_fs[4L, 257L] <- 11
  ll_hs[4L, 257L] <- NaN
  ll_hs[5L, 129L] <- 5
  ll_fs[6L, 129L] <- NA_real_
  ll_hs[6L, 129L] <- 5
  ll_hs[129L, 2L] <- NA_real_
  ll_hs[257L, 1L] <- 1

  pool <- .fs_hs_screen(list(llU = numeric(n), llFS = ll_fs, llHS = ll_hs), .fs_config(n = n))

  expect_identical(pool$i, c(3L, 1L, 4L))
  expect_identical(pool$j, c(129L, 129L, 257L))
  expect_true(identical(pool$pe, c(6, 0, NaN), num.eq = FALSE, single.NA = FALSE))
  expect_identical(pool$u_tail, setdiff(seq_len(n), c(1:6, 129L, 257L)))
  expect_identical(pool$n_candidates_before_cap, 3L)
  expect_identical(pool$n_global_kept, 3L)
  expect_identical(pool$n_per_individual_added, 0L)
  expect_identical(pool$no_retained, setdiff(seq_len(n), c(1L, 3L, 4L, 129L, 257L)))
})
