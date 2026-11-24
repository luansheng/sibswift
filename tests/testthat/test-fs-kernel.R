.fs_test_te <- function(p, e, delta) {
  prior <- stats::dbinom(0:2, 2, p)
  te <- array(0, c(4, 3, 3))
  for (a in 0:2) {
    for (b in 0:2) {
      for (o in 1:4) {
        for (x in 0:1) {
          for (y in 0:1) {
            pa <- if (x) a / 2 else 1 - a / 2
            pb <- if (y) b / 2 else 1 - b / 2
            emit <- if (o == 4L) delta else (1 - delta) * if (o == x + y + 1L) 1 - e else e / 2
            te[o, a + 1L, b + 1L] <- te[o, a + 1L, b + 1L] + pa * pb * emit
          }
        }
      }
    }
  }
  list(prior = prior, te = te)
}

test_that("offspring likelihoods agree with independently enumerated founders and emissions", {
  for (p in c(0, .2, .5, 1)) {
    for (e in c(0, .001)) {
      for (delta in c(0, .001)) {
        reference <- .fs_test_te(p, e, delta)
        prior <- reference$prior
        te <- reference$te
        for (observed in list(c(1L, 1L), c(1L, 3L), c(2L, 4L), c(4L, 4L))) {
          codes <- matrix(observed, 2L, 1L)
          k <- .fs_kernels(p, 2L, e, delta, Inf, codes)
          cnt <- .fs_counts(codes, 1:2)
          fs <- 0
          hs <- 0
          for (a in 1:3) {
            hs <- hs + prior[a] * prod(vapply(observed, function(o) sum(prior * te[o, a, ]), numeric(1)))
            for (b in 1:3) fs <- fs + prior[a] * prior[b] * prod(te[observed, a, b])
          }
          expect_equal(.fs_ll_fs(k, cnt), log2(fs), tolerance = 1e-12)
          expect_equal(.fs_ll_hs(k, cnt), log2(hs), tolerance = 1e-12)
          nested_fs <- .fs_ll_nested(k, list(.fs_log_a_family(k, cnt)))
          nested_hs <- .fs_ll_nested(k, lapply(1:2, function(i) .fs_log_a_family(k, .fs_counts(codes, i))))
          expect_equal(nested_fs, log2(fs), tolerance = 1e-12)
          expect_equal(nested_hs, log2(hs), tolerance = 1e-12)
          expect_false(anyNA(c(nested_fs, nested_hs)))
          expect_identical(dim(k$lgiEt[[1L]]), c(4L, 1L))
        }
      }
    }
  }
})

test_that("zero counts retain impossible observations and the active-floor convention stays explicit", {
  cnt <- matrix(c(2, 0, 0, 0), 4L)
  expect_identical(.fs_count_log_sum(cnt, c(0, -Inf, -Inf, -Inf)), 0)
  expect_identical(.fs_count_log_sum(cnt, matrix(c(0, -Inf, -Inf, -Inf), 4L)), 0)
  cnt[2L] <- 1
  expect_identical(.fs_count_log_sum(cnt, c(0, -Inf, -Inf, -Inf)), -Inf)
  expect_true(is.nan(.fs_count_log_sum(cnt, c(0, NaN, 0, 0))))
  k <- .fs_kernels(.5, 2L, .001, .001, 996, matrix(c(1L, 3L), 2L))
  pm <- .fs_pair_matrices(k)
  expect_equal(pm$llFS[1, 2], .fs_ll_fs(k, .fs_counts(k$codes, 1:2)), tolerance = 1e-12)
  expect_equal(pm$llHS[1, 2], .fs_ll_hs(k, .fs_counts(k$codes, 1:2)), tolerance = 1e-12)
  missing <- .fs_kernels(.3, 1L, .001, .001, 996, matrix(4L, 1L))
  expect_equal(missing$P[1, 4], .001, tolerance = 1e-14)
  active <- .fs_kernels(0, 2L, 0, 0, 2, matrix(1L, 2L))
  count <- .fs_counts(active$codes, 1:2)
  # Finite floors are applied separately to founder/emission factors: no renormalization is added.
  independent_floor_fs <- sum(outer(pmax(c(1, 0, 0), .25), pmax(c(1, 0, 0), .25)) *
    pmax(active$TE[1, , ], .25)^2)
  expect_equal(.fs_ll_fs(active, count), log2(independent_floor_fs), tolerance = 1e-12)
  expect_gt(abs(.fs_ll_hs(active, count) - .fs_ll_nested(active,
      lapply(1:2, function(i) .fs_log_a_family(active, .fs_counts(active$codes, i))))), .01)
})

test_that("pair matrices support a member subset", {
  set.seed(1)
  codes <- matrix(sample(1:4, 12 * 20, replace = TRUE), 12, 20)
  kern <- .fs_kernels(rep(0.5, 20), 12L, 0.001, 0.001, 996, codes)
  full <- .fs_pair_matrices(kern)
  idx <- c(2L, 5L, 7L, 11L)
  sub <- .fs_pair_matrices(kern, idx)
  expect_equal(sub$llFS, full$llFS[idx, idx], tolerance = 1e-12)
  expect_equal(sub$llHS, full$llHS[idx, idx], tolerance = 1e-12)
})
