test_that("a 24-member half-sib block recovers a hidden 8+8+8 split", {
  skip_on_cran()
  set.seed(40221)
  m <- 96L
  sizes <- rep(8L, 3L)
  p <- stats::runif(m, 0.15, 0.85)
  sire <- stats::rbinom(m, 2, p)
  grandparents <- list(stats::rbinom(m, 2, p), stats::rbinom(m, 2, p))
  dams <- lapply(sizes, function(n) stats::rbinom(m, 2, p))
  for (j in 1:2) {
    dams[[j]] <- stats::rbinom(m, 1, grandparents[[1L]] / 2) +
      stats::rbinom(m, 1, grandparents[[2L]] / 2)
  }
  g <- do.call(rbind, Map(function(n, dam) {
    paternal <- matrix(stats::rbinom(n * m, 1, rep(sire / 2, each = n)), n, m)
    maternal <- matrix(stats::rbinom(n * m, 1, rep(dam / 2, each = n)), n, m)
    paternal + maternal
  }, sizes, dams))
  error_at <- which(stats::runif(length(g)) < 0.01)
  g[error_at] <- (g[error_at] + sample.int(2L, length(error_at), replace = TRUE)) %% 3L
  g[stats::runif(length(g)) < 0.08] <- NA_integer_
  rownames(g) <- sprintf("O%04d", seq_len(nrow(g)))
  colnames(g) <- sprintf("M%03d", seq_len(m))
  names(p) <- colnames(g)
  truth <- rep(seq_along(sizes), sizes)

  res <- sibswift_reconstruct_sibs(g, population_af = p, verbose = FALSE)
  expect_equal(nrow(res$fs_groups), 3L)
  expect_equal(sort(res$fs_groups$n_members), c(8L, 8L, 8L))
  for (id in unique(res$membership$fs_group_id)) {
    expect_equal(length(unique(truth[res$membership$fs_group_id == id])), 1L)
  }
})
