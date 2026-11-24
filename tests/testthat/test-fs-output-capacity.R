# FS-056: exact public pair output and the two-phase capacity check.

.fs_output_fixture <- function(seed = 283L) {
  set.seed(seed)
  n <- 8L
  m <- 40L
  family <- rep_len(c(1L, 2L), n)
  p <- stats::runif(m, 0.22, 0.65)
  sire <- stats::rbinom(m, 2L, p)
  dams <- matrix(
    stats::rbinom(2L * m, 2L, rep(p, each = 2L)), 2L, m
  )
  g <- matrix(
    stats::rbinom(n * m, 1L, rep(sire / 2, each = n)) +
      matrix(stats::rbinom(n * m, 1L, as.vector(dams[family, ] / 2)), n),
    n
  )
  ids <- sprintf("I%03d", seq_len(n))
  markers <- sprintf("M%03d", seq_len(m))
  dimnames(g) <- list(ids, markers)
  list(g = g, p = stats::setNames(p, markers), family = family)
}

.fs_output_without_rows <- function(x) {
  rownames(x) <- NULL
  x
}

test_that("fs and fs_hs derive the same rows as filtered all", {
  fixture <- .fs_output_fixture()
  all <- sibswift_reconstruct_sibs(
    fixture$g, fixture$p, pairs = "all", n_cores = 1L, verbose = FALSE
  )
  fs <- sibswift_reconstruct_sibs(
    fixture$g, fixture$p, pairs = "fs", n_cores = 1L, verbose = FALSE
  )
  fs_hs <- sibswift_reconstruct_sibs(
    fixture$g, fixture$p, pairs = "fs_hs", n_cores = 1L, verbose = FALSE
  )
  none <- sibswift_reconstruct_sibs(
    fixture$g, fixture$p, pairs = "none", n_cores = 1L, verbose = FALSE
  )

  fs_expected <- .fs_output_without_rows(
    all$pairs[all$pairs$relation_status == "FS", , drop = FALSE]
  )
  fs_hs_expected <- .fs_output_without_rows(
    all$pairs[
      all$pairs$relation_status %in% c("FS", "HS"), ,
      drop = FALSE
    ]
  )
  expect_identical(fs$pairs, fs_expected)
  expect_identical(fs_hs$pairs, fs_hs_expected)
  expect_null(none$pairs)
  expect_identical(fs$params$capacity$output_state, "deferred")
  expect_identical(fs_hs$params$capacity$output_state, "deferred")
  expect_identical(all$params$capacity$output_state, "upfront")
  expect_identical(none$params$capacity$output_state, "none")
  expect_equal(fs$params$capacity$realized$rows, nrow(fs$pairs))
  expect_equal(fs_hs$params$capacity$realized$rows, nrow(fs_hs$pairs))
  expect_identical(
    all$params$capacity$realized$rows, all$params$capacity$pair_count
  )
  expect_identical(none$params$capacity$realized$rows, 0)
  expect_true(fs$params$capacity$realized$allowed)
  expect_true(fs_hs$params$capacity$realized$allowed)
  expect_identical(fs$params$capacity$realized$phase, "post_membership")
  expect_identical(fs_hs$params$capacity$realized$phase, "post_membership")
  expect_identical(all$params$capacity$realized$phase, "upfront")
  expect_identical(none$params$capacity$realized$phase, "none")
})

test_that("empty, singleton and fully unconfirmed outputs keep typed empties", {
  singleton <- matrix(
    1L, 1L, 4L,
    dimnames = list("I001", sprintf("M%03d", 1:4))
  )
  p <- stats::setNames(rep(0.5, 4L), colnames(singleton))
  for (mode in c("fs", "fs_hs", "all")) {
    fit <- sibswift_reconstruct_sibs(
      singleton, p, pairs = mode, n_cores = 1L, verbose = FALSE
    )
    expect_identical(
      names(fit$pairs), c("id1", "id2", "relation_status")
    )
    expect_type(fit$pairs$id1, "character")
    expect_type(fit$pairs$id2, "character")
    expect_type(fit$pairs$relation_status, "character")
    expect_identical(nrow(fit$pairs), 0L)
  }
  none <- sibswift_reconstruct_sibs(
    singleton, p, pairs = "none", n_cores = 1L, verbose = FALSE
  )
  expect_null(none$pairs)

  set.seed(11)
  n <- 12L
  m <- 40L
  family <- rep_len(1:3, n)
  p <- stats::runif(m, 0.25, 0.65)
  sire <- matrix(
    stats::rbinom(3L * m, 2L, rep(p, each = 3L)), 3L, m
  )
  dam <- matrix(
    stats::rbinom(3L * m, 2L, rep(p, each = 3L)), 3L, m
  )
  unconfirmed <- matrix(
    stats::rbinom(n * m, 1L, rep(sire[family, ] / 2, each = n)) +
      stats::rbinom(n * m, 1L, as.vector(dam[family, ] / 2)),
    n, m,
    dimnames = list(sprintf("I%03d", 1:n), sprintf("M%03d", 1:m))
  )
  p <- stats::setNames(p, colnames(unconfirmed))
  fs <- sibswift_reconstruct_sibs(
    unconfirmed, p, pairs = "fs", n_cores = 1L, verbose = FALSE
  )
  fs_hs <- sibswift_reconstruct_sibs(
    unconfirmed, p, pairs = "fs_hs", n_cores = 1L, verbose = FALSE
  )
  expect_identical(nrow(fs$pairs), 0L)
  expect_identical(nrow(fs_hs$pairs), 0L)
  expect_identical(
    fs$pairs,
    data.frame(
      id1 = character(), id2 = character(), relation_status = character(),
      stringsAsFactors = FALSE
    )
  )
})

test_that("a fully confirmed cohort keeps fs_hs and all rows canonical", {
  set.seed(7)
  n <- 8L
  m <- 200L
  p <- stats::runif(m, 0.25, 0.65)
  sire <- stats::rbinom(m, 2L, p)
  dam <- stats::rbinom(m, 2L, p)
  g <- matrix(
    stats::rbinom(n * m, 1L, rep(sire / 2, each = n)) +
      stats::rbinom(n * m, 1L, rep(dam / 2, each = n)),
    n, m,
    dimnames = list(sprintf("I%03d", 1:n), sprintf("M%03d", 1:m))
  )
  p <- stats::setNames(p, colnames(g))
  fs <- sibswift_reconstruct_sibs(
    g, p, pairs = "fs", n_cores = 1L, verbose = FALSE
  )
  fs_hs <- sibswift_reconstruct_sibs(
    g, p, pairs = "fs_hs", n_cores = 1L, verbose = FALSE
  )
  all <- sibswift_reconstruct_sibs(
    g, p, pairs = "all", n_cores = 1L, verbose = FALSE
  )
  expect_identical(nrow(fs$pairs), 28L)
  expect_identical(fs_hs$pairs, fs$pairs)
  expect_true(all(all$pairs$relation_status == "FS"))
  expect_identical(
    all$pairs,
    .fs_output_without_rows(fs$pairs)
  )
})

test_that("a small budget rejects realized fs and fs_hs output before building it", {
  fixture <- .fs_output_fixture()
  id_bytes <- max(8L, max(nchar(rownames(fixture$g))))
  for (mode in c("fs", "fs_hs")) {
    initial <- .fs_capacity(
      8L, 40L, mode, n_cores = 1L, id_bytes = id_bytes
    )
    budget <- ceiling(initial$estimated_bytes) + 1
    called <- FALSE
    testthat::local_mocked_bindings(
      .fs_pair_table_from_vectors = function(...) {
        called <<- TRUE
        stop("PAIR_TABLE_BUILT")
      },
      .package = test_pkg_name()
    )
    message <- tryCatch(
      sibswift_reconstruct_sibs(
        fixture$g, fixture$p, pairs = mode, n_cores = 1L,
        control = list(working_bytes = budget), verbose = FALSE
      ),
      error = function(e) conditionMessage(e)
    )
    expect_match(message, "model-accepted pair output", fixed = TRUE)
    expect_match(message, "post-inference", fixed = TRUE)
    expect_false(called)
  }
})

test_that("all rejects its known output before core inference", {
  fixture <- .fs_output_fixture()
  id_bytes <- max(8L, max(nchar(rownames(fixture$g))))
  initial <- .fs_capacity(
    8L, 40L, "all", n_cores = 1L, id_bytes = id_bytes
  )
  called <- FALSE
  testthat::local_mocked_bindings(
    .fs_core = function(...) {
      called <<- TRUE
      stop("CORE_CALLED")
    },
    .package = test_pkg_name()
  )
  expect_error(
    sibswift_reconstruct_sibs(
      fixture$g, fixture$p, pairs = "all", n_cores = 1L,
      control = list(working_bytes = initial$estimated_bytes - 1),
      verbose = FALSE
    ),
    "capacity preflight"
  )
  expect_false(called)
})
