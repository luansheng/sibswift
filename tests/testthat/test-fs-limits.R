testthat::skip_on_cran()
# FS-055: capacity preflight, resolved label bound and boundary regressions.

.fs_limit_fixture <- function(n, m, n_families, seed) {
  set.seed(seed)
  family <- rep_len(seq_len(n_families), n)
  p <- stats::runif(m, 0.22, 0.65)
  sire <- matrix(
    stats::rbinom(n_families * m, 2L, rep(p, each = n_families)),
    n_families, m
  )
  dam <- matrix(
    stats::rbinom(n_families * m, 2L, rep(p, each = n_families)),
    n_families, m
  )
  g <- matrix(
    stats::rbinom(n * m, 1L, rep(sire[family, ] / 2, each = n)) +
      stats::rbinom(n * m, 1L, as.vector(dam[family, ] / 2)),
    n, m,
    dimnames = list(
      sprintf("I%05d", seq_len(n)),
      sprintf("M%03d", seq_len(m))
    )
  )
  list(g = g, p = stats::setNames(p, colnames(g)), family = family)
}

test_that("capacity preflight rejects before core allocation", {
  fixture <- .fs_limit_fixture(64L, 8L, 4L, 501L)
  called <- FALSE
  testthat::local_mocked_bindings(
    .fs_core = function(...) {
      called <<- TRUE
      stop("CORE_CALLED")
    },
    .package = test_pkg_name()
  )
  message <- tryCatch(
    reconstruct_sibships(
      fixture$g, fixture$p,
      control = list(working_bytes = 1024), verbose = FALSE
    ),
    error = function(e) conditionMessage(e)
  )
  expect_match(message, "capacity preflight", fixed = TRUE)
  expect_match(message, "64 individuals", fixed = TRUE)
  expect_match(message, "8 markers", fixed = TRUE)
  expect_match(message, "pairs = \"fs\"", fixed = TRUE)
  expect_match(
    message, "Effective individual bound: none", fixed = TRUE
  )
  expect_match(message, "1.0 KiB", fixed = TRUE)
  expect_match(message, "estimated requirement", fixed = TRUE)
  expect_false(called)

  message <- tryCatch(
    reconstruct_sibships(
      fixture$g, fixture$p,
      control = list(max_individuals = 32L), verbose = FALSE
    ),
    error = function(e) conditionMessage(e)
  )
  expect_match(message, "Effective individual bound: 32", fixed = TRUE)
  for (bad in list(
    list(max_individuals = 0L),
    list(max_individuals = .Machine$integer.max + 1),
    list(max_individuals = 2.5), list(working_bytes = 0),
    list(working_bytes = -Inf), list(working_bytes = NA_real_),
    list(working_bytes = 1.5)
  )) {
    expect_error(
      reconstruct_sibships(
        fixture$g, fixture$p, control = bad, verbose = FALSE
      ),
      "control"
    )
  }
  expect_identical(
    .fs_prepare_control_values(list(max_individuals = 10000L))$max_individuals,
    10000L
  )
  expect_identical(
    .fs_prepare_control_values(list())$working_bytes,
    Inf
  )
  expect_identical(
    .fs_prepare_control_values(list(working_bytes = Inf))$working_bytes,
    Inf
  )
})

test_that("all pair modes share one capacity estimate", {
  n <- 2000L
  m <- 10L
  none <- .fs_capacity(n, m, "none", n_cores = 1L, id_bytes = 6L)
  fs <- .fs_capacity(n, m, "fs", n_cores = 1L, id_bytes = 6L)
  fs_hs <- .fs_capacity(n, m, "fs_hs", n_cores = 1L, id_bytes = 6L)
  all <- .fs_capacity(n, m, "all", n_cores = 1L, id_bytes = 6L)
  for (cap in list(none, fs, fs_hs, all)) {
    expect_identical(cap$pair_count, n * (n - 1) / 2)
    expect_true(cap$allowed)
  }
  expect_identical(none$pairs, "none")
  expect_identical(fs$pairs, "fs")
  expect_identical(fs_hs$pairs, "fs_hs")
  expect_identical(all$pairs, "all")
  expect_identical(none$output_state, "none")
  expect_identical(fs$output_state, "deferred")
  expect_identical(fs_hs$output_state, "deferred")
  expect_identical(all$output_state, "upfront")
  expect_identical(none$components[["pair_output"]], 0)
  expect_identical(fs$components[["pair_output"]], 0)
  expect_identical(fs_hs$components[["pair_output"]], 0)
  # fs/fs_hs defer the unknown confirmed rows; `all` pays the known full table
  # up front and still rejects on the same budget.
  expect_identical(fs$estimated_bytes, none$estimated_bytes)
  expect_identical(fs_hs$estimated_bytes, none$estimated_bytes)
  expect_lt(fs$estimated_bytes, all$estimated_bytes)
  expect_gt(all$components[["pair_output"]], 0)
  expect_true(.fs_capacity(
    n, m, "fs", working_bytes = none$estimated_bytes,
    n_cores = 1L, id_bytes = 6L
  )$allowed)
  expect_false(.fs_capacity(
    n, m, "all", working_bytes = none$estimated_bytes,
    n_cores = 1L, id_bytes = 6L
  )$allowed)
})

test_that("the label bound and Stirling table follow n", {
  expect_identical(.fs_config(n = 1024L)$k_max, 1024L)
  expect_identical(.fs_config(n = 1025L)$k_max, 1025L)
  expect_identical(.fs_config(n = 1707L)$k_max, 1707L)
  expect_equal(log2(.fs_config(n = 1707L)$k_max), log2(1707))

  tab <- .fs_stirling_table(1025L, 1025L)
  expect_identical(dim(tab), c(1026L, 1026L))
  expect_true(is.finite(.fs_log2_stirling(tab, 1025L, 1025L)))
  expect_identical(.fs_log2_stirling(tab, 1025L, 1026L), -Inf)
  expect_error(
    .fs_log2_stirling(tab, 1026L, 1025L),
    "does not cover a requested positive value"
  )
  expect_error(.fs_log2_stirling(tab, 1026L, 1025L), "Requested n = 1026")
  expect_error(.fs_log2_stirling(tab, 1026L, 1025L), "covers n <= 1025")

  expanded <- .fs_stirling_table(1025L, 1024L)
  expect_identical(dim(expanded), c(1026L, 1026L))
  expect_true(is.finite(.fs_log2_stirling(expanded, 1025L, 1025L)))
})

test_that("uncomputed Stirling entries are errors, not zero evidence", {
  tab <- matrix(-Inf, 5L, 5L)
  tab[2L, 2L] <- 0
  tab[5L, 5L] <- 1
  expect_identical(
    .fs_log2_stirling(tab, c(1L, 1L, 4L), c(1L, 2L, 4L)),
    c(0, -Inf, 1)
  )
  expect_identical(.fs_log2_stirling(tab, 4L, 5L), -Inf)
  expect_error(.fs_log2_stirling(tab, 5L, 4L), "Requested n = 5, k = 4")
  expect_error(.fs_log2_stirling(tab, 5L, 5L), "Requested n = 5, k = 5")
  expect_error(.fs_log2_stirling(tab, c(1L, 5L), c(1L, 5L)), "n = 5, k = 5")

  narrow <- matrix(-Inf, 5L, 4L)
  narrow[5L, 4L] <- 0
  expect_identical(.fs_log2_stirling(narrow, 4L, 3L), 0)
  expect_error(.fs_log2_stirling(narrow, 4L, 4L), "k = 4")
  expect_identical(.fs_log2_stirling(narrow, 4L, 5L), -Inf)
})

test_that("9999 and 10000 are accepted without a fixed development budget", {
  m <- 1000L
  for (n in c(9999L, 10000L)) {
    for (mode in c("none", "fs", "fs_hs", "all")) {
      cap <- .fs_capacity(n, m, mode, n_cores = 1L, id_bytes = 8L)
      expect_true(cap$allowed)
      expect_identical(cap$working_bytes, Inf)
      expect_identical(cap$max_individuals, .Machine$integer.max)
      expect_identical(
        cap$pair_count, as.double(n) * (n - 1) / 2
      )
    }
    expect_identical(
      .fs_capacity(n, m, "none", n_cores = 1L, id_bytes = 8L)$output_state,
      "none"
    )
    expect_identical(
      .fs_capacity(n, m, "fs", n_cores = 1L, id_bytes = 8L)$output_state,
      "deferred"
    )
    expect_identical(
      .fs_capacity(n, m, "fs_hs", n_cores = 1L, id_bytes = 8L)$output_state,
      "deferred"
    )
    expect_identical(
      .fs_capacity(n, m, "all", n_cores = 1L, id_bytes = 8L)$output_state,
      "upfront"
    )
  }
  expect_identical(
    .fs_capacity(9999L, m, "all", n_cores = 1L, id_bytes = 8L)$output_rows,
    49985001
  )
  expect_identical(
    .fs_capacity(10000L, m, "all", n_cores = 1L, id_bytes = 8L)$output_rows,
    49995000
  )
  # A finite budget remains an optional early refusal.
  expect_false(.fs_capacity(
    9999L, m, "all", working_bytes = 8 * 1024^3,
    n_cores = 1L, id_bytes = 8L
  )$allowed)
  # max_individuals remains an optional user cap.
  expect_false(.fs_capacity(
    10000L, m, "none", max_individuals = 9999L,
    n_cores = 1L, id_bytes = 8L
  )$allowed)
  expect_true(.fs_capacity(
    10000L, m, "none", max_individuals = 10000L,
    n_cores = 1L, id_bytes = 8L
  )$allowed)
})

test_that("capacity rejects vector sizes beyond R's length limit", {
  expect_error(
    .fs_capacity(.Machine$integer.max, 1L, "none"),
    "vector length limit"
  )
  expect_error(
    .fs_capacity(2^26 + 1, 1L, "none"),
    "vector length limit"
  )
})

test_that("the default budget leaves the realized output check in place", {
  capacity <- .fs_capacity(8L, 40L, "fs", n_cores = 1L, id_bytes = 8L)
  realized <- .fs_capacity_realized(capacity, 28L)
  expect_true(realized$allowed)
  expect_identical(realized$rows, 28)
  expect_identical(realized$phase, "post_membership")
  tight <- .fs_capacity(
    8L, 40L, "fs", working_bytes = capacity$estimated_bytes,
    n_cores = 1L, id_bytes = 8L
  )
  expect_false(.fs_capacity_realized(tight, 28L)$allowed)
})

test_that("a label-cost shift preserves canonical tie order", {
  case <- readRDS(testthat::test_path("fixtures", "fs-stage1-index-reference.rds"))$ties
  cfg_1024 <- case$cfg
  cfg_1024$k_max <- 1024L
  cfg_1707 <- case$cfg
  cfg_1707$k_max <- 1707L
  tab <- .fs_stirling_table(case$n, 1707L)
  kern <- .fs_kernels(
    case$p, case$n, cfg_1024$e, cfg_1024$delta,
    cfg_1024$floor_bits, case$codes
  )
  kern$max_individuals <- cfg_1024$max_individuals
  pool <- .fs_hs_screen(.fs_pair_lookup(kern), cfg_1024)
  first <- .fs_stage1(kern, pool, cfg_1024, tab, case$n)
  shifted <- .fs_stage1(kern, pool, cfg_1707, tab, case$n)

  # The tie-order path is a real merge path, not a pair of NULL fields.
  expect_false(is.null(first$curve_K))
  expect_false(is.null(first$curve_DL))
  expect_false(is.null(first$argmin_index))
  expect_false(is.null(first$path_len))
  expect_gt(first$path_len, 1L)
  expect_length(first$curve_K, first$path_len)
  expect_length(first$curve_DL, first$path_len)
  expect_length(first$argmin_index, 1L)
  expect_length(first$path_len, 1L)

  # The label-cost term shifts every DL value by log2(k_max); after removing
  # that deliberate offset, the complete merge/argmin path must be unchanged.
  expect_identical(first$curve_K, shifted$curve_K)
  expect_equal(
    first$curve_DL - log2(cfg_1024$k_max),
    shifted$curve_DL - log2(cfg_1707$k_max),
    tolerance = 1e-12
  )
  expect_identical(first$argmin_index, shifted$argmin_index)
  expect_identical(first$path_len, shifted$path_len)
  expect_identical(first$K, shifted$K)
  expect_identical(first$rounds, shifted$rounds)
  expect_identical(first$evals, shifted$evals)
  expect_identical(first$stop_reason, shifted$stop_reason)
  expect_identical(first$groups, shifted$groups)
  expect_equal(
    first$DL - log2(cfg_1024$k_max),
    shifted$DL - log2(cfg_1707$k_max),
    tolerance = 1e-12
  )

  # Negative control: a one-sweep budget is a real path change and must be
  # detected rather than passing through the comparison above.
  cfg_limited <- cfg_1707
  cfg_limited$block_eval_budget <- 1L
  truncated <- .fs_stage1(kern, pool, cfg_limited, tab, case$n)
  expect_identical(truncated$stop_reason, "budget")
  expect_false(identical(truncated$path_len, shifted$path_len))
  expect_false(identical(truncated$argmin_index, shifted$argmin_index))
  expect_false(identical(truncated$curve_K, shifted$curve_K))
})

test_that("public reconstruction completes at 1025, 1707 and 2048", {
  for (n in c(1025L, 1707L, 2048L)) {
    fixture <- .fs_limit_fixture(n, 8L, 8L, 800L + n)
    fit <- reconstruct_sibships(
      fixture$g, fixture$p, pairs = "fs",
      control = list(search = "screened"), n_cores = 1L, verbose = FALSE
    )
    expect_s3_class(fit, "sibswift_fs_reconstruction")
    expect_identical(fit$params$k_max, as.integer(n))
    expect_equal(fit$params$label_bits, log2(n))
    expect_true(fit$params$k_max >= n)
    expect_identical(fit$params$capacity$n_individuals, as.integer(n))
    expect_identical(fit$params$capacity$k_max, as.integer(n))
    expect_identical(fit$params$capacity$working_bytes, Inf)
    expect_identical(
      fit$params$capacity$max_individuals, .Machine$integer.max
    )
    expect_true(fit$params$capacity$allowed)
    expect_true(
      fit$params$capacity$estimated_bytes <=
        fit$params$capacity$working_bytes
    )
    expect_identical(nrow(fit$membership), n)
    expect_identical(fit$membership$individual_id, sort(rownames(fixture$g)))
    expect_true(all(
      fit$membership$fs_status %in% c("FS", "NOT_ASSERTED", "UNRESOLVED")
    ))
    expect_true(all(
      fit$membership$hs_status %in% c("HS", "NOT_ASSERTED", "UNRESOLVED")
    ))
    tab <- .fs_stirling_table(n, fit$params$k_max)
    expect_true(is.finite(.fs_log2_stirling(tab, n, n)))
  }
})

test_that("pair capacity and the compiled entry share the capacity bound", {
  expect_true(.fs_pair_within_capacity(1025L, 10000L))
  expect_false(.fs_pair_within_capacity(1025L, 1024L))
  expect_false(.fs_pair_within_capacity(10000L, 9999L))
  expect_true(.fs_pair_within_capacity(10000L, 10000L))
  expect_true(.fs_pair_within_capacity(10000L, .Machine$integer.max))

  fs_test_require_reduction()
  fs_test_require_pair()
  .fs_fused_scope({
    fixture <- .fs_limit_fixture(1025L, 8L, 8L, 901L)
    prepared <- .fs_prepare(
      fixture$g, fixture$p, list(), pairs = "fs", n_cores = 1L
    )
    kern <- .fs_kernels(
      prepared$p, 1025L, 0.001, 0.001, 996, prepared$codes
    )
    kern$max_individuals <- 10000L
    reference <- .fs_pair_matrices(kern)
    native <- .fs_pair_lookup(kern)
    expect_identical(native, reference)
  })
})

test_that("native pair lookup matches R above 1024 with stressed markers", {
  fs_test_require_reduction()
  fs_test_require_pair()
  .fs_fused_scope({
    fixture <- .fs_limit_fixture(1025L, 24L, 8L, 902L)
    g <- fixture$g
    g[seq.int(1L, length(g), by = 97L)] <- NA_integer_
    g[, 1L] <- 0L
    g[, 2L] <- 2L
    prepared <- .fs_prepare(g, NULL, list(), pairs = "fs", n_cores = 1L)
    kern <- .fs_kernels(
      prepared$p, 1025L, 0.001, 0.001, 996, prepared$codes
    )
    kern$max_individuals <- 10000L
    reference <- .fs_pair_matrices(kern)
    native <- .fs_pair_lookup(kern)
    expect_identical(native, reference)
    expect_identical(native$floor_hits, reference$floor_hits)
  })
})

test_that("the default unscreened search keeps the 40-SNP counterexample", {
  set.seed(283)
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
  p <- stats::setNames(p, markers)

  fit <- reconstruct_sibships(
    g, population_af = p, pairs = "all", n_cores = 1L, verbose = FALSE
  )
  truth <- ifelse(
    family[match(fit$pairs$id1, ids)] ==
      family[match(fit$pairs$id2, ids)],
    "FS", "HS"
  )
  observed <- table(truth, fit$pairs$relation_status)
  # At the current e = 0.01 model this fixture retains seven FS pairs and
  # abstains on the remaining pairs; the search must not change that outcome.
  expect_identical(unname(observed["FS", "FS"]), 7L)
  expect_identical(unname(observed["FS", "NOT_ASSERTED"]), 5L)
  expect_identical(unname(observed["HS", "NOT_ASSERTED"]), 16L)
  expect_false("HS" %in% colnames(observed))

  fast <- reconstruct_sibships(
    g, population_af = p, pairs = "all",
    control = list(search = "screened"), n_cores = 1L, verbose = FALSE
  )
  fast_observed <- table(truth, fast$pairs$relation_status)
  expect_identical(unname(fast_observed["FS", "FS"]), 7L)
  expect_identical(unname(fast_observed["FS", "NOT_ASSERTED"]), 5L)
  expect_identical(unname(fast_observed["HS", "NOT_ASSERTED"]), 16L)
  expect_false("HS" %in% colnames(fast_observed))
})
