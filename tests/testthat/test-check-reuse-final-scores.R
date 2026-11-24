# ============================================================================
# test-ref_check-reuse-final-scores.R — Design 10.5.8.1 (A): reuse of the scores
# from the last round only when the final responsibility vector is bitwise
# identical to the one that produced them.
#
# Pinned by regression matrix rows 1-5 and 26. The strict comparator is the
# one the design names: identical(num.eq = FALSE, single.NA = FALSE), which
# keeps 0 and -0 apart and keeps NA and NaN apart.
# ============================================================================

strict_identical <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

# The scoring arguments `.run_ref_sib_check()` receives after the public
# entry has normalized them. Calling the internal function directly keeps the
# call count a property of the reference-sibling loop alone: `sibswift_check_references()`
# may run the same ref_check a second time for the parent-conditioned view, and
# that second run has nothing to do with this reuse.
reuse_check_args <- function(sim, parents = sim$parents, ref_sibs = sim$ref_sibs,
                             max_iter = 50L, tol = 1e-4,
                             min_effective_markers = 20L) {
  parent_entries <- .normalize_parents(parents, sim$genotype)
  ref_sib_object <- .prepare_ref_sibs(ref_sibs, sim$genotype)
  family_ids <- sort(union(
    names(parent_entries),
    unique(ref_sib_object$family_id)
  ))
  background <- .reference_background(
    genotype = sim$genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    population_af = NULL
  )
  list(
    genotype = sim$genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    population_af = background$population_af,
    error_rate = rep(0.001, ncol(sim$genotype)),
    ref_sib_contamination = 0.01,
    ref_sib_mislabel_prior = 0.05,
    tau_ref_sib_bf = log(100),
    tau_ref_sib_gap_bf = log(10),
    min_ref_sib_posterior = 0.95,
    min_effective_markers = min_effective_markers,
    max_iter = max_iter,
    tol = tol,
    n_cores = 1L
  )
}

# Run one ref_check while counting `.ref_sib_loo_scores()` calls. `force_off`
# swaps the reuse decision for FALSE, which is exactly today's unconditional
# rebuild; the two runs then differ only in whether the final scoring call
# happens.
run_check_counted <- function(args, force_off = FALSE,
                              classify_override = NULL) {
  original_scores <- .ref_sib_loo_scores
  calls <- 0L
  if (!is.null(classify_override)) {
    testthat::local_mocked_bindings(
      .classify_ref_sib_scores = classify_override,
      .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
    )
  }
  if (force_off) {
    testthat::local_mocked_bindings(
      .reuse_final_scores = function(...) FALSE,
      .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
    )
  }
  testthat::local_mocked_bindings(
    .ref_sib_loo_scores = function(...) {
      calls <<- calls + 1L
      original_scores(...)
    },
    .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
  )
  list(out = do.call(.run_ref_sib_check, args), calls = calls)
}

# ----------------------------------------------------------------------------
# The decision itself
# ----------------------------------------------------------------------------

test_that("reuse requires convergence and a bitwise-identical vector", {
  responsibility <- c(A = 0.5, B = 1)

  expect_true(.reuse_final_scores(
    converged = TRUE,
    responsibility = responsibility,
    scored_responsibility = responsibility
  ))
  expect_false(.reuse_final_scores(
    converged = FALSE,
    responsibility = responsibility,
    scored_responsibility = responsibility
  ))
  expect_false(.reuse_final_scores(
    converged = NA,
    responsibility = responsibility,
    scored_responsibility = responsibility
  ))
  # A loop that never ran leaves nothing to compare against.
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = responsibility,
    scored_responsibility = NULL
  ))

  # One ulp of movement is still movement.
  moved <- responsibility
  moved[["A"]] <- moved[["A"]] + .Machine$double.eps
  expect_false(strict_identical(responsibility, moved))
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = responsibility,
    scored_responsibility = moved
  ))

  # Names and order belong to the identity of the responsibility vector.
  renamed <- responsibility
  names(renamed) <- c("A", "C")
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = responsibility,
    scored_responsibility = renamed
  ))
  reordered <- responsibility[c("B", "A")]
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = responsibility,
    scored_responsibility = reordered
  ))
})

test_that("zero and negative zero are different to the reuse condition", {
  # The default comparator hides the sign; the strict one does not.
  positive <- c(A = 0.5, B = 0)
  negative <- c(A = 0.5, B = -0)
  expect_true(identical(positive, negative))
  expect_false(strict_identical(positive, negative))

  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = positive,
    scored_responsibility = negative
  ))
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = negative,
    scored_responsibility = positive
  ))

  signed_on_both <- c(A = 0.5, B = -0)
  expect_true(.reuse_final_scores(
    converged = TRUE,
    responsibility = signed_on_both,
    scored_responsibility = signed_on_both
  ))
})

test_that("NA and NaN are different to the reuse condition", {
  with_na <- c(A = 0.5, B = NA_real_)
  with_nan <- c(A = 0.5, B = NaN)

  expect_false(strict_identical(with_na, with_nan))
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = with_na,
    scored_responsibility = with_nan
  ))
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = with_nan,
    scored_responsibility = with_na
  ))

  # Same kind of missing value at the same place: identical.
  expect_true(.reuse_final_scores(
    converged = TRUE,
    responsibility = with_na,
    scored_responsibility = with_na
  ))

  # A missing value that moved is a different shape.
  missing_moved <- c(A = NA_real_, B = 0.5)
  expect_false(.reuse_final_scores(
    converged = TRUE,
    responsibility = with_na,
    scored_responsibility = missing_moved
  ))
})

# ----------------------------------------------------------------------------
# Row 1: the last update leaves the vector unchanged -> reuse
# ----------------------------------------------------------------------------

test_that("a converged ref_check with an unchanged last update reuses its scores", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 701
  ))
  args <- reuse_check_args(sim)
  reused <- run_check_counted(args)
  rebuilt <- run_check_counted(args, force_off = TRUE)

  expect_true(reused$out$convergence$converged)
  expect_identical(reused$out$convergence$max_change, 0)
  # One call per round, no extra call after the loop.
  expect_identical(reused$calls, reused$out$convergence$iterations)
  # The forced-off run is today's path: one more call.
  expect_identical(rebuilt$calls, rebuilt$out$convergence$iterations + 1L)
  expect_true(strict_identical(reused$out, rebuilt$out))
})

test_that("the public ref_check result is unchanged whether the last round is reused", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 701
  ))
  run <- function(force_off = FALSE) {
    original_scores <- .ref_sib_loo_scores
    calls <- 0L
    testthat::local_mocked_bindings(
      .ref_sib_loo_scores = function(...) {
        calls <<- calls + 1L
        original_scores(...)
      },
      .package = test_pkg_name()
    )
    if (force_off) {
      testthat::local_mocked_bindings(
        .reuse_final_scores = function(...) FALSE,
        .package = test_pkg_name()
      )
    }
    ref_check <- suppressMessages(sibswift_check_references(
      sim$genotype,
      sim$parents,
      sim$ref_sibs,
      min_effective_markers = 20
    ))
    list(ref_check = ref_check, calls = calls)
  }
  reused <- run()
  rebuilt <- run(force_off = TRUE)

  # One reference-sibling loop for this fixture: the parent-conditioned second view is
  # not reached, so the call count isolates the reuse decision.
  expect_identical(reused$calls, 1L)
  expect_identical(rebuilt$calls, 2L)
  expect_true(strict_identical(reused$ref_check, rebuilt$ref_check))
})

# ----------------------------------------------------------------------------
# Rows 2 and 3: the four ways the condition can fail
# ----------------------------------------------------------------------------

test_that("a converged ref_check whose last update moved still rebuilds", {
  # Converges in one round with max_change = 2.93e-10: 0 < max_change <= tol.
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 60,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 1
  ))
  args <- reuse_check_args(sim)
  reused <- run_check_counted(args)
  rebuilt <- run_check_counted(args, force_off = TRUE)

  expect_true(reused$out$convergence$converged)
  expect_gt(reused$out$convergence$max_change, 0)
  expect_lte(reused$out$convergence$max_change, args$tol)
  expect_identical(reused$calls, reused$out$convergence$iterations + 1L)
  expect_identical(rebuilt$calls, rebuilt$out$convergence$iterations + 1L)
  expect_true(strict_identical(reused$out, rebuilt$out))
})

test_that("a non-converged ref_check always takes the rebuild path", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 40,
    n_offspring_per_family = 1,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 999
  ))
  args <- reuse_check_args(
    sim,
    parents = NULL,
    max_iter = 1L,
    tol = 0,
    min_effective_markers = 5L
  )
  reused <- run_check_counted(args)
  rebuilt <- run_check_counted(args, force_off = TRUE)

  expect_false(reused$out$convergence$converged)
  expect_true(all(reused$out$table$status == "NON_CONVERGED"))
  expect_identical(reused$calls, reused$out$convergence$iterations + 1L)
  expect_true(strict_identical(reused$out, rebuilt$out))
})

test_that("a reference check whose loop never ran reuses nothing", {
  # `max_iter = 0` leaves `scored_responsibility` at NULL. The post-loop score
  # must be built from the initial responsibility vector, not read from an
  # object that was never assigned.
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 60,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 1
  ))
  args <- reuse_check_args(sim)
  args$max_iter <- 0L
  reused <- run_check_counted(args)
  rebuilt <- run_check_counted(args, force_off = TRUE)

  expect_false(reused$out$convergence$converged)
  expect_identical(reused$out$convergence$iterations, 0L)
  expect_identical(reused$calls, 1L)
  expect_true(all(reused$out$table$status == "NON_CONVERGED"))
  expect_true(strict_identical(reused$out, rebuilt$out))
})

test_that("an empty reference-sibling table never enters the loop and never scores", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 60,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 1
  ))
  args <- reuse_check_args(sim)
  args$ref_sibs <- .empty_ref_sib_object(sim$genotype)
  reused <- run_check_counted(args)
  rebuilt <- run_check_counted(args, force_off = TRUE)

  expect_identical(reused$calls, 0L)
  expect_true(reused$out$convergence$converged)
  expect_identical(reused$out$convergence$iterations, 0L)
  expect_identical(nrow(reused$out$table), 0L)
  expect_identical(dim(reused$out$log_bf_matrix),
                   c(0L, length(args$family_ids)))
  expect_true(strict_identical(reused$out, rebuilt$out))
})

# ----------------------------------------------------------------------------
# Row 5: damping engaged, and the last damped update is unchanged
# ----------------------------------------------------------------------------

test_that("a damped fixed point with an unchanged last update reuses its scores", {
  # Natural damped checks converge before the update becomes bitwise still:
  # the damping fixture at seed 20260719 stops at max_change = 7.48e-05 and
  # rebuilds; tightening tol reaches a numerical floor of 8.33e-16 and never
  # converges. The damping state is therefore driven directly here: the
  # classifier returns a chosen posterior sequence while the scores under it
  # are still real scoring output.
  #
  # Changes: 0.7, 0.1, 0.1, 0.1. The last two equal changes trip the stall
  # counter, damping becomes 0.5, and the damped update of 0.5 and 0.6 is
  # exactly 0.55. The next round scores 0.55, proposes 0.55, and the update
  # leaves the vector bitwise still.
  original_classify <- .classify_ref_sib_scores
  sequence <- c(0.3, 0.4, 0.5, 0.6, 0.25 + 0.3)
  make_override <- function() {
    index <- 0L
    function(...) {
      index <<- index + 1L
      real <- do.call(original_classify, list(...))
      real$recorded_family_posterior <- rep(
        sequence[[min(index, length(sequence))]],
        nrow(real)
      )
      real
    }
  }

  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 701
  ))
  args <- reuse_check_args(sim)
  reused <- run_check_counted(args, classify_override = make_override())
  rebuilt <- run_check_counted(
    args,
    force_off = TRUE,
    classify_override = make_override()
  )

  expect_true(reused$out$convergence$converged)
  expect_true(reused$out$convergence$adaptive_damping_used)
  expect_identical(reused$out$convergence$damping, 0.5)
  expect_identical(reused$out$convergence$max_change, 0)
  expect_identical(reused$calls, reused$out$convergence$iterations)
  expect_identical(rebuilt$calls, rebuilt$out$convergence$iterations + 1L)
  expect_true(strict_identical(reused$out, rebuilt$out))
})

# ----------------------------------------------------------------------------
# Row 26: fixed backend, R and compiled kernels run separately
# ----------------------------------------------------------------------------

reuse_backend_contract <- function(choice) {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 701
  ))
  args <- reuse_check_args(sim)
  withr::with_options(list(sibswift.score_backend = choice), {
    reused <- run_check_counted(args)
    rebuilt <- run_check_counted(args, force_off = TRUE)
    testthat::expect_true(reused$out$convergence$converged)
    testthat::expect_identical(reused$out$convergence$max_change, 0)
    testthat::expect_identical(
      reused$calls,
      reused$out$convergence$iterations
    )
    testthat::expect_identical(
      rebuilt$calls,
      rebuilt$out$convergence$iterations + 1L
    )
    testthat::expect_true(strict_identical(reused$out, rebuilt$out))
  })
}

test_that("the reuse decision holds on the pure-R scoring path", {
  reuse_backend_contract("R")
})

test_that("the reuse decision holds on the compiled scoring path", {
  # Row 26 asks for each fixed backend to be proven on its own; equality
  # across kernels is not part of the contract and is never asserted here.
  testthat::skip_if_not(
    is.loaded("score_tests_block_cpp", PACKAGE = test_pkg_name()),
    "compiled scoring kernel is not available"
  )
  reuse_backend_contract("cpp")
})
