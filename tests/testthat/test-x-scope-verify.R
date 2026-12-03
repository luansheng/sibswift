testthat::skip_on_cran()
# Design section 4.6.5.1 sixth layer and section 4.6.5.3: the runtime
# omission check, its per-marker bound, critical expansion, the legal-universe
# multiplicity denominator, and the uncomputed posterior under `screened`.

x_parent_bounds <- getFromNamespace(".x_parent_bounds", test_pkg_name())
x_bound_block <- getFromNamespace(".x_bound_block", test_pkg_name())
x_verify_one <- getFromNamespace(".x_verify_one", test_pkg_name())
x_verify_omissions <- getFromNamespace(".x_verify_omissions", test_pkg_name())
x_sparse_scan <- getFromNamespace(".x_sparse_scan", test_pkg_name())
x_score_tasks <- getFromNamespace(".x_score_tasks", test_pkg_name())
pair_key <- getFromNamespace(".reg_parent_pair_key", test_pkg_name())
x_scope_certificate <- getFromNamespace(".x_scope_certificate", test_pkg_name())
x_scope_annotate <- getFromNamespace(".x_scope_annotate", test_pkg_name())
x_screened_verdict <- getFromNamespace(".x_screened_verdict", test_pkg_name())

make_bound_fixture <- function(n_marker = 40L) {
  ids <- c("S1", "S2", "S3", "S4", "D1", "D2", "D3", "T1", "T2", "T3")
  set.seed(20261020)
  genotype <- matrix(
    NA_real_,
    nrow = length(ids), ncol = n_marker,
    dimnames = list(ids, paste0("m", seq_len(n_marker)))
  )
  genotype[] <- sample(0:2, length(genotype), replace = TRUE)
  genotype["S1", ] <- 0
  genotype["D1", ] <- 0
  genotype["T1", ] <- 0
  genotype["S2", ] <- 2
  genotype["D2", ] <- 2
  genotype["T2", ] <- 2
  genotype["S3", ] <- rep(c(0, 2), length.out = n_marker)
  genotype["D3", ] <- 2 - genotype["S3", ]
  genotype["T3", ] <- 1
  # A missing parent marker and a missing child marker exercise the two
  # branches that must stay conservative.
  genotype["S4", 1:5] <- NA_real_
  genotype["T3", 6:8] <- NA_real_
  genotype
}

make_po_counterexample <- function(n_marker = 1000L, n_interference = 12L) {
  ids <- c(
    "TRUE_SIRE", "TRUE_DAM",
    paste0("INTERFERENCE_", seq_len(n_interference)),
    "OFFSPRING"
  )
  genotype <- matrix(
    NA_real_, nrow = length(ids), ncol = n_marker,
    dimnames = list(ids, paste0("m", seq_len(n_marker)))
  )
  genotype["TRUE_SIRE", ] <- 0
  genotype["TRUE_DAM", ] <- 2
  genotype[paste0("INTERFERENCE_", seq_len(n_interference)), ] <- 1
  genotype["OFFSPRING", ] <- 1
  genotype
}

counterexample_arguments <- function(genotype) {
  list(
    genotype = genotype,
    sire_ids = c("TRUE_SIRE", paste0("INTERFERENCE_", seq_len(12))),
    dam_ids = "TRUE_DAM",
    test_ids = "OFFSPRING",
    error_rate = 0.001,
    population_af = rep(0.49, ncol(genotype)),
    backend = "R"
  )
}

test_that("the per-marker envelope bounds every fully scored pair", {
  genotype <- make_bound_fixture()
  sire_pool <- c("S1", "S2", "S3", "S4")
  dam_pool <- c("D1", "D2", "D3")
  test_ids <- c("T1", "T2", "T3")
  pairs <- expand.grid(
    sire_id = sire_pool,
    dam_id = dam_pool,
    stringsAsFactors = FALSE
  )
  tasks <- do.call(rbind, lapply(test_ids, function(test_id) {
    data.frame(
      test_id = test_id,
      sire_id = pairs$sire_id,
      dam_id = pairs$dam_id,
      proposed_family_id = paste0(
        "VIRTUAL:",
        pair_key(pairs$sire_id, pairs$dam_id)
      ),
      stringsAsFactors = FALSE
    )
  }))
  for (error_rate in list(0.001, 0)) {
    arguments <- list(
      genotype = genotype,
      error_rate = rep(error_rate, ncol(genotype)),
      population_af = rep(0.4, ncol(genotype))
    )
    scored <- x_score_tasks(
      genotype = genotype,
      tasks = tasks,
      error_rate = arguments$error_rate,
      population_af = arguments$population_af,
      backend = "R"
    )
    bound <- x_parent_bounds(
      genotype = genotype,
      parent_ids = unique(c(sire_pool, dam_pool)),
      test_ids = test_ids,
      error_rate = arguments$error_rate,
      population_af = arguments$population_af
    )
    expect_identical(dim(bound), c(length(test_ids), 7L))
    for (row in seq_len(nrow(scored$results))) {
      value <- scored$results$log_bf[[row]]
      if (!is.finite(value)) {
        next
      }
      expect_lte(
        value,
        bound[
          scored$results$test_id[[row]],
          scored$results$sire_id[[row]]
        ]
      )
      expect_lte(
        value,
        bound[
          scored$results$test_id[[row]],
          scored$results$dam_id[[row]]
        ]
      )
    }
  }
})

test_that("a provable negative contribution keeps its sign", {
  # The conflict kernel drops a one-column matrix to a bare vector and loses
  # the marker name, so the fixture carries two markers.
  genotype <- matrix(
    c(0, 2, 2, 0, 2, 2),
    nrow = 3L,
    dimnames = list(c("S0", "D2", "CHILD"), c("m1", "m2"))
  )
  bound <- x_parent_bounds(
    genotype = genotype,
    parent_ids = c("S0", "D2"),
    test_ids = "CHILD",
    error_rate = 0.001,
    population_af = 0.5
  )
  scored <- x_score_tasks(
    genotype = genotype,
    tasks = data.frame(
      test_id = "CHILD",
      sire_id = "S0",
      dam_id = "D2",
      proposed_family_id = paste0("VIRTUAL:", pair_key("S0", "D2")),
      stringsAsFactors = FALSE
    ),
    error_rate = 0.001,
    population_af = 0.5,
    backend = "R"
  )
  expect_lt(scored$results$log_bf[[1L]], -5)
  # The true dam attains the per-marker maximum for this observed dose, so the
  # bound sits just above the pair score: above because the dam's posterior is
  # not a point mass under the error model, close because it nearly is.
  expect_lt(bound["CHILD", "S0"], 0)
  expect_gte(
    unname(bound["CHILD", "S0"]),
    scored$results$log_bf[[1L]]
  )
  expect_lt(
    unname(bound["CHILD", "S0"]) - scored$results$log_bf[[1L]],
    0.01
  )
  expect_gt(bound["CHILD", "D2"], 0)
})

test_that("expansion finds the strong pair the first round omitted", {
  genotype <- make_po_counterexample()
  scan <- do.call(x_sparse_scan, c(
    counterexample_arguments(genotype),
    list(
      settings = list(top = 10L, slack = 1, batch = 512L),
      verify_settings = list(expand = 2L, max_rounds = 2L, max_pairs = 100),
      tau_pair_gap = log(10)
    )
  ))
  # The first round keeps the 12 interfering sires; the omission check must
  # promote the true sire and revisit it.
  expect_gte(nrow(scan$expanded), 1L)
  expect_true("TRUE_SIRE" %in% scan$expanded$parent_id)
  expect_true(all(scan$expanded$role[scan$expanded$parent_id == "TRUE_SIRE"] == "sire"))
  verification <- scan$verification[1L, ]
  expect_identical(verification$top_sire_id, "TRUE_SIRE")
  expect_identical(verification$top_dam_id, "TRUE_DAM")
  expect_true(verification$top1_proven)
  expect_true(verification$certified)
  expect_false(verification$x_pair_gap_incomplete)
  expect_identical(verification$exact, TRUE)
  expect_gt(verification$pair_gap_exact_log_bf, 690)
  expect_lt(verification$pair_gap_exact_log_bf, 691)
  expect_identical(verification$multiplicity_denominator, 13)
  expect_identical(verification$posterior_status, "not_computed_scope_screened")
  expect_true(is.na(verification$posterior_top1))
  expect_true(is.na(verification$posterior_unknown))
  expect_identical(scan$params$posterior_status, "not_computed_scope_screened")
  expect_identical(sum(scan$coverage$n_scored), nrow(scan$scored$results))
})

test_that("an exhausted pair budget leaves the test incomplete", {
  genotype <- make_po_counterexample()
  scan <- do.call(x_sparse_scan, c(
    counterexample_arguments(genotype),
    list(
      settings = list(top = 10L, slack = 1, batch = 512L),
      verify_settings = list(expand = 2L, max_rounds = 2L, max_pairs = 0),
      tau_pair_gap = log(10)
    )
  ))
  verification <- scan$verification[1L, ]
  expect_false(verification$certified)
  expect_true(verification$x_pair_gap_incomplete)
  expect_identical(verification$incomplete_reason, "budget_exhausted")
  expect_false(verification$top1_proven)
  expect_identical(nrow(scan$expanded), 0L)
  expect_identical(scan$params$pairs_expanded, 0)
})

test_that("the round limit is recorded instead of being called certified", {
  genotype <- make_po_counterexample()
  scan <- do.call(x_sparse_scan, c(
    counterexample_arguments(genotype),
    list(
      settings = list(top = 10L, slack = 1, batch = 512L),
      verify_settings = list(expand = 2L, max_rounds = 0L, max_pairs = 100),
      tau_pair_gap = log(10)
    )
  ))
  verification <- scan$verification[1L, ]
  expect_true(verification$x_pair_gap_incomplete)
  expect_identical(verification$incomplete_reason, "round_limit")
})

test_that("the multiplicity denominator is the legal universe, not C_i", {
  row <- x_verify_one(
    values = c(10, 6.9),
    sire_id = c("s1", "s2"),
    dam_id = c("d1", "d2"),
    bound_open_sire = 0,
    bound_open_dam = numeric(0),
    c0 = 3,
    n_observed = 5L,
    tau_pair_gap = log(10)
  )
  expect_identical(row$multiplicity_denominator, 3)
  expect_equal(row$multiplicity_penalty, log(3))
  expect_equal(row$pair_gap_exact_log_bf, 3.1)
  # With the legal-universe penalty the lower bound is 3.1 - log(3) and the
  # corrected gap would fail the threshold; with the scored-count penalty
  # 3.1 - log(2) it would pass. A change to log(C_i) flips this cell. The
  # certificate stays open because one legal pair was never scored, whatever
  # the penalty arithmetic says.
  expect_equal(row$corrected_lower_log_bf, 3.1 - log(3))
  expect_false(row$pass_proven)
  expect_false(row$fail_proven)
  expect_false(row$certified)
  expect_gte(3.1 - log(2), log(10))
})

test_that("an unproven upper bound never certifies a partial scan", {
  # The bound is far below the scored top, so a bound-based top-1 proof would
  # succeed; the certificate must still wait for the missing pair. This is the
  # shape the earlier implementation certified after a pair-budget truncation.
  row <- x_verify_one(
    values = c(10, 6.9),
    sire_id = c("s1", "s2"),
    dam_id = c("d1", "d2"),
    bound_open_sire = 0,
    bound_open_dam = numeric(0),
    c0 = 3,
    n_observed = 5L,
    tau_pair_gap = log(10)
  )
  expect_identical(row$n_unscored, 1)
  expect_identical(row$n_open_sire, 1L)
  expect_lt(row$omitted_upper_log_bf, row$top_log_bf)
  expect_false(row$top1_proven)
  expect_false(row$exact)
  expect_false(row$certified)
  expect_true(row$needs_expansion)
})

test_that("a truncated expansion leaves no unscored pair outside the bound", {
  # S1 and D1 are fully paired. S2, S3 and D3 all appear in scored rows, but
  # S2xD3 and S3xD3 were never scored. An "omitted = never seen" check finds
  # no omission at all; the open-parent check must bound both missing pairs.
  genome <- matrix(
    1, 7L, 20L,
    dimnames = list(
      c("S1", "S2", "S3", "D1", "D2", "D3", "TEST"),
      paste0("m", seq_len(20L))
    )
  )
  genome["S3", ] <- 0
  genome["D3", ] <- 2
  score_row <- function(sire, dam, value) {
    data.frame(
      test_id = "TEST", sire_id = sire, dam_id = dam,
      proposed_family_id = paste0("VIRTUAL:", sire, "x", dam),
      log_bf = value,
      stringsAsFactors = FALSE
    )
  }
  scored <- list(results = rbind(
    score_row("S1", "D1", 0),
    score_row("S1", "D2", 0),
    score_row("S1", "D3", 0),
    score_row("S2", "D1", 0),
    score_row("S2", "D2", 1),
    score_row("S3", "D1", 59),
    score_row("S3", "D2", 0)
  ))
  coverage <- data.frame(
    test_id = "TEST", n_legal_universe = 9,
    stringsAsFactors = FALSE
  )
  legal <- getFromNamespace(".x_legal_partners", test_pkg_name())(
    c("S1", "S2", "S3"), c("D1", "D2", "D3")
  )
  bound <- matrix(
    0, 1L, 6L,
    dimnames = list("TEST", c("S1", "S2", "S3", "D1", "D2", "D3"))
  )
  bound[1L, "S2"] <- 0
  bound[1L, "S3"] <- 70
  bound[1L, "D3"] <- 70
  bounded <- getFromNamespace(".x_verify_block", test_pkg_name())(
    bound = bound,
    results = scored$results,
    coverage = coverage,
    sire_ids = c("S1", "S2", "S3"),
    dam_ids = c("D1", "D2", "D3"),
    legal = legal,
    tau_pair_gap = log(10),
    observed_markers = 20L,
    expand = 1L,
    parent_ids = c("S1", "S2", "S3", "D1", "D2", "D3")
  )
  row <- bounded$table
  # S2 and S3 each still owe one dam; D3 owes two sires. The earlier check
  # reported 0 omitted parents on both sides because every parent was seen.
  expect_identical(row$n_scored, 7L)
  expect_identical(row$n_unscored, 2)
  expect_identical(row$n_open_sire, 2L)
  expect_identical(row$n_open_dam, 1L)
  expect_equal(row$omitted_upper_log_bf, 70)
  expect_gt(row$omitted_upper_log_bf, row$top_log_bf)
  expect_false(row$top1_proven)
  expect_false(row$certified)
  # The open parents with the largest bounds are promoted first; S2 is open
  # but ranks behind S3.
  expect_identical(bounded$ranked_sire[[1L]]$parent_id, "S3")
  expect_identical(bounded$ranked_dam[[1L]]$parent_id, "D3")
})

test_that("a non-finite bound is never treated as exclusion", {
  row <- x_verify_one(
    values = c(10, 5),
    sire_id = c("s1", "s2"),
    dam_id = c("d1", "d2"),
    bound_open_sire = NA_real_,
    bound_open_dam = numeric(0),
    c0 = 3,
    n_observed = 5L,
    tau_pair_gap = log(10)
  )
  expect_identical(row$n_unboundable_open, 1L)
  expect_identical(row$omitted_upper_log_bf, Inf)
  expect_false(row$top1_proven)
  expect_false(row$certified)
  expect_true(row$needs_expansion)

  # A zero background arises when the frequency is zero and the emission is
  # exact: the observed child genotype has no probability under the formal
  # background. The bound must be NA, not a large negative number.
  genotype <- matrix(
    c(0, 1),
    nrow = 2L,
    dimnames = list(c("PARENT", "CHILD"), "m1")
  )
  bound <- x_parent_bounds(
    genotype = genotype,
    parent_ids = "PARENT",
    test_ids = "CHILD",
    error_rate = 0,
    population_af = 0
  )
  expect_true(is.na(bound["CHILD", "PARENT"]))
})

test_that("an exact scan is certified without expansion", {
  genotype <- make_po_counterexample()
  scan <- do.call(x_sparse_scan, c(
    counterexample_arguments(genotype),
    list(
      settings = list(top = 20L, slack = 1, batch = 512L),
      verify_settings = list(expand = 2L, max_rounds = 2L, max_pairs = 100),
      tau_pair_gap = log(10)
    )
  ))
  verification <- scan$verification[1L, ]
  expect_identical(verification$n_scored, 13L)
  expect_identical(verification$n_legal_universe, 13)
  expect_identical(verification$n_unscored, 0)
  expect_identical(verification$exact, TRUE)
  expect_true(verification$certified)
  expect_identical(nrow(scan$expanded), 0L)
})

test_that("the omission check does not depend on the test batch size", {
  genotype <- make_po_counterexample()
  arguments <- counterexample_arguments(genotype)
  screen <- getFromNamespace(".x_screen", test_pkg_name())(
    genotype = genotype,
    sire_ids = arguments$sire_ids,
    dam_ids = arguments$dam_ids,
    test_ids = arguments$test_ids,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R",
    settings = list(top = 10L, slack = 1, batch = 512L)
  )
  plan <- getFromNamespace(".x_pair_tasks", test_pkg_name())(
    retained = screen$retained,
    test_ids = arguments$test_ids,
    sire_ids = arguments$sire_ids,
    dam_ids = arguments$dam_ids
  )
  scored <- x_score_tasks(
    genotype = genotype,
    tasks = plan$tasks,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R"
  )
  parent_ids <- unique(c(arguments$sire_ids, arguments$dam_ids))
  common <- list(
    genotype = genotype,
    parent_ids = parent_ids,
    scored = scored,
    coverage = plan$coverage,
    sire_ids = arguments$sire_ids,
    dam_ids = arguments$dam_ids,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    tau_pair_gap = log(10),
    expand = 4L
  )
  whole <- do.call(x_verify_omissions, c(common, list(batch = 512L)))
  split <- do.call(x_verify_omissions, c(common, list(batch = 1L)))
  expect_identical(whole$table, split$table)
  expect_identical(whole$ranked_sire, split$ranked_sire)
  expect_identical(whole$ranked_dam, split$ranked_dam)
})

test_that("a fully scored universe needs no open parent to certify", {
  row <- x_verify_one(
    values = c(10, 5),
    sire_id = c("s1", "s2"),
    dam_id = c("d1", "d2"),
    bound_open_sire = numeric(0),
    bound_open_dam = numeric(0),
    c0 = 2,
    n_observed = 5L,
    tau_pair_gap = log(10)
  )
  expect_identical(row$n_unscored, 0)
  expect_identical(row$n_open_sire, 0L)
  expect_identical(row$n_open_dam, 0L)
  expect_identical(row$omitted_upper_log_bf, -Inf)
  expect_true(row$top1_proven)
  expect_identical(row$exact, TRUE)
  expect_true(row$certified)
})

test_that("the certificate applies the chosen multiplicity correction", {
  # All three legal pairs are scored, so the correction is the only thing
  # that moves between the two calls.
  arguments <- list(
    values = c(10, 6.9, 5),
    sire_id = c("s1", "s2", "s3"),
    dam_id = c("d1", "d2", "d3"),
    bound_open_sire = numeric(0),
    bound_open_dam = numeric(0),
    c0 = 3,
    n_observed = 5L,
    tau_pair_gap = log(10)
  )
  corrected <- do.call(
    x_verify_one,
    c(arguments, list(multiplicity_correction = "none"))
  )
  # The denominator still names the legal universe; only the penalty changes.
  expect_identical(corrected$multiplicity_denominator, 3)
  expect_identical(corrected$multiplicity_penalty, 0)
  expect_equal(
    corrected$corrected_lower_log_bf,
    corrected$pair_gap_lower_log_bf
  )
  expect_true(corrected$exact)
  expect_true(corrected$pass_proven)
  expect_true(corrected$certified)
  # Without the correction this same cell fails: the published pair gap and
  # the certificate must not disagree about which penalty was applied.
  uncorrected <- do.call(x_verify_one, arguments)
  expect_equal(uncorrected$multiplicity_penalty, log(3))
  expect_true(uncorrected$exact)
  expect_false(uncorrected$pass_proven)
  expect_true(uncorrected$fail_proven)
  expect_true(uncorrected$certified)
})

test_that("only an exact scan is published as covered", {
  verification <- data.frame(
    test_id = c("exact_row", "open_row", "empty_row"),
    n_legal_universe = c(28, 28, 0),
    certified = c(TRUE, FALSE, TRUE),
    exact = c(TRUE, FALSE, TRUE),
    top1_proven = c(TRUE, FALSE, FALSE),
    pass_proven = c(TRUE, FALSE, FALSE),
    fail_proven = c(FALSE, FALSE, FALSE),
    multiplicity_penalty = c(log(28), log(28), NA_real_),
    top_log_bf = c(10, 10, NA_real_),
    second_log_bf = c(-Inf, 9, -Inf),
    pair_gap_exact_log_bf = c(Inf, 1, NA_real_),
    pair_gap_lower_log_bf = c(Inf, -Inf, NA_real_),
    corrected_lower_log_bf = c(Inf, -Inf, NA_real_),
    corrected_upper_log_bf = c(Inf, 1 - log(28), NA_real_),
    omitted_upper_log_bf = c(-Inf, Inf, NA_real_),
    incomplete_reason = c("certified", "budget_exhausted", ""),
    top_sire_id = c("s1", "s1", NA_character_),
    top_dam_id = c("d1", "d1", NA_character_),
    stringsAsFactors = FALSE
  )
  competition <- list(cross = list(
    x_ids = "X1",
    coverage = data.frame(
      test_id = verification$test_id,
      n_scored = c(28L, 2L, 0L),
      n_retained_sire = c(1L, 1L, 0L),
      n_retained_dam = c(1L, 1L, 0L),
      stringsAsFactors = FALSE
    ),
    screen = list(params = list(
      n_markers = 10L,
      screen_top = 1L,
      screen_slack = 0
    )),
    verification = verification
  ))
  assignment <- data.frame(
    individual_id = verification$test_id,
    stringsAsFactors = FALSE
  )
  certificate <- x_scope_certificate(competition, assignment$individual_id)
  out <- x_scope_annotate(
    assignment = assignment,
    cross_competition = competition,
    blocked = c(FALSE, TRUE, FALSE),
    pool_blocked = c(FALSE, FALSE, FALSE),
    certificate = certificate
  )
  # An unfinished scan is not covered, whatever its omission bound says. The
  # empty universe has nothing to scan and stays covered.
  expect_identical(
    out$x_search_incomplete,
    c(FALSE, TRUE, FALSE)
  )
  expect_identical(out$x_search_certified, c(TRUE, FALSE, TRUE))
  expect_identical(out$x_search_exact, c(TRUE, FALSE, TRUE))
  expect_identical(out$x_search_top1_proven, c(TRUE, FALSE, FALSE))
  # Coverage and certification are the same event under exact-only
  # certification; the retained flag never disagrees with the pair.
  expect_identical(
    out$x_search_pair_gap_incomplete,
    c(FALSE, FALSE, FALSE)
  )
  expect_identical(
    out$x_search_stop_reason,
    c("certified", "budget_exhausted", "no_legal_universe")
  )
})

test_that("an uncertified X row never publishes a bare reject reason", {
  open_gap <- list(
    top1_proven = TRUE, certified = FALSE, exact = FALSE,
    pass_proven = FALSE, fail_proven = FALSE
  )
  verdict <- x_screened_verdict(
    open_gap, 1L, top = 10, second = -Inf, penalty = log(28),
    tokens = character(0)
  )
  expect_identical(verdict$tokens, "parent_pair_gap_unproven")
  expect_false(verdict$clean)
  expect_true(verdict$proven_top)

  open_top <- list(
    top1_proven = FALSE, certified = FALSE, exact = FALSE,
    pass_proven = FALSE, fail_proven = FALSE
  )
  verdict <- x_screened_verdict(
    open_top, 1L, top = 10, second = 9, penalty = log(28),
    tokens = character(0)
  )
  expect_identical(verdict$tokens, "x_search_incomplete")
  expect_false(verdict$clean)
})
