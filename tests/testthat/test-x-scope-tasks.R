testthat::skip_on_cran()
# Design section 4.6.5: the sparse (test, sire, dam) tasks, their connection
# to the block skeleton, and the separation of the legal universe from the
# scored pairs.

x_pair_tasks <- getFromNamespace(".x_pair_tasks", test_pkg_name())
x_score_tasks <- getFromNamespace(".x_score_tasks", test_pkg_name())
x_sparse_scan <- getFromNamespace(".x_sparse_scan", test_pkg_name())
pair_key <- getFromNamespace(".reg_parent_pair_key", test_pkg_name())
score_registered <- getFromNamespace(
  ".score_registered_crosses",
  test_pkg_name()
)
block_columns <- getFromNamespace(".cross_block_columns", test_pkg_name())
block_fixed <- getFromNamespace(".cross_block_fixed_bytes", test_pkg_name())
bounded_column <- getFromNamespace(".bounded_column_bytes", test_pkg_name())
block_safety <- getFromNamespace(".cross_block_safety", test_pkg_name())

sire_pool <- paste0("S", 1:4)
dam_pool <- paste0("D", 1:3)
task_tests <- paste0("T", 1:2)

make_task_fixture <- function(n_marker = 60L) {
  ids <- c(sire_pool, dam_pool, task_tests)
  set.seed(20261020)
  genotype <- matrix(
    NA_real_,
    nrow = length(ids), ncol = n_marker,
    dimnames = list(ids, paste0("m", seq_len(n_marker)))
  )
  genotype[] <- sample(0:2, length(genotype), replace = TRUE)
  # Structural rows so a pair's score depends on both sides.
  genotype["S1", ] <- 0
  genotype["S2", ] <- 2
  genotype["S3", ] <- rep(c(0, 2), length.out = n_marker)
  genotype["S4", ] <- rep(c(0, 1, 2), length.out = n_marker)
  genotype["D1", ] <- 0
  genotype["D2", ] <- 2
  genotype["D3", ] <- rep(c(2, 0), length.out = n_marker)
  genotype["T1", ] <- (genotype["S2", ] + genotype["D2", ]) / 2
  genotype["T2", ] <- (genotype["S3", ] + genotype["D3", ]) / 2
  genotype
}

make_retained <- function() {
  data.frame(
    test_id = c(
      "T1", "T1", "T1", "T1",
      "T2", "T2", "T2", "T2"
    ),
    role = c(
      "sire", "sire", "dam", "dam",
      "sire", "sire", "dam", "dam"
    ),
    parent_id = c(
      "S1", "S2", "D1", "D2",
      "S3", "S4", "D2", "D3"
    ),
    score = c(-1, -2, -1, -3, -1, -2, -1, -3),
    rank = c(1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L),
    reason = rep("first_round", 8L),
    stringsAsFactors = FALSE
  )
}

registered_fixture <- data.frame(
  sire_id = c("S1", "S9"),
  dam_id = c("D1", NA_character_),
  stringsAsFactors = FALSE
)

score_arguments <- function(genotype) {
  list(
    error_rate = rep(0.01, ncol(genotype)),
    population_af = rep(0.4, ncol(genotype))
  )
}

test_that("each test keeps only its own retained pairs", {
  genotype <- make_task_fixture()
  plan <- x_pair_tasks(
    retained = make_retained(),
    test_ids = task_tests,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    registered = registered_fixture
  )
  tasks <- plan$tasks
  expect_identical(
    names(tasks),
    c("test_id", "sire_id", "dam_id", "proposed_family_id")
  )
  first <- tasks[tasks$test_id == "T1", ]
  second <- tasks[tasks$test_id == "T2", ]
  # T1 retains S1, S2 and D1, D2; S1 x D1 is a registered pair.
  expect_setequal(
    paste(first$sire_id, first$dam_id),
    c("S1 D2", "S2 D1", "S2 D2")
  )
  # T2 retains S3, S4 and D2, D3; neither S1 nor S2 appears.
  expect_setequal(
    paste(second$sire_id, second$dam_id),
    c("S3 D2", "S3 D3", "S4 D2", "S4 D3")
  )
  expect_false(any(tasks$test_id == "T1" & tasks$sire_id %in% c("S3", "S4")))
  expect_false(any(tasks$test_id == "T2" & tasks$sire_id %in% c("S1", "S2")))
  expect_identical(
    tasks$proposed_family_id,
    paste0("VIRTUAL:", pair_key(tasks$sire_id, tasks$dam_id))
  )
  # A pair may serve several individuals; within one test it appears once.
  per_test <- split(tasks$proposed_family_id, tasks$test_id)
  expect_true(all(vapply(per_test, anyDuplicated, integer(1)) == 0L))
})

test_that("the legal universe stays the full pool product", {
  genotype <- make_task_fixture()
  plan <- x_pair_tasks(
    retained = make_retained(),
    test_ids = task_tests,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    registered = registered_fixture
  )
  coverage <- plan$coverage
  # 4 x 3 pairs, one of them registered; no ID is in both pools.
  expect_equal(unique(coverage$n_legal_universe), 11)
  expect_identical(nrow(coverage), 2L)
  expect_identical(coverage$n_retained_sire, c(2L, 2L))
  expect_identical(coverage$n_retained_dam, c(2L, 2L))
  expect_identical(coverage$n_pair_retained, c(4L, 4L))
  expect_identical(coverage$n_registered, c(1L, 0L))
  expect_identical(coverage$n_scored, c(3L, 4L))
  expect_identical(sum(coverage$n_scored), nrow(plan$tasks))
  # The scored count is strictly smaller than the universe, and the universe
  # does not shrink with the retained set.
  expect_true(all(coverage$n_scored < coverage$n_legal_universe))
})

test_that("same-ID and registered pairs leave the task table", {
  retained <- data.frame(
    test_id = "T1",
    role = c("sire", "sire", "dam", "dam"),
    parent_id = c("A", "B", "A", "C"),
    stringsAsFactors = FALSE
  )
  plan <- x_pair_tasks(
    retained = retained,
    test_ids = "T1",
    sire_ids = c("A", "B"),
    dam_ids = c("A", "C"),
    registered = data.frame(sire_id = "B", dam_id = "C")
  )
  # A x A is the same individual and B x C is registered; B x A and A x C
  # remain. A is a dam as well as a sire, so B x A is a real cross.
  expect_identical(plan$tasks$sire_id, c("B", "A"))
  expect_identical(plan$tasks$dam_id, c("A", "C"))
  # 2 x 2 pairs, one same-ID and one registered pair.
  expect_equal(plan$coverage$n_legal_universe, 2)
  expect_identical(plan$coverage$n_same_id, 1L)
  expect_identical(plan$coverage$n_registered, 1L)
  expect_identical(plan$coverage$n_scored, 2L)
})

test_that("the sparse scores match the full scan cell for cell", {
  genotype <- make_task_fixture()
  arguments <- score_arguments(genotype)
  plan <- x_pair_tasks(
    retained = make_retained(),
    test_ids = task_tests,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    registered = registered_fixture
  )
  all_pairs <- expand.grid(
    sire_id = sire_pool,
    dam_id = dam_pool,
    stringsAsFactors = FALSE
  )
  all_pairs <- all_pairs[all_pairs$sire_id != all_pairs$dam_id, , drop = FALSE]
  full_candidates <- data.frame(
    proposed_family_id = paste0(
      "VIRTUAL:",
      pair_key(all_pairs$sire_id, all_pairs$dam_id)
    ),
    sire_id = all_pairs$sire_id,
    dam_id = all_pairs$dam_id,
    stringsAsFactors = FALSE
  )
  for (backend in c("R", "cpp")) {
    if (backend == "cpp" && !is.loaded(
      "family_predictive_scores_cpp",
      PACKAGE = test_pkg_name()
    )) {
      next
    }
    full <- score_registered(
      genotype = genotype,
      candidates = full_candidates,
      test_ids = task_tests,
      error_rate = arguments$error_rate,
      population_af = arguments$population_af,
      backend = backend
    )
    sparse <- x_score_tasks(
      genotype = genotype,
      tasks = plan$tasks,
      error_rate = arguments$error_rate,
      population_af = arguments$population_af,
      backend = backend
    )
    expect_identical(
      names(sparse$results),
      c(
        "test_id", "sire_id", "dam_id", "proposed_family_id",
        "log_bf", "loglik", "paternal_half_sib_loglik",
        "maternal_half_sib_loglik", "effective",
        "relationship_effective", "conflict", "conflict_effective"
      )
    )
    expect_gte(length(unique(sparse$results$log_bf)), 3L)
    cells <- cbind(
      sparse$results$test_id,
      sparse$results$proposed_family_id
    )
    for (output in c(
      "log_bf", "loglik", "paternal_half_sib_loglik",
      "maternal_half_sib_loglik"
    )) {
      expect_identical(
        sparse$results[[output]],
        unname(full[[output]][cells])
      )
    }
    for (output in c(
      "effective", "relationship_effective", "conflict",
      "conflict_effective"
    )) {
      expect_identical(
        sparse$results[[output]],
        unname(full[[output]][cells])
      )
    }
  }
})

test_that("the block budget splits one test's pairs without moving a value", {
  genotype <- make_task_fixture()
  arguments <- score_arguments(genotype)
  plan <- x_pair_tasks(
    retained = make_retained(),
    test_ids = task_tests,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    registered = registered_fixture
  )
  fixed <- block_fixed(
    n_test = 1L,
    n_marker = ncol(genotype),
    backend = "R"
  )
  per_column <- bounded_column(n_test = 1L, n_marker = ncol(genotype))
  # Keep the fixed cost as it is and leave room for exactly two columns inside
  # the part of the budget the safety margin does not hold back.
  budget <- ceiling(fixed + (2 * per_column) / (1 - block_safety()) + 1)
  planned <- block_columns(
    n_candidates = 4L,
    n_test = 1L,
    n_marker = ncol(genotype),
    cross_block_bytes = budget,
    backend = "R",
    layout = "bounded"
  )
  expect_identical(planned$block_columns, 2L)
  whole <- x_score_tasks(
    genotype = genotype,
    tasks = plan$tasks,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R"
  )
  split <- x_score_tasks(
    genotype = genotype,
    tasks = plan$tasks,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R",
    cross_block_bytes = budget
  )
  expect_true(all(split$blocks$n_columns <= 2L))
  expect_gt(nrow(split$blocks), nrow(whole$blocks))
  expect_identical(split$results, whole$results)
})

test_that("skipping the conflict kernel leaves the score columns equal", {
  genotype <- make_task_fixture()
  arguments <- score_arguments(genotype)
  plan <- x_pair_tasks(
    retained = make_retained(),
    test_ids = task_tests,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    registered = registered_fixture
  )
  scored <- x_score_tasks(
    genotype = genotype,
    tasks = plan$tasks,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R"
  )
  skipped <- x_score_tasks(
    genotype = genotype,
    tasks = plan$tasks,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R",
    skip_conflict = TRUE
  )
  expect_identical(skipped$results$log_bf, scored$results$log_bf)
  expect_true(all(is.na(skipped$results$conflict)))
  expect_true(all(is.na(skipped$results$conflict_effective)))
  expect_false(anyNA(scored$results$conflict))
})

test_that("a repeated task or an unknown individual is refused", {
  genotype <- make_task_fixture()
  arguments <- score_arguments(genotype)
  plan <- x_pair_tasks(
    retained = make_retained(),
    test_ids = task_tests,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    registered = registered_fixture
  )
  repeated <- rbind(plan$tasks, plan$tasks[1L, ])
  expect_error(
    x_score_tasks(
      genotype = genotype,
      tasks = repeated,
      error_rate = arguments$error_rate,
      population_af = arguments$population_af,
      backend = "R"
    ),
    "repeats"
  )
  unknown <- plan$tasks
  unknown$dam_id[[1L]] <- "NOT_IN_MATRIX"
  expect_error(
    x_score_tasks(
      genotype = genotype,
      tasks = unknown,
      error_rate = arguments$error_rate,
      population_af = arguments$population_af,
      backend = "R"
    ),
    "not found"
  )
})

test_that("an empty task table returns the empty schema", {
  genotype <- make_task_fixture()
  arguments <- score_arguments(genotype)
  empty <- x_score_tasks(
    genotype = genotype,
    tasks = getFromNamespace(".x_task_empty", test_pkg_name())(),
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R"
  )
  expect_identical(nrow(empty$results), 0L)
  expect_identical(nrow(empty$blocks), 0L)
  expect_identical(empty$n_tasks, 0L)
  expect_identical(empty$backend_used, "R")
  expect_identical(
    names(empty$results),
    c(
      "test_id", "sire_id", "dam_id", "proposed_family_id",
      "log_bf", "loglik", "paternal_half_sib_loglik",
      "maternal_half_sib_loglik", "effective",
      "relationship_effective", "conflict", "conflict_effective"
    )
  )
})

test_that("the screened pipeline scores exactly the planned pairs", {
  genotype <- make_task_fixture()
  arguments <- score_arguments(genotype)
  scan <- x_sparse_scan(
    genotype = genotype,
    sire_ids = sire_pool,
    dam_ids = dam_pool,
    test_ids = task_tests,
    error_rate = arguments$error_rate,
    population_af = arguments$population_af,
    backend = "R",
    settings = list(top = 2L, slack = 0, batch = 1L),
    verify_settings = list(expand = 0L, max_rounds = 0L, max_pairs = 0),
    registered = registered_fixture
  )
  expect_identical(scan$scored$n_tasks, nrow(scan$tasks))
  expect_identical(
    scan$scored$results[, c("test_id", "sire_id", "dam_id")],
    scan$tasks[, c("test_id", "sire_id", "dam_id")]
  )
  expect_identical(
    sum(scan$coverage$n_scored),
    nrow(scan$scored$results)
  )
  # Every scored parent is in that test's retained rows; nothing is added by
  # scoring and nothing retained is dropped for another individual.
  for (row in seq_len(nrow(scan$tasks))) {
    kept <- scan$screen$retained[
      scan$screen$retained$test_id == scan$tasks$test_id[[row]],
    ]
    expect_true(scan$tasks$sire_id[[row]] %in% kept$parent_id[kept$role == "sire"])
    expect_true(scan$tasks$dam_id[[row]] %in% kept$parent_id[kept$role == "dam"])
  }
})
