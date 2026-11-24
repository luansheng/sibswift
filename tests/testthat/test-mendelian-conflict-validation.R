# Input validation on the Mendelian-conflict path.
#
# `mendelian_conflict()` validated the parents object twice (once directly and
# once inside `.align_parents_to_markers()`), and the block loop re-validated
# the whole genotype matrix for every block even though the loop had received
# one already. The repetition is removed at the sources named below; these
# tests pin the checks it must not have removed.

conflict_fixture <- function() {
  genotype <- rbind(
    S1 = c(0, 1, 2, 1, 0, 2),
    D1 = c(1, 1, 0, 2, 0, 1),
    S2 = c(2, 0, 1, 1, 2, 0),
    D2 = c(0, 2, 1, 0, 2, 1),
    T1 = c(0, 1, 1, 1, 0, 2),
    T2 = c(2, 0, 0, 1, 2, 0)
  )
  colnames(genotype) <- paste0("m", seq_len(ncol(genotype)))
  list(
    genotype = genotype,
    candidates = data.frame(
      proposed_family_id = c("F1", "F2"),
      sire_id = c("S1", "S2"),
      dam_id = c("D1", "D2"),
      stringsAsFactors = FALSE
    )
  )
}

conflict_parents <- function(genotype) {
  entry <- function(family_id, sire_id, dam_id) {
    list(
      family_id = family_id,
      sire_id = sire_id,
      dam_id = dam_id,
      sire_geno = genotype[sire_id, ],
      dam_geno = genotype[dam_id, ]
    )
  }
  parents <- list(
    F1 = entry("F1", "S1", "D1"),
    F2 = entry("F2", "S2", "D2")
  )
  class(parents) <- "sibswift_parents"
  parents
}

test_that("the public entry still validates the genotype matrix", {
  fixture <- conflict_fixture()
  parents <- conflict_parents(fixture$genotype)

  bad_value <- fixture$genotype
  bad_value["T1", "m3"] <- 5
  expect_error(
    mendelian_conflict(bad_value, parents, test_ids = "T1", backend = "R"),
    "must use dosage encoding 0/1/2/NA",
    fixed = TRUE
  )

  no_row_names <- unname(fixture$genotype)
  colnames(no_row_names) <- colnames(fixture$genotype)
  expect_error(
    mendelian_conflict(no_row_names, parents, test_ids = "T1", backend = "R"),
    "must have unique, non-missing row names",
    fixed = TRUE
  )

  duplicated_rows <- fixture$genotype
  rownames(duplicated_rows)[[2L]] <- rownames(duplicated_rows)[[1L]]
  expect_error(
    mendelian_conflict(duplicated_rows, parents, test_ids = "T1", backend = "R"),
    "must have unique, non-missing row names",
    fixed = TRUE
  )
})

test_that("the public entry still validates the parents object", {
  fixture <- conflict_fixture()
  incomplete <- list(F1 = list(
    family_id = "F1",
    sire_id = "S1",
    dam_id = "D1",
    sire_geno = fixture$genotype["S1", ]
  ))
  expect_error(
    mendelian_conflict(
      fixture$genotype, incomplete, test_ids = "T1", backend = "R"
    ),
    "must contain the required fields",
    fixed = TRUE
  )
})

test_that("the block loop validates its input once, before any block runs", {
  run <- getFromNamespace(".run_cross_blocks", test_pkg_name())
  fixture <- conflict_fixture()
  call <- function(genotype, skip_conflict = TRUE, genotype_checked = FALSE) {
    run(
      genotype = genotype,
      candidates = fixture$candidates,
      test_ids = c("T1", "T2"),
      error_rate = rep(0.01, 6),
      population_af = rep(0.5, 6),
      backend = "R",
      skip_conflict = skip_conflict,
      genotype_checked = genotype_checked
    )
  }

  # `skip_conflict = TRUE` never calls `mendelian_conflict()`, so the only
  # check left on this route is the entry scan. A bad test row must not pass.
  bad_test_row <- fixture$genotype
  bad_test_row["T1", "m3"] <- 5
  expect_error(call(bad_test_row), "must use dosage encoding 0/1/2/NA",
    fixed = TRUE
  )

  # The same applies to a candidate parent row: blocks score it, and the entry
  # scan is what reads it now.
  bad_parent_row <- fixture$genotype
  bad_parent_row["S1", "m2"] <- 1.5
  expect_error(call(bad_parent_row), "must use dosage encoding 0/1/2/NA",
    fixed = TRUE
  )

  # The entry scan covers the whole matrix, including a row that is neither a
  # test individual nor a candidate parent and therefore reaches no block.
  bad_unused_row <- rbind(fixture$genotype, X1 = c(0, 0, 0, 0, 0, 0))
  bad_unused_row["X1", "m6"] <- -1
  expect_error(call(bad_unused_row), "must use dosage encoding 0/1/2/NA",
    fixed = TRUE
  )

  expect_no_error(call(fixture$genotype))
  expect_no_error(call(fixture$genotype, skip_conflict = FALSE))

  # `genotype_checked = TRUE` is the one escape hatch, and it hands the check
  # to the caller: the same matrix that fails above passes here. Only
  # `.x_score_tasks()`, which validated this object at its own entry,
  # passes it; a caller that has not validated must leave it at the default.
  expect_no_error(
    call(bad_unused_row, skip_conflict = TRUE, genotype_checked = TRUE)
  )
})

test_that("the runner's default keeps the entry scan", {
  run <- getFromNamespace(".run_cross_blocks", test_pkg_name())
  fixture <- conflict_fixture()
  bad_unused_row <- rbind(fixture$genotype, X1 = c(0, 0, 0, 0, 0, 0))
  bad_unused_row["X1", "m6"] <- -1

  # Every call in the test above names `genotype_checked`; this one leaves it
  # out, so a default flipped to TRUE would let the bad row through.
  expect_error(
    run(
      genotype = bad_unused_row,
      candidates = fixture$candidates,
      test_ids = c("T1", "T2"),
      error_rate = rep(0.01, 6),
      population_af = rep(0.5, 6),
      backend = "R",
      skip_conflict = TRUE
    ),
    "must use dosage encoding 0/1/2/NA",
    fixed = TRUE
  )
})

test_that("the X scoring entry validates the matrix it marks as checked", {
  x_score_tasks <- getFromNamespace(".x_score_tasks", test_pkg_name())
  genotype <- rbind(
    S1 = c(0, 1, 2),
    D1 = c(1, 0, 2),
    T1 = c(0, 1, 2),
    X1 = c(2, 1, 0)
  )
  colnames(genotype) <- c("m1", "m2", "m3")
  tasks <- data.frame(
    test_id = "T1", sire_id = "S1", dam_id = "D1",
    proposed_family_id = "F1", stringsAsFactors = FALSE
  )
  score <- function(matrix) {
    x_score_tasks(
      genotype = matrix,
      tasks = tasks,
      error_rate = rep(0.01, 3),
      population_af = rep(0.5, 3),
      backend = "R"
    )
  }

  # This function tells the runner the matrix has been checked already; the
  # check it refers to is its own entry scan. Without that scan, a duplicate
  # row name or a bad value on a row no task reads would go through.
  duplicate <- genotype
  rownames(duplicate)[[4L]] <- "S1"
  expect_error(
    score(duplicate),
    "must have unique, non-missing row names",
    fixed = TRUE
  )
  bad_row <- genotype
  bad_row["X1", "m2"] <- 5
  expect_error(score(bad_row), "must use dosage encoding 0/1/2/NA", fixed = TRUE)
})

test_that("the prepared entry returns the same conflict matrix", {
  prepared <- getFromNamespace(".conflict_prepared", test_pkg_name())
  fixture <- conflict_fixture()
  fixture$genotype["T1", "m2"] <- NA
  fixture$genotype["S1", "m4"] <- NA
  parents <- conflict_parents(fixture$genotype)

  expected <- mendelian_conflict(
    fixture$genotype, parents, test_ids = c("T1", "T2"), backend = "R"
  )
  observed <- prepared(
    fixture$genotype, parents, test_ids = c("T1", "T2"), backend = "R"
  )
  expect_identical(observed, expected)
  expect_identical(
    attr(observed, "effective_marker_count"),
    attr(expected, "effective_marker_count")
  )
})

test_that("the provisional pair rate equals the full-matrix call", {
  pair_rate <- getFromNamespace(".pair_conflict_rate", test_pkg_name())
  fixture <- conflict_fixture()
  fixture$genotype["T1", "m2"] <- NA
  fixture$genotype["S1", "m4"] <- NA
  parents <- conflict_parents(fixture$genotype)

  for (backend in c("R", "cpp")) {
    if (backend == "cpp" &&
      !is.loaded("mendelian_conflict_cpp", PACKAGE = test_pkg_name())) {
      next
    }
    full <- mendelian_conflict(
      fixture$genotype,
      parents["F1"],
      test_ids = "T1",
      backend = backend
    )["T1", "F1"]
    observed <- pair_rate(
      genotype = fixture$genotype,
      sire_id = "S1",
      dam_id = "D1",
      test_id = "T1",
      backend = backend
    )
    expect_identical(observed, unname(full), info = backend)
  }

  # A test ID outside the matrix keeps the public entry's error.
  expect_error(
    pair_rate(fixture$genotype, "S1", "D1", "NOPE", "R"),
    "Test individuals not found in genotype matrix",
    fixed = TRUE
  )
})
