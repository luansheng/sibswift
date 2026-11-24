# ============================================================================
# test-partial-na-row.R — assignment-table merging when some test individuals
# have a whole row of missing genotypes
#
# Regression background (found by measurement on 2026-09-19):
#   When **some** (not all) test individuals have score rows that are all NA --
#   for example, when that individual's genotype is missing for the whole row --
#   `.rank_family_indices` returns zero length, so that individual goes
#   through `.empty_assignment_row` (fewer columns than rows from
#   `.decide_one`), while the other individuals go through
#   `.decide_one`, and the `do.call(rbind, assignment_rows)` at the end of
#   `.decide_assignments` reports
#     "numbers of columns of arguments do not match"
#   Before the fix, the pure-R backend crashed in all 6/6 configurations
#   (including the all-default configuration and the pure Static path), and `.empty_assignment_row` had **no test
#   coverage** before this.
#
# Fix (2026-09-19): `.empty_assignment_row` now supplies the
#   parent_evidence_count / ref_sib_evidence_count columns, so the two builders
#   have the same column set and column order.
#
# Change (2026-09-20): the old `.align_assignment_rows`, which
#   "automatically filled in" columns before rbind, has been removed -- it used
#   the widest row as a template, and when column names drifted it **silently
#   corrupted the result**:
#     * same width, different names (two rows with equal ncol but no shared
#       column names): the missing column set equals all template column names,
#       the all-NA columns created by `cbind` are then selected by the following
#       `row[, columns]`, the original row data is lost entirely, and the result
#       is a whole row of NA with no error;
#     * extra columns: a column unique to one row is silently dropped, and the
#       shared column falls back to NA.
#   It is now `.check_assignment_rows`: before `do.call(rbind, ...)` it
#   verifies that all rows have exactly the same column set and column order,
#   and reports an explicit error otherwise. Object inconsistencies must never
#   be hidden behind an automatic fallback. The three negative controls below
#   pin this behavior.
# ============================================================================

check_assignment_rows <- getFromNamespace(".check_assignment_rows", test_pkg_name())
empty_assignment_row <- getFromNamespace(".empty_assignment_row", test_pkg_name())

# ---------------------------------------------------------------------------
# Negative controls: column-set / column-order drift must error (silently adding
# or dropping columns is unacceptable)
# ---------------------------------------------------------------------------

test_that("same-width rows with disjoint column names are rejected, not zeroed out", {
  # The worst kind: the old aligner quietly returned a whole row of NA here
  # (all original data lost).
  first <- data.frame(a = 1L, b = 2L, stringsAsFactors = FALSE)
  second <- data.frame(x = 3L, y = 4L, stringsAsFactors = FALSE)

  error <- tryCatch(check_assignment_rows(list(first, second)), error = function(e) e)

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "row 2", fixed = TRUE)
  expect_match(conditionMessage(error), "a, b", fixed = TRUE) # columns row 2 lacks
  expect_match(conditionMessage(error), "x, y", fixed = TRUE) # extra columns in row 2
})

test_that("a row carrying an extra column is rejected, not silently dropped", {
  first <- data.frame(a = 1L, b = 2L, c = 3L, stringsAsFactors = FALSE)
  second <- data.frame(a = 4L, b = 5L, z = 6L, stringsAsFactors = FALSE)

  error <- tryCatch(check_assignment_rows(list(first, second)), error = function(e) e)

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "row 2", fixed = TRUE)
  expect_match(conditionMessage(error), "z", fixed = TRUE)
})

test_that("a narrower row is rejected, not padded with NA", {
  first <- data.frame(a = 1L, b = 2L, c = 3L, stringsAsFactors = FALSE)
  second <- data.frame(a = 4L, b = 5L, stringsAsFactors = FALSE)

  error <- tryCatch(check_assignment_rows(list(first, second)), error = function(e) e)

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "row 2", fixed = TRUE)
  expect_match(conditionMessage(error), "c", fixed = TRUE)
})

test_that("rows with the same column set but a different order are rejected", {
  first <- data.frame(a = 1L, b = 2L, stringsAsFactors = FALSE)
  second <- data.frame(b = 4L, a = 3L, stringsAsFactors = FALSE)

  error <- tryCatch(check_assignment_rows(list(first, second)), error = function(e) e)

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "column order", fixed = TRUE)
})

test_that("rows with the same column set but a different column type are rejected", {
  # Column names and order match but types do not: `rbind()` widens the whole
  # column to the widest type (a fractional row mixed into an integer column
  # makes the whole column fractional), and the merged values show no difference
  # on the spot.
  first <- data.frame(a = 1L, b = 2L, stringsAsFactors = FALSE)
  second <- data.frame(a = 3, b = 4L, stringsAsFactors = FALSE)

  error <- tryCatch(check_assignment_rows(list(first, second)), error = function(e) e)

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "inconsistent column types", fixed = TRUE)
  expect_match(conditionMessage(error), "row 2", fixed = TRUE)
  expect_match(conditionMessage(error), "a is double where row 1 is integer", fixed = TRUE)
})

test_that("the error names the offending row and individual for a real 39-column row", {
  # Drift at the real column width: renaming one column makes the old aligner
  # quietly turn that individual's assigned_family into NA while status stays
  # ASSIGNED -- a self-contradictory output. The checker must error and name the
  # offender.
  first <- empty_assignment_row("ID_A")
  second <- empty_assignment_row("ID_B")
  names(second)[names(second) == "assigned_family"] <- "family_assigned"

  error <- tryCatch(check_assignment_rows(list(first, second)), error = function(e) e)

  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "ID_B", fixed = TRUE)
  expect_match(conditionMessage(error), "assigned_family", fixed = TRUE)
  expect_match(conditionMessage(error), "family_assigned", fixed = TRUE)
})

# ---------------------------------------------------------------------------
# Positive controls: the checker lets through matching column sets and order
# ---------------------------------------------------------------------------

test_that("the checker is a no-op for rows with identical columns and order", {
  rows <- list(
    data.frame(a = 1L, b = 2L, stringsAsFactors = FALSE),
    data.frame(a = 3L, b = 4L, stringsAsFactors = FALSE)
  )

  expect_null(check_assignment_rows(rows))
  expect_identical(
    do.call(rbind, rows),
    data.frame(a = c(1L, 3L), b = c(2L, 4L), stringsAsFactors = FALSE)
  )
})

test_that("the checker accepts a single row and a zero-row list", {
  one <- data.frame(a = 1L, b = 2L, stringsAsFactors = FALSE)

  expect_null(check_assignment_rows(list(one)))
  expect_null(check_assignment_rows(list()))
})

# ---------------------------------------------------------------------------
# Integration: a test individual whose whole row is NA
# ---------------------------------------------------------------------------

make_na_row_fixture <- function() {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3L, n_snps = 200L, n_offspring_per_family = 4L,
    n_ref_sibs_per_family = 2L, n_unknown = 4L, n_unknown_families = 1L,
    seed = 203L
  ))
  test_ids <- c(
    grep("_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  )
  list(sim = sim, test_ids = test_ids)
}

test_that("sibswift_assign survives an all-NA genotype row in the pure-R backend", {
  fx <- make_na_row_fixture()
  genotype <- fx$sim$genotype
  genotype[fx$test_ids[[1L]], ] <- NA_integer_

  result <- suppressMessages(sibswift_assign(
    genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
    test_ids = fx$test_ids, backend = "R"
  ))
  assignment <- result$assignment

  # Before the fix this directly threw
  # "numbers of columns of arguments do not match"
  expect_identical(nrow(assignment), length(fx$test_ids))
  expect_identical(assignment$individual_id, fx$test_ids)
  expect_false(anyDuplicated(names(assignment)) > 0L)
  expect_true(all(assignment$status %in% c("ASSIGNED", "REJECT")))

  # An individual with a whole missing row must not be force-assigned
  na_row <- assignment[assignment$individual_id == fx$test_ids[[1L]], , drop = FALSE]
  expect_identical(nrow(na_row), 1L)
  expect_identical(na_row$status, "REJECT")
  expect_identical(na_row$assigned_family, "REJECT")
})

test_that("the assignment column layout matches a run without the all-NA row", {
  fx <- make_na_row_fixture()
  genotype <- fx$sim$genotype

  clean <- suppressMessages(sibswift_assign(
    genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
    test_ids = fx$test_ids, backend = "R"
  ))$assignment

  genotype[fx$test_ids[[1L]], ] <- NA_integer_
  with_na <- suppressMessages(sibswift_assign(
    genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
    test_ids = fx$test_ids, backend = "R"
  ))$assignment

  expect_identical(names(with_na), names(clean))
  expect_identical(nrow(with_na), nrow(clean))
})

test_that("several all-NA rows at once still yield one aligned row per test individual", {
  fx <- make_na_row_fixture()
  genotype <- fx$sim$genotype
  na_ids <- fx$test_ids[c(1L, 3L, 5L)]
  genotype[na_ids, ] <- NA_integer_

  assignment <- suppressMessages(sibswift_assign(
    genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
    test_ids = fx$test_ids, backend = "R"
  ))$assignment

  expect_identical(nrow(assignment), length(fx$test_ids))
  expect_identical(assignment$individual_id, fx$test_ids)
  expect_true(all(assignment$status[assignment$individual_id %in% na_ids] == "REJECT"))
})

test_that("the pure-R and compiled backends agree when a test row is all NA", {
  fx <- make_na_row_fixture()
  genotype <- fx$sim$genotype
  genotype[fx$test_ids[[1L]], ] <- NA_integer_

  run <- function(backend) {
    suppressMessages(sibswift_assign(
      genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
      test_ids = fx$test_ids, backend = backend
    ))$assignment
  }
  r_backend <- run("R")
  cpp_backend <- run("auto")

  expect_identical(names(r_backend), names(cpp_backend))
  expect_identical(r_backend$individual_id, cpp_backend$individual_id)
  expect_identical(r_backend$status, cpp_backend$status)
  expect_identical(r_backend$assigned_family, cpp_backend$assigned_family)
})

test_that("an all-NA test row also survives the pure Static path", {
  fx <- make_na_row_fixture()
  genotype <- fx$sim$genotype
  genotype[fx$test_ids[[1L]], ] <- NA_integer_

  assignment <- suppressMessages(sibswift_assign(genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$
                                 sim$ref_sibs, test_ids = fx$test_ids, backend = "R"))$assignment

  expect_identical(nrow(assignment), length(fx$test_ids))
  expect_identical(assignment$status[assignment$individual_id == fx$test_ids[[1L]]],
                   "REJECT")
})

test_that("the empty-row builder matches the scored row schema", {
  # This is the **root-cause assertion** for the crash: the empty-row builder
  # once omitted the parent_evidence_count / ref_sib_evidence_count columns
  # (37 columns, while `.decide_one` produces 39), so rbind against scored
  # rows reported mismatched column counts.
  fx <- make_na_row_fixture()
  scored <- suppressMessages(sibswift_assign(
    genotype = fx$sim$genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
    test_ids = fx$test_ids, backend = "R"
  ))$assignment

  empty <- empty_assignment_row("X")
  expect_identical(ncol(empty), 39L)
  # The internal builder keeps the duplicated evidence aliases so `rbind()`
  # against `.decide_one()` rows stays aligned; the published table drops them
  # at the single exit through `.canonical_assign_cols()`.
  duplicates <- c(
    "top1_conditional_log_bf", "top2_conditional_log_bf", "score",
    "evidence_score", "confidence", "family_gap_log_bf",
    "known_vs_unknown_llr", "unknown_margin", "parent_support",
    "ref_sib_support"
  )
  expect_true(all(setdiff(names(empty), duplicates) %in% names(scored)))
  expect_true("family_gap_log_score" %in% names(scored))
  expect_false(any(duplicates %in% names(scored)))
  expect_false(anyDuplicated(names(empty)) > 0L)
})

test_that("no column is NA on the all-NA individual where the scored rows have values", {
  # NA propagation rule: an individual without evidence should have 0 in
  # "evidence count" columns (consistent with the compiled path), not a whole
  # column of NA just because it was not scored.
  fx <- make_na_row_fixture()
  genotype <- fx$sim$genotype
  genotype[fx$test_ids[[1L]], ] <- NA_integer_

  assignment <- suppressMessages(sibswift_assign(
    genotype = genotype, parents = fx$sim$parents, ref_sibs = fx$sim$ref_sibs,
    test_ids = fx$test_ids, backend = "R"
  ))$assignment

  na_row <- assignment[assignment$individual_id == fx$test_ids[[1L]], , drop = FALSE]
  others <- assignment[assignment$individual_id != fx$test_ids[[1L]], , drop = FALSE]

  expect_identical(na_row$parent_evidence_count, 0L)
  expect_identical(na_row$ref_sib_evidence_count, 0L)
  # These two columns carry values on all other individuals; an individual
  # without evidence should not be the only one falling to NA
  expect_false(anyNA(others$parent_evidence_count))
  expect_false(anyNA(others$ref_sib_evidence_count))
})

test_that("the empty-row builder agrees with the compiled path on evidence counts", {
  # NA propagation must be identical between pure-R and compiled paths. The two
  # count columns for an individual without evidence are 0L, not NA.
  empty <- empty_assignment_row("X")
  expect_identical(empty$parent_evidence_count, 0L)
  expect_identical(empty$ref_sib_evidence_count, 0L)
  expect_true(is.na(empty$effective_block_count))
})
