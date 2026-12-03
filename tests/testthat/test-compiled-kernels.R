# ============================================================================
# test-compiled-kernels.R — Pure-R vs compiled kernel equivalence
# ============================================================================

test_that("compiled Mendelian conflict exhausts parental crosses exactly", {
  n_marker <- 73L
  crosses <- expand.grid(sire = 0:2, dam = 0:2)
  marker_ids <- paste0("M", seq_len(n_marker))
  test <- matrix(
    rep(0:2, n_marker),
    nrow = 3L,
    dimnames = list(paste0("T", 0:2), marker_ids)
  )
  sire <- matrix(
    rep(crosses$sire, n_marker),
    nrow = nrow(crosses),
    dimnames = list(paste0("S", seq_len(nrow(crosses))), marker_ids)
  )
  dam <- matrix(
    rep(crosses$dam, n_marker),
    nrow = nrow(crosses),
    dimnames = list(paste0("D", seq_len(nrow(crosses))), marker_ids)
  )
  genotype <- rbind(test, sire, dam)
  parents_df <- data.frame(
    family_id = paste0("F", seq_len(nrow(crosses))),
    sire_id = rownames(sire),
    dam_id = rownames(dam)
  )
  parents <- make_parents_object(genotype, parents_df)
  expected <- mendelian_conflict(genotype, parents, rownames(test), backend = "R")
  observed <- mendelian_conflict(genotype, parents, rownames(test), backend = "cpp")

  expect_equal(observed, expected, tolerance = 0, ignore_attr = TRUE)
  expect_identical(
    unname(attr(observed, "effective_marker_count")),
    unname(attr(expected, "effective_marker_count"))
  )
})

test_that("compiled Mendelian conflict preserves missing-marker semantics", {
  set.seed(99)
  n_test <- 7L
  n_family <- 5L
  n_marker <- 131L
  marker_ids <- paste0("M", seq_len(n_marker))
  test <- matrix(
    sample(c(0:2, NA_integer_), n_test * n_marker, replace = TRUE),
    nrow = n_test,
    dimnames = list(paste0("T", seq_len(n_test)), marker_ids)
  )
  sire <- matrix(
    sample(c(0:2, NA_integer_), n_family * n_marker, replace = TRUE),
    nrow = n_family,
    dimnames = list(paste0("S", seq_len(n_family)), marker_ids)
  )
  dam <- matrix(
    sample(c(0:2, NA_integer_), n_family * n_marker, replace = TRUE),
    nrow = n_family,
    dimnames = list(paste0("D", seq_len(n_family)), marker_ids)
  )
  genotype <- rbind(test, sire, dam)
  parents_df <- data.frame(
    family_id = paste0("F", seq_len(n_family)),
    sire_id = rownames(sire),
    dam_id = rownames(dam)
  )
  parents <- make_parents_object(genotype, parents_df)
  expected <- mendelian_conflict(genotype, parents, rownames(test), backend = "R")
  observed <- mendelian_conflict(genotype, parents, rownames(test), backend = "cpp")

  expect_equal(observed, expected, tolerance = 0, ignore_attr = TRUE)
  expect_identical(
    unname(attr(observed, "effective_marker_count")),
    unname(attr(expected, "effective_marker_count"))
  )
})

test_that("compiled parent likelihood matches pure R parent likelihood", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 120,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0.02,
    error_rate = 0.001,
    seed = 100
  )

  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  pure <- parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids,
    error_rate = 0.001, backend = "R"
  )
  compiled <- parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids,
    error_rate = 0.001, backend = "cpp"
  )

  expect_equal(compiled, pure, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(
    attr(compiled, "effective_marker_count"),
    attr(pure, "effective_marker_count"),
    ignore_attr = TRUE
  )
  expect_equal(attr(compiled, "parent_mode"), attr(pure, "parent_mode"))
})

test_that("compiled parent likelihood supports duo mode", {
  sim <- simulate_sibship_data(
    n_families = 2,
    n_snps = 80,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0.01,
    error_rate = 0,
    seed = 101
  )

  parents <- sim$parents
  parents$dam_id <- NA_character_
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  pure <- parentage_log_likelihood(
    sim$genotype, parents, test_ids,
    error_rate = 0.001, backend = "R"
  )
  compiled <- parentage_log_likelihood(
    sim$genotype, parents, test_ids,
    error_rate = 0.001, backend = "cpp"
  )

  expect_equal(compiled, pure, tolerance = 1e-12, ignore_attr = TRUE)
  expect_true(all(attr(compiled, "parent_mode") == "duo_sire"))
})

test_that("compiled parent likelihood keeps no-parent families at NA", {
  # A family with no genotyped parent has an undefined likelihood. The kernel
  # reports the empty sum (0); the wrapper must mask it to NA, matching the
  # pure-R reference, so the no-parent column cannot outrank real families.
  genotype <- matrix(
    c(
      0, 1, 2, 0, 1,  # SIRE
      1, 2, 0, 1, 2,  # DAM
      0, 1, 0, 0, 1,  # C1
      2, 0, 1, 2, 1   # C2
    ),
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("SIRE", "DAM", "C1", "C2"), paste0("M", 1:5))
  )
  parents <- list(
    FAM_TRIO = list(sire_id = "SIRE", dam_id = "DAM"),
    FAM_NO_PARENT = list()
  )
  test_ids <- c("C1", "C2")
  population_af <- stats::setNames(rep(0.5, ncol(genotype)), colnames(genotype))

  reference <- parentage_log_likelihood(
    genotype, parents, test_ids,
    error_rate = 1e-3, population_af = population_af, backend = "R"
  )
  compiled <- parentage_log_likelihood(
    genotype, parents, test_ids,
    error_rate = 1e-3, population_af = population_af, backend = "cpp"
  )

  expect_true(all(is.na(reference[, "FAM_NO_PARENT"])))
  expect_true(all(is.na(compiled[, "FAM_NO_PARENT"])))
  expect_equal(compiled, reference, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(
    attr(compiled, "effective_marker_count"),
    attr(reference, "effective_marker_count"),
    ignore_attr = TRUE
  )
  expect_equal(attr(compiled, "parent_mode"), attr(reference, "parent_mode"))
})

test_that("compiled reference-sibling IBS similarity matches pure R reference-sibling IBS similarity", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 100,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0.02,
    error_rate = 0,
    seed = 102
  )

  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)

  pure <- ref_sib_ibs(sim$genotype, ref_sibs, test_ids, backend = "R")
  compiled <- ref_sib_ibs(sim$genotype, ref_sibs, test_ids, backend = "cpp")

  expect_equal(compiled, pure, tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(dimnames(compiled), dimnames(pure))
})

test_that("compiled top-k selection is stable and matches R ordering", {
  score <- matrix(c(
    3, 1, 3, 2,
    5, NA, 4, 4
  ), nrow = 2, byrow = TRUE)
  rownames(score) <- c("I1", "I2")
  colnames(score) <- c("F1", "F2", "F3", "F4")

  topk <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    score,
    colnames(score),
    3
  )
  topk$family_id <- matrix(
    colnames(score)[topk$family_index],
    nrow = nrow(topk$family_index)
  )

  expect_equal(unname(topk$family_id[1, ]), c("F1", "F3", "F4"))
  expect_equal(unname(topk$score[1, ]), c(3, 3, 2))
  expect_equal(unname(topk$family_id[2, ]), c("F1", "F3", "F4"))
  expect_equal(unname(topk$score[2, ]), c(5, 4, 4))
})

test_that("compiled reference-sibling IBS similarity uses top-r aggregation for mislabeled reference siblings", {
  genotype <- matrix(
    c(
      0, 0, 0, 0,
      0, 0, 0, 0,
      0, 0, 0, 0,
      2, 2, 2, 2,
      1, 1, 1, 1,
      1, 1, 1, 1
    ),
    nrow = 6,
    byrow = TRUE
  )
  rownames(genotype) <- c("T1", "A_FA1", "A_FA2", "A_FA_bad", "A_FB1", "A_FB2")
  colnames(genotype) <- paste0("SNP", 1:4)

  ref_sibs_df <- data.frame(
    individual_id = c("A_FA1", "A_FA2", "A_FA_bad", "A_FB1", "A_FB2"),
    family_id = c("FA", "FA", "FA", "FB", "FB"),
    weight = c(1, 1, 1, 1, 1),
    stringsAsFactors = FALSE
  )
  ref_sibs <- make_ref_sibs_object(genotype, ref_sibs_df)

  pure <- ref_sib_ibs(genotype, ref_sibs, "T1", top_r = 2, backend = "R")
  compiled <- ref_sib_ibs(genotype, ref_sibs, "T1", top_r = 2, backend = "cpp")

  expect_equal(compiled, pure, tolerance = 1e-12, ignore_attr = TRUE)
  expect_gt(pure[1, "FA"], pure[1, "FB"])
})

test_that("compiled top-k breaks ties by family ID rather than column order", {
  score <- matrix(c(1, 1, 1), nrow = 1)
  rownames(score) <- "I1"
  colnames(score) <- c("F2", "F10", "F1")

  topk <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    score,
    colnames(score),
    3
  )
  topk$family_id <- matrix(
    colnames(score)[topk$family_index],
    nrow = nrow(topk$family_index)
  )

  expect_equal(unname(topk$family_id[1, ]), c("F1", "F10", "F2"))
})

test_that("R and compiled top-k agree on tied non-ASCII family IDs", {
  # In byte order "z1" < "ä1" (UTF-8 0xC3..); default locale collation may give
  # another order in different runtime environments, and radix makes the R side
  # use the same ordering rule as C++ `strcmp`.
  score <- matrix(c(1, 1, 0.5), nrow = 1)
  rownames(score) <- "I1"
  colnames(score) <- c("ä1", "z1", "F1")

  compiled <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    score,
    colnames(score),
    3
  )
  r_rank <- getFromNamespace(".rank_family_indices", test_pkg_name())(
    score[1L, ],
    colnames(score)
  )

  expect_identical(unname(compiled$family_index[1L, ]), unname(r_rank))
  expect_identical(colnames(score)[r_rank], c("z1", "ä1", "F1"))
})

test_that("factor family_ids rank the same as character input", {
  # A factor is an atomic vector, and `order(method = "radix")` sorts by the
  # integer level codes, quietly discarding the label byte order; only after
  # `as.character()` does it use the same rule as character input.
  family_ids <- c("F2", "F10", "ä1")
  factor_ids <- factor(family_ids, levels = c("ä1", "F2", "F10"))
  score <- matrix(c(1, 1, 0.5), nrow = 1)
  rownames(score) <- "I1"
  colnames(score) <- family_ids

  # The fixture must distinguish three rules: ties by level code order give
  # F2,F10 (F2's code comes first), column order also gives F2,F10, while byte
  # order gives F10,F2 (the '1' of "F10" < the '2' of "F2"), so a code-order
  # implementation cannot pass this test
  expect_identical(family_ids[order(as.integer(factor_ids))], c("ä1", "F2", "F10"))
  expect_false(identical(family_ids[order(as.integer(factor_ids))], c("F10", "F2", "ä1")))

  rank_r <- getFromNamespace(".rank_family_indices", test_pkg_name())
  from_factor <- rank_r(score[1L, ], factor_ids)
  from_character <- rank_r(score[1L, ], family_ids)

  expect_identical(from_factor, from_character)
  expect_identical(family_ids[from_factor], c("F10", "F2", "ä1"))
  expect_identical(family_ids[from_character], c("F10", "F2", "ä1"))

  # C++ accepts only character vectors (it rejects factors), so only after
  # as.character() on the R side does it use the same rule as the compiled
  # kernel; the expected order is not the column order, so this line really
  # tests the strcmp rule
  compiled <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    score,
    family_ids,
    3
  )
  expect_identical(unname(compiled$family_index[1L, ]), unname(from_factor))
  expect_identical(colnames(score)[from_factor], c("F10", "F2", "ä1"))
})

test_that("zero-length family_ids (empty reference) rank instead of erroring", {
  # The empty-reference path passes NULL family_ids, and radix reports
  # "argument 2 is not a vector" for it; after as.character() it becomes
  # character(0), the same rule as an explicit empty character input. This is
  # the path that 4ecb25f actually fixed.
  rank_r <- getFromNamespace(".rank_family_indices", test_pkg_name())
  expect_identical(rank_r(numeric(0), NULL), integer(0))
  expect_identical(rank_r(numeric(0), NULL), rank_r(numeric(0), character(0)))
  expect_identical(rank_r(NA_real_, NULL), integer(0))
  expect_identical(rank_r(NA_real_, NULL), rank_r(NA_real_, character(0)))
})

test_that("compiled and R rankings preserve infinities and place missing scores last", {
  score <- matrix(c(-2, NA, Inf, -Inf, 3), nrow = 1)
  rownames(score) <- "I1"
  colnames(score) <- c("F_negative", "F_missing", "F_infinite", "F_impossible", "F_finite")

  topk <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    score,
    colnames(score),
    5
  )
  topk$family_id <- matrix(
    colnames(score)[topk$family_index],
    nrow = nrow(topk$family_index)
  )
  rank_r <- getFromNamespace(".rank_family_indices", test_pkg_name())(
    score[1, ],
    colnames(score)
  )

  expect_equal(
    unname(topk$family_id[1, ]),
    c("F_infinite", "F_finite", "F_negative", "F_impossible", "F_missing")
  )
  expect_equal(
    colnames(score)[rank_r],
    c("F_infinite", "F_finite", "F_negative", "F_impossible")
  )
})

.native_repeat_error <- function(call, expected, times = 20L) {
  messages <- vapply(seq_len(times), function(index) {
    tryCatch({
      call()
      "native call unexpectedly succeeded"
    }, error = function(e) conditionMessage(e))
  }, character(1))
  testthat::expect_identical(unname(messages), rep(expected, times))
}

test_that("probability-table column calculations reject wrapped integer columns", {
  n_marker <- 50000L
  probability <- matrix(0, nrow = 1L, ncol = 3L * n_marker)
  informative <- matrix(TRUE, nrow = 1L, ncol = n_marker)
  markers <- list(1L)
  genotype <- list(85901L)
  background <- list(0)

  expect_error(
    .Call(
      "score_tests_block_cpp",
      probability, probability, probability,
      informative, informative,
      markers, genotype, background, n_marker,
      PACKAGE = test_pkg_name()
    ),
    "Individual marker/genotype indices fall outside the probability tables.",
    fixed = TRUE
  )
  expect_error(
    .Call(
      "parent_loglik_block_cpp",
      probability[, seq_len(n_marker), drop = FALSE],
      markers, genotype, n_marker,
      PACKAGE = test_pkg_name()
    ),
    "Individual marker/genotype indices fall outside the probability table.",
    fixed = TRUE
  )
})

test_that("native packing and reference-sibling errors preserve messages and later success", {
  test <- matrix(0, nrow = 2L, ncol = 65L)
  sire <- matrix(0, nrow = 1L, ncol = 65L)
  dam <- sire
  bad_sire <- sire
  bad_sire[1L, 65L] <- 1.5
  conflict_call <- function() {
    .Call(
      "mendelian_conflict_cpp", test, bad_sire, dam,
      PACKAGE = test_pkg_name()
    )
  }
  .native_repeat_error(
    conflict_call,
    "Sire genotypes must use dosage encoding 0/1/2/NA."
  )
  conflict <- .Call(
    "mendelian_conflict_cpp", test, sire, dam,
    PACKAGE = test_pkg_name()
  )
  expect_identical(dim(conflict$rate), c(2L, 1L))

  ref_sib <- matrix(0, nrow = 2L, ncol = 65L)
  ibs_call <- function(family) {
    .Call(
      "ref_sib_ibs_cpp",
      test[1L, , drop = FALSE], ref_sib, family, c(1, 1), 1L, 2L,
      PACKAGE = test_pkg_name()
    )
  }
  .native_repeat_error(
    function() ibs_call(c(1L, 2L)),
    "Reference sibling family indices must refer to candidate families."
  )
  expect_no_error(ibs_call(c(1L, 1L)))
})

test_that("native block errors preserve messages and later success", {
  probability <- matrix(0, nrow = 2L, ncol = 3L)
  informative <- matrix(TRUE, nrow = 2L, ncol = 1L)
  score_call <- function(markers) {
    .Call(
      "score_tests_block_cpp",
      probability, probability, probability,
      informative, informative,
      markers, list(1L), list(0), 1L,
      PACKAGE = test_pkg_name()
    )
  }
  .native_repeat_error(
    function() score_call(list(1)),
    paste(
      "Per-individual inputs must be integer markers,",
      "integer genotypes and numeric log-background."
    )
  )
  expect_no_error(score_call(list(1L)))

  parent_call <- function(markers) {
    .Call(
      "parent_loglik_block_cpp",
      probability[, 1L, drop = FALSE], markers, list(1L), 1L,
      PACKAGE = test_pkg_name()
    )
  }
  .native_repeat_error(
    function() parent_call(list(1)),
    "Per-individual inputs must be integer markers and integer genotypes."
  )
  expect_no_error(parent_call(list(1L)))
})

test_that("column-major native offsets support matrices beyond the integer range", {
  skip_if_not(
    identical(Sys.getenv("AAPA_NATIVE_LARGE_MEMORY_TEST", unset = ""), "1"),
    "set AAPA_NATIVE_LARGE_MEMORY_TEST=1 to run the large-memory regression"
  )
  skip_if(.Machine$sizeof.pointer < 8L, "a 64-bit R process is required")

  n_test <- 50000L
  n_marker <- 42951L
  test <- matrix(NA_real_, nrow = n_test, ncol = n_marker)
  test[, n_marker] <- 0
  sire <- matrix(0, nrow = 1L, ncol = n_marker)
  dam <- sire
  out <- .Call(
    "parent_likelihood_cpp",
    test, sire, dam, rep(0.01, n_marker), rep(0.5, n_marker),
    PACKAGE = test_pkg_name()
  )
  effective <- attr(out, "effective_marker_count")
  expect_identical(out[n_test, 1L], log(0.99))
  expect_identical(effective[n_test, 1L], 1L)
  rm(test, sire, dam, out, effective)
  gc()

  n_family <- 42951L
  empty_test <- matrix(numeric(), nrow = n_test, ncol = 0L)
  empty_parent <- matrix(numeric(), nrow = n_family, ncol = 0L)
  out <- .Call(
    "parent_likelihood_cpp",
    empty_test, empty_parent, empty_parent, numeric(), numeric(),
    PACKAGE = test_pkg_name()
  )
  effective <- attr(out, "effective_marker_count")
  expect_identical(out[n_test, n_family], 0)
  expect_identical(effective[n_test, n_family], 0L)
})

test_that("family predictive errors do not leak native buffers under LSan", {
  skip_if_not(
    identical(Sys.getenv("AAPA_NATIVE_LSAN_TEST", unset = ""), "1"),
    "set AAPA_NATIVE_LSAN_TEST=1 in an ASan/LSan build to run the leak regression"
  )
  script <- tempfile(fileext = ".R")
  writeLines(c(
    "library(sibswift)",
    "n_family <- 64L",
    "n_marker <- 128L",
    "test <- matrix(0, nrow = 1L, ncol = n_marker)",
    "sire <- matrix(0, nrow = n_family, ncol = n_marker)",
    "dam <- sire",
    "sire[1L] <- 1.5",
    "ref_sib <- matrix(numeric(), nrow = 0L, ncol = n_marker)",
    "native_call <- function() {",
    "  .Call(",
    "    'family_predictive_scores_cpp',",
    "    test, sire, dam, ref_sib, integer(), numeric(),",
    "    rep(0.01, n_marker), rep(0.5, n_marker), 0, FALSE, FALSE,",
    "    PACKAGE = 'sibswift'",
    "  )",
    "}",
    "for (index in seq_len(20L)) {",
    "  tryCatch(native_call(), error = function(e) NULL)",
    "}",
    "sire[1L] <- 0",
    "stopifnot(is.list(native_call()))",
    "cat('NATIVE_SUCCESS\\n')"
  ), script)
  output <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", script),
    stdout = TRUE,
    stderr = TRUE,
    env = c(
      "R_TESTS=",
      "ASAN_OPTIONS=detect_leaks=1",
      "LSAN_OPTIONS=exitcode=0:fast_unwind_on_malloc=0"
    )
  )
  expect_true(
    any(grepl("NATIVE_SUCCESS", output, fixed = TRUE)),
    info = paste(output, collapse = "\n")
  )
  expect_false(
    any(grepl("kernels.cpp|family_predictive_scores_cpp", output)),
    info = paste(output, collapse = "\n")
  )
})
