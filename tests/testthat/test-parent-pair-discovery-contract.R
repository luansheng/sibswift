# ============================================================================
# test-parent-pair-discovery-contract.R — candidate parent-pair result contract
#
# Covers the typed summary/print layer, validator, CSV export and output
# dictionary for sibswift_parent_pair_discovery. The normal, single-marker,
# empty top-k and empty-catalog cases keep the discovery calculation unchanged.
# ============================================================================

.q3b_discovery_fixture <- function(n_snps = 100L, seed = 11L) {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = n_snps, n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2, n_unknown = 1, seed = seed
  )
  parent_ids <- c(sim$parents$sire_id, sim$parents$dam_id)
  candidates <- structure(
    data.frame(
      parent_id = parent_ids,
      role = rep(c("SIRE", "DAM"), each = nrow(sim$parents)),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = sim$genotype[parent_ids, , drop = FALSE]
  )
  list(
    sim = sim,
    candidates = candidates,
    test_ids = sim$ref_sibs$individual_id[seq_len(2L)]
  )
}

.q3b_discover <- function(fixture, min_effective_markers = 10L,
                          top_k = 5L, ...) {
  suppressMessages(discover_parent_pairs(
    genotype = fixture$sim$genotype,
    candidate_parents = fixture$candidates,
    test_ids = fixture$test_ids,
    population_af = rep(0.5, ncol(fixture$sim$genotype)),
    error_rate = 0.001,
    min_effective_markers = min_effective_markers,
    top_k = top_k,
    backend = "R",
    n_cores = 1L,
    ...
  ))
}

test_that("discovery results validate, summarize and print", {
  result <- .q3b_discover(.q3b_discovery_fixture())

  expect_s3_class(result, "sibswift_parent_pair_discovery")
  expect_identical(result$schema_version, 1L)
  expect_identical(validate_result_object(result), result)
  expect_silent(summary(result))
  s <- summary(result)
  expect_s3_class(s, "sibswift_discovery_summary")
  expect_identical(s$schema_version, 1L)
  expect_identical(s$package_version, result$package_version)
  expect_identical(s$n_individuals, nrow(result$discovery))
  expect_identical(
    s$n_candidate,
    sum(result$discovery$discovery_status == "CANDIDATE")
  )
  expect_identical(
    s$n_uncertain,
    sum(result$discovery$discovery_status == "UNCERTAIN")
  )
  expect_identical(names(s$status_counts), c("CANDIDATE", "UNCERTAIN"))
  expect_identical(sum(as.integer(s$status_counts)), s$n_individuals)
  expect_true(all(c("reason", "n_individuals") %in% names(s$rejection_counts)))
  expect_named(
    s$cross_vs_unknown_log_bf,
    c("n_finite", "n_missing", "min", "q1", "median", "mean", "q3", "max")
  )
  expect_invisible(print(s))
  output <- capture.output(print(result), type = "message")
  expect_true(any(grepl("Parent-Pair Discovery Summary", output, fixed = TRUE)))
  expect_true(any(grepl("Status counts", output, fixed = TRUE)))
})

test_that("write_result_tables writes the discovery tables and reads back", {
  result <- .q3b_discover(.q3b_discovery_fixture())
  directory <- withr::local_tempdir()
  files <- write_result_tables(result, directory)
  expect_identical(
    names(files),
    c(
      "discovery.csv", "top_candidates.csv", "candidate_pairs.csv",
      "rejection_reasons.csv", "run_summary.csv"
    )
  )
  expect_true(all(file.exists(files)))

  discovery <- utils::read.csv(
    files[["discovery.csv"]], check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(names(discovery), names(result$discovery))
  expect_identical(nrow(discovery), nrow(result$discovery))

  candidates <- utils::read.csv(
    files[["top_candidates.csv"]], check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expect_identical(
    nrow(candidates),
    sum(vapply(result$topk, nrow, integer(1)))
  )
  expect_true("individual_id" %in% names(candidates))
  expect_true("candidate_id" %in% names(candidates))
  expect_false("family_id" %in% names(candidates))

  pairs <- utils::read.csv(
    files[["candidate_pairs.csv"]], check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expect_identical(
    names(pairs),
    c(
      "candidate_id", "sire_id", "dam_id", "candidate_reference_class",
      "n_candidate_support", "cohort_supported",
      "supporting_individual_ids"
    )
  )
  expect_identical(nrow(pairs), nrow(result$candidates))
  expect_type(pairs$supporting_individual_ids, "character")

  reasons <- utils::read.csv(
    files[["rejection_reasons.csv"]], check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expect_identical(names(reasons), c("individual_id", "reason"))
  expected <- as.character(unlist(lapply(
    result$discovery$reject_reason[
      result$discovery$discovery_status == "UNCERTAIN"
    ],
    function(x) {
      parts <- trimws(strsplit(as.character(x), ";", fixed = TRUE)[[1L]])
      parts[nzchar(parts)]
    }
  )))
  expect_identical(
    as.character(sort(reasons$reason)),
    as.character(sort(expected))
  )

  run <- utils::read.csv(
    files[["run_summary.csv"]], check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(nrow(run), 1L)
  expect_identical(run$schema_version, 1L)
  expect_identical(run$n_individuals, nrow(result$discovery))
  expect_identical(
    run$n_candidate,
    sum(result$discovery$discovery_status == "CANDIDATE")
  )
})

test_that("all-missing discovery keeps empty top-k and reason headers", {
  fixture <- .q3b_discovery_fixture()
  fixture$test_ids <- fixture$test_ids[[1L]]
  fixture$sim$genotype[fixture$test_ids, ] <- NA_real_
  result <- .q3b_discover(fixture, top_k = 3L)

  expect_identical(validate_result_object(result), result)
  expect_identical(result$discovery$discovery_status, "UNCERTAIN")
  expect_identical(nrow(result$topk[[1L]]), 0L)
  s <- summary(result)
  expect_identical(s$n_candidate, 0L)
  expect_identical(s$n_uncertain, 1L)
  expect_true("no_supported_evidence" %in% s$rejection_counts$reason)

  files <- write_result_tables(result, withr::local_tempdir())
  top <- utils::read.csv(
    files[["top_candidates.csv"]], check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expect_identical(nrow(top), 0L)
  expect_true("candidate_id" %in% names(top))
  expect_gt(file.info(files[["top_candidates.csv"]])$size, 0)
  reasons <- utils::read.csv(
    files[["rejection_reasons.csv"]], check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expect_true("no_supported_evidence" %in% reasons$reason)
})

test_that("single-marker discovery supports the result contract", {
  fixture <- .q3b_discovery_fixture(n_snps = 1L)
  fixture$test_ids <- fixture$test_ids[[1L]]
  result <- .q3b_discover(
    fixture, min_effective_markers = 1L, top_k = 1L
  )

  expect_identical(validate_result_object(result), result)
  expect_s3_class(summary(result), "sibswift_discovery_summary")
  files <- write_result_tables(result, withr::local_tempdir())
  expect_true(all(file.exists(files)))
  expect_identical(
    nrow(utils::read.csv(files[["discovery.csv"]], check.names = FALSE)),
    1L
  )
})

test_that("an empty discovery catalog keeps every export header", {
  result <- .q3b_discover(.q3b_discovery_fixture())
  empty <- result
  empty$discovery <- result$discovery[0, , drop = FALSE]
  empty$topk <- stats::setNames(vector("list", 0L), character(0))
  empty$candidates <- result$candidates[0, , drop = FALSE]
  empty$background_loglik <- result$background_loglik[0]
  empty$params$n_test <- 0L
  empty$params$n_examined <- 0L
  empty$params$n_pool_sire <- 0L
  empty$params$n_pool_dam <- 0L

  expect_identical(validate_result_object(empty), empty)
  s <- summary(empty)
  expect_identical(s$n_individuals, 0L)
  expect_identical(s$n_candidate, 0L)
  expect_identical(s$n_uncertain, 0L)
  expect_identical(s$n_examined, 0L)

  files <- write_result_tables(empty, withr::local_tempdir())
  for (path in files) {
    expect_true(file.exists(path))
    expect_gt(file.info(path)$size, 0)
  }
  for (table in c(
    "discovery", "top_candidates", "candidate_pairs", "rejection_reasons"
  )) {
    frame <- utils::read.csv(
      files[[paste0(table, ".csv")]], check.names = FALSE,
      stringsAsFactors = FALSE
    )
    expect_identical(nrow(frame), 0L)
  }
  run <- utils::read.csv(
    files[["run_summary.csv"]], check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expect_identical(nrow(run), 1L)
  expect_identical(run$n_individuals, 0L)
})

test_that("discovery validation names the inconsistent component", {
  result <- .q3b_discover(.q3b_discovery_fixture())

  bad <- result
  bad$discovery$discovery_status[[1L]] <- "MAYBE"
  expect_error(
    validate_result_object(bad),
    "discovery\\$discovery_status"
  )

  bad <- result
  bad$discovery$clean_new_mating_candidate[[1L]] <-
    !bad$discovery$clean_new_mating_candidate[[1L]]
  expect_error(
    validate_result_object(bad),
    "clean_new_mating_candidate"
  )

  bad <- result
  bad$candidates$candidate_id[[1L]] <- bad$candidates$candidate_id[[2L]]
  expect_error(
    validate_result_object(bad),
    "candidates\\$candidate_id"
  )

  bad <- result
  bad$candidates$supporting_individual_ids[[1L]] <- "GHOST"
  expect_error(
    validate_result_object(bad),
    "supporting_individual_ids"
  )

  bad <- result
  bad$topk[[1L]]$rank[[1L]] <- 99L
  expect_error(validate_result_object(bad), "topk\\$.*rank")

  bad <- result
  names(bad$topk) <- rev(names(bad$topk))
  expect_error(validate_result_object(bad), "topk")

  bad <- result
  bad$params$model <- NULL
  expect_error(validate_result_object(bad), "params")

  bad <- result
  bad$params$n_examined <- 99L
  expect_error(validate_result_object(bad), "params")
})

test_that("discovery export validates before writing any table", {
  result <- .q3b_discover(.q3b_discovery_fixture())
  result$discovery$discovery_status[[1L]] <- "MAYBE"
  directory <- withr::local_tempdir()

  expect_error(
    write_result_tables(result, directory),
    "discovery\\$discovery_status"
  )
  expect_false(file.exists(file.path(directory, "discovery.csv")))
  expect_false(file.exists(file.path(directory, "top_candidates.csv")))
})

test_that("the output dictionary covers every discovery export column", {
  dict <- result_dictionary()
  result <- .q3b_discover(.q3b_discovery_fixture())
  files <- write_result_tables(result, withr::local_tempdir())

  for (file in names(files)) {
    table_name <- sub("\\.csv$", "", file)
    exported <- names(utils::read.csv(
      files[[file]], check.names = FALSE, nrows = 1L
    ))
    covered <- dict$column[
      dict$result_class == "sibswift_parent_pair_discovery" &
        dict$table == table_name
    ]
    expect_true(
      all(exported %in% covered),
      info = paste(
        table_name,
        paste(setdiff(exported, covered), collapse = ",")
      )
    )
  }

  expect_true(all(c(
    "discovery", "top_candidates", "candidate_pairs", "rejection_reasons",
    "run_summary"
  ) %in% dict$table[dict$result_class == "sibswift_parent_pair_discovery"]))
})

test_that("default trio conflict review retains candidates without supporting their pedigree", {
  fixture <- .q3b_discovery_fixture(n_snps = 550L)
  id <- fixture$test_ids[[1L]]
  fixture$test_ids <- id
  genotype <- fixture$sim$genotype
  sire <- fixture$sim$parents$sire_id[[1L]]
  dam <- fixture$sim$parents$dam_id[[1L]]
  homozygous <- which(genotype[sire, ] == genotype[dam, ] & genotype[sire, ] %in% c(0, 2))
  altered <- homozygous[seq_len(18L)]
  fixture$sim$genotype[id, altered] <- 2 - genotype[sire, altered]

  result <- .q3b_discover(fixture)
  row <- result$discovery
  expect_identical(result$params$conflict_action, "flag")
  expect_identical(row$discovery_status, "CANDIDATE")
  expect_identical(row$review_reason, "CONFLICT_EXCESS")
  expect_true(row$conflict_flag)
  expect_false(row$clean_new_mating_candidate)
  expect_lt(row$conflict_tail_p, 0.001)
  expect_identical(row$n_candidate_support, 0L)
  expect_true(all(result$candidates$n_candidate_support == 0L))
  pedigree <- as_pedigree(result, allow_provisional = TRUE)
  expect_identical(pedigree$parent1_id, NA_character_)
  expect_identical(pedigree$evidence_status, "CANDIDATE")
  expect_identical(validate_result_object(result), result)
  expect_identical(summary(result)$n_candidate, 0L)
  expect_identical(summary(result)$n_flagged_candidate, 1L)
  exported <- write_result_tables(result, withr::local_tempdir())
  reasons <- utils::read.csv(exported[["rejection_reasons.csv"]])
  expect_true("CONFLICT_EXCESS" %in% reasons$reason)
  run <- utils::read.csv(exported[["run_summary.csv"]])
  expect_identical(run$n_candidate, 0L)
  expect_identical(run$n_flagged_candidate, 1L)

  strict <- .q3b_discover(fixture, conflict_action = "reject")
  expect_identical(strict$discovery$discovery_status, "UNCERTAIN")
  expect_identical(strict$discovery$reject_reason, "conflict_too_high;")
  off <- .q3b_discover(fixture, conflict_action = "off")
  expect_true(off$discovery$clean_new_mating_candidate)
  expect_true(is.na(off$discovery$conflict_flag))
  expect_identical(result$topk, off$topk)
})
