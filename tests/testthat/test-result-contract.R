# ============================================================================
# test-result-contract.R — public result contract
#
# Covers the three functions that make a result usable outside the fitting
# call: `validate_result_object()`, the typed `summary()` objects and
# `write_result_tables()`. The output dictionary test checks the exported
# column names against `result_dictionary()`, including the
# candidate-cross layout, so a new column cannot reach a CSV without a
# description.
# ============================================================================

.rc_sim <- function(seed = 7L) {
  simulate_sibship_data(
    n_families = 2, n_snps = 60, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, n_unknown = 1, seed = seed
  )
}

.rc_fit <- function(sim = .rc_sim()) {
  suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs,
    backend = "R", n_cores = 1L
  ))
}

.rc_catalog_fit <- function(sim, store = FALSE) {
  roles <- data.frame(
    sample_id = c(sim$true_parents$sire_id, sim$true_parents$dam_id),
    role = rep(c("SIRE", "DAM"), each = nrow(sim$true_parents))
  )
  path <- tempfile(fileext = ".csv")
  write.csv(roles, path, row.names = FALSE)
  catalog <- read_candidate_parents(path, sim$genotype)
  suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs,
    candidate_parents = catalog, backend = "R",
    control = list(store_full_matrices = store)
  ))
}

.rc_recon <- function(sim, pairs = "all") {
  suppressMessages(reconstruct_sibships(
    sim$genotype, pairs = pairs, n_cores = 1L, verbose = FALSE
  ))
}

.rc_empty_reference <- function() {
  dictionary <- result_dictionary()
  schema <- dictionary[
    dictionary$result_class == "sibswift_result" &
      dictionary$table == "reference_families",
    c("column", "type"),
    drop = FALSE
  ]
  columns <- lapply(schema$type, function(type) {
    switch(type,
      character = character(),
      numeric = numeric(),
      integer = integer(),
      logical = logical()
    )
  })
  names(columns) <- schema$column
  as.data.frame(columns, stringsAsFactors = FALSE, optional = TRUE)
}

# A zero-individual result cannot be produced by the public call, which stops
# on an empty test set. The summary and export methods still have to carry the
# zero case, so the structure is built directly from the documented contract.
.rc_empty_result <- function() {
  matrix0 <- matrix(numeric(), 0L, 0L)
  assignment <- data.frame(
    individual_id = character(), assigned_family = character(),
    status = character(), reject_reason = character(),
    top1_family = character(), top1_log_bf = numeric(), top1_score = numeric(),
    top2_family = character(), top2_log_bf = numeric(), top2_score = numeric(),
    family_gap_log_score = numeric(), parent_evidence_count = integer(),
    ref_sib_evidence_count = integer(), conflict_expected = numeric(),
    conflict_tail_p = numeric(), conflict_flag = logical(),
    review_reason = character(), stringsAsFactors = FALSE
  )
  structure(list(
    schema_version = 1L,
    package_version = "0.0.0",
    assignment = assignment,
    topk = stats::setNames(list(), character()),
    score_matrix = matrix0,
    conditional_score_matrix = matrix0,
    conflict_matrix = matrix0,
    ibs_matrix = matrix0,
    reference_family_table = .rc_empty_reference(),
    params = list(
      model = "test", background_frequency_source = "supplied",
      backend_used = "R", n_cores_requested = 1L, n_cores = 1L,
      top_k = 5L, tau_known_bf = log(100), tau_gap_bf = log(10)
    )
  ), class = "sibswift_result")
}

test_that("validate_result_object accepts assignment and reconstruction results", {
  sim <- .rc_sim()
  fit <- .rc_fit(sim)
  expect_identical(validate_result_object(fit), fit)
  recon <- .rc_recon(sim)
  expect_identical(validate_result_object(recon), recon)
  expect_error(validate_result_object(list()), "not a sibswift result")
})

test_that("validation names the inconsistent assignment component", {
  fit <- .rc_fit()

  bad_schema <- fit
  bad_schema$schema_version <- 0L
  expect_error(validate_result_object(bad_schema), "schema_version")

  bad_rows <- fit
  bad_rows$score_matrix <- fit$score_matrix[rev(seq_len(nrow(fit$score_matrix))), , drop = FALSE]
  expect_error(validate_result_object(bad_rows), "score_matrix")

  bad_status <- fit
  bad_status$assignment$status[[1L]] <- "MAYBE"
  expect_error(validate_result_object(bad_status), "assignment\\$status")

  bad_reason <- fit
  bad_reason$assignment$status[[1L]] <- "REJECT"
  bad_reason$assignment$reject_reason[[1L]] <- NA_character_
  expect_error(validate_result_object(bad_reason), "reject_reason")

  bad_topk <- fit
  bad_topk$topk <- bad_topk$topk[-1L]
  expect_error(validate_result_object(bad_topk), "topk")
})

test_that("validation names the inconsistent reconstruction component", {
  sim <- .rc_sim()
  recon <- .rc_recon(sim)

  bad_id <- recon
  bad_id$membership$individual_id[[2L]] <- bad_id$membership$individual_id[[1L]]
  expect_error(validate_result_object(bad_id), "individual_id")

  bad_group <- recon
  bad_group$membership$fs_status[[1L]] <- "FS"
  bad_group$membership$fs_group_id[[1L]] <- ""
  expect_error(validate_result_object(bad_group), "fs_group_id")

  expect_false(is.null(recon$pairs))
  bad_pair <- recon
  bad_pair$pairs[1L, c("id1", "id2")] <- bad_pair$pairs[1L, c("id2", "id1")]
  expect_error(validate_result_object(bad_pair), "pairs")

  bad_relation <- recon
  old_relation <- bad_relation$pairs$relation_status[[1L]]
  bad_relation$pairs$relation_status[[1L]] <-
    if (identical(old_relation, "FS")) "HS" else "FS"
  expect_error(
    validate_result_object(bad_relation),
    "pairs\\$relation_status"
  )
})

test_that("summary returns a typed assignment summary without printing", {
  fit <- .rc_fit()
  expect_silent(summary(fit))
  s <- summary(fit)
  expect_s3_class(s, "sibswift_assignment_summary")
  expect_identical(s$schema_version, 1L)
  expect_identical(s$package_version, fit$package_version)
  expect_identical(s$n_individuals, nrow(fit$assignment))
  expect_identical(s$n_assigned, sum(fit$assignment$status == "ASSIGNED"))
  expect_identical(s$n_rejected, sum(fit$assignment$status == "REJECT"))
  expect_identical(names(s$status_counts), c("ASSIGNED", "REJECT"))
  expect_identical(sum(as.integer(s$status_counts)), s$n_individuals)
  expect_identical(s$n_scored_families, ncol(fit$score_matrix))
  expect_true(all(colnames(fit$score_matrix) %in% s$family_counts$family_id))
  expect_true(all(c("reason", "n_individuals") %in% names(s$rejection_counts)))
  expect_named(
    s$top1_log_bf,
    c("n_finite", "n_missing", "min", "q1", "median", "mean", "q3", "max")
  )
  expect_invisible(print(s))
})

test_that("print and summary label REJECT as non-assignment", {
  fit <- .rc_fit()
  fit_printed <- paste(capture.output(print(fit), type = "message"), collapse = " ")
  expect_match(fit_printed, "Not assigned (REJECT)", fixed = TRUE)
  expect_match(fit_printed, "Not assigned includes UNKNOWN controls", fixed = TRUE)
  expect_match(fit_printed, "Scored family columns", fixed = TRUE)
  expect_false(grepl("Rejected:", fit_printed, fixed = TRUE))

  summary_printed <- paste(
    capture.output(print(summary(fit)), type = "message"),
    collapse = " "
  )
  expect_match(summary_printed, "not assigned (REJECT)", fixed = TRUE)
  expect_match(summary_printed, "Not assigned includes UNKNOWN controls", fixed = TRUE)
  expect_match(summary_printed, "VIRTUAL: candidate crosses", fixed = TRUE)
  expect_false(grepl("rejected:", summary_printed, fixed = TRUE))
  expect_false(grepl("$n_finite", summary_printed, fixed = TRUE))
  expect_false(grepl("[1] 17", summary_printed, fixed = TRUE))
  expect_match(summary_printed, "median =", fixed = TRUE)
  expect_match(summary_printed, "missing/non-finite =", fixed = TRUE)
})

test_that("summary covers all-rejected and all-missing evidence", {
  sim <- .rc_sim()
  fit <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, backend = "R",
    control = list(tau_known_bf = Inf, tau_gap_bf = Inf, max_conflict = 1)
  ))
  expect_true(all(fit$assignment$status == "REJECT"))
  s <- summary(fit)
  expect_identical(s$n_assigned, 0L)
  expect_identical(unname(as.integer(s$status_counts)), c(0L, s$n_individuals))
  expect_true(all(s$family_counts$n_assigned == 0L))
  expect_true(all(s$rejection_counts$n_individuals >= 1L))

  all_na <- fit
  for (column in c("top1_log_bf", "top1_score", "family_gap_log_score")) {
    all_na$assignment[[column]] <- NA_real_
  }
  s_na <- summary(all_na)
  expect_identical(s_na$top1_log_bf$n_finite, 0L)
  expect_identical(s_na$top1_log_bf$n_missing, nrow(all_na$assignment))
  expect_true(is.na(s_na$top1_log_bf$median))
  expect_invisible(print(s_na))
})

test_that("summary keeps a complete structure for a zero-individual result", {
  empty <- .rc_empty_result()
  expect_identical(validate_result_object(empty), empty)
  s <- summary(empty)
  expect_identical(s$n_individuals, 0L)
  expect_identical(s$n_assigned, 0L)
  expect_identical(s$n_rejected, 0L)
  expect_identical(s$n_scored_families, 0L)
  expect_identical(unname(as.integer(s$status_counts)), c(0L, 0L))
  expect_identical(nrow(s$family_counts), 0L)
  expect_identical(nrow(s$rejection_counts), 0L)
  expect_identical(s$top1_log_bf$n_finite, 0L)
  expect_invisible(print(s))
})

# A minimal assignment result whose assigned families need not be columns of
# the score matrix. `summary()` must still count every ASSIGNED row.
.rc_summary_result <- function(score_cols, assigned_family) {
  n <- length(assigned_family) + 1L
  assignment <- data.frame(
    individual_id = paste0("T", seq_len(n)),
    assigned_family = c(assigned_family, "REJECT"),
    status = c(rep("ASSIGNED", n - 1L), "REJECT"),
    reject_reason = c(rep("", n - 1L), "no_supported_evidence"),
    top1_family = c(assigned_family, NA_character_),
    top1_log_bf = c(rep(10, n - 1L), NA_real_),
    top1_score = c(rep(10, n - 1L), NA_real_),
    top2_family = NA_character_,
    top2_log_bf = NA_real_,
    top2_score = NA_real_,
    family_gap_log_score = c(rep(5, n - 1L), NA_real_),
    parent_evidence_count = 0L,
    ref_sib_evidence_count = 0L,
    stringsAsFactors = FALSE
  )
  score_matrix <- matrix(
    0, n, length(score_cols),
    dimnames = list(assignment$individual_id, score_cols)
  )
  structure(list(
    schema_version = 1L,
    package_version = "test",
    assignment = assignment,
    score_matrix = score_matrix,
    params = list(
      background_frequency_source = "test", backend_used = "R",
      n_cores_requested = 1L, n_cores = 1L
    )
  ), class = "sibswift_result")
}

test_that("summary counts every assigned family beyond the scored axis", {
  cso <- .rc_summary_result("F1", c(rep("F0", 6L), rep("F1", 3L)))
  s <- summary(cso)
  expect_identical(s$n_assigned, 9L)
  expect_identical(s$n_scored_families, 1L)
  expect_setequal(s$family_counts$family_id, c("F0", "F1"))
  counts <- stats::setNames(s$family_counts$n_assigned, s$family_counts$family_id)
  expect_identical(counts[["F0"]], 6L)
  expect_identical(counts[["F1"]], 3L)
  expect_identical(sum(s$family_counts$n_assigned), s$n_assigned)

  latent <- .rc_summary_result("LATENT:F0", rep("F0", 3L))
  s_latent <- summary(latent)
  expect_identical(s_latent$n_assigned, 3L)
  expect_setequal(s_latent$family_counts$family_id, c("LATENT:F0", "F0"))
  expect_identical(sum(s_latent$family_counts$n_assigned), s_latent$n_assigned)

  zero <- .rc_summary_result(character(), rep("F0", 3L))
  s_zero <- summary(zero)
  expect_identical(s_zero$n_assigned, 3L)
  expect_identical(s_zero$n_scored_families, 0L)
  expect_identical(names(s_zero$family_counts), c("family_id", "n_assigned"))
  expect_identical(s_zero$family_counts$family_id, "F0")
  expect_identical(s_zero$family_counts$n_assigned, 3L)
  expect_identical(sum(s_zero$family_counts$n_assigned), s_zero$n_assigned)
})

test_that("write_result_tables writes the assignment tables and reads back", {
  fit <- .rc_fit()
  directory <- withr::local_tempdir()
  files <- write_result_tables(fit, directory)
  expect_identical(
    names(files),
    c(
      "assignments.csv", "top_candidates.csv", "reference_families.csv",
      "rejection_reasons.csv", "run_summary.csv"
    )
  )
  expect_true(all(file.exists(files)))

  assignments <- utils::read.csv(
    files[["assignments.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(nrow(assignments), nrow(fit$assignment))
  expect_identical(assignments$individual_id, fit$assignment$individual_id)
  expect_false(any(c("confidence", "family_gap_log_bf") %in% names(assignments)))
  expect_true("family_gap_log_score" %in% names(assignments))

  candidates <- utils::read.csv(
    files[["top_candidates.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(
    nrow(candidates),
    sum(vapply(fit$topk, nrow, integer(1)))
  )
  expect_true("individual_id" %in% names(candidates))

  reference <- utils::read.csv(
    files[["reference_families.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(names(reference), names(fit$reference_family_table))
  expect_identical(nrow(reference), nrow(fit$reference_family_table))

  reasons <- utils::read.csv(
    files[["rejection_reasons.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expected <- unlist(lapply(
    fit$assignment$reject_reason[fit$assignment$status == "REJECT"],
    function(x) {
      parts <- trimws(strsplit(as.character(x), ";", fixed = TRUE)[[1L]])
      parts[nzchar(parts)]
    }
  ))
  expect_identical(sort(reasons$reason), sort(expected))
  expect_identical(names(reasons), c("individual_id", "reason"))

  run <- utils::read.csv(
    files[["run_summary.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(nrow(run), 1L)
  expect_identical(run$schema_version, 1L)
  expect_identical(run$n_individuals, nrow(fit$assignment))
})

test_that("write_result_tables protects existing files", {
  fit <- .rc_fit()
  directory <- withr::local_tempdir()
  write_result_tables(fit, directory)
  expect_error(
    write_result_tables(fit, directory),
    "already exist"
  )
  files <- write_result_tables(fit, directory, overwrite = TRUE)
  expect_true(all(file.exists(files)))
})

test_that("empty tables are written with their header", {
  empty <- .rc_empty_result()
  directory <- withr::local_tempdir()
  files <- write_result_tables(empty, directory)
  for (path in files) {
    expect_true(file.exists(path))
  }
  assignments <- utils::read.csv(
    files[["assignments.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(nrow(assignments), 0L)
  expect_true("family_gap_log_score" %in% names(assignments))
  reasons <- utils::read.csv(
    files[["rejection_reasons.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(names(reasons), c("individual_id", "reason"))
  expect_identical(nrow(reasons), 0L)
  reference <- utils::read.csv(
    files[["reference_families.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(names(reference), names(empty$reference_family_table))
  expect_identical(nrow(reference), 0L)
  expect_gt(file.info(files[["reference_families.csv"]])$size, 0)
})

test_that("write_result_tables writes the reconstruction tables", {
  sim <- .rc_sim()
  recon <- .rc_recon(sim, pairs = "all")
  recon_summary <- summary(recon)
  expect_s3_class(recon_summary, "sibswift_reconstruction_summary")
  expect_identical(recon_summary$schema_version, 1L)
  expect_identical(recon_summary$n_individuals, nrow(recon$membership))
  expect_invisible(print(recon_summary))
  directory <- withr::local_tempdir()
  files <- write_result_tables(recon, directory)
  expect_identical(
    names(files),
    c(
      "membership.csv", "full_sib_groups.csv", "shared_parent_groups.csv",
      "family_partition.csv", "pairs.csv", "run_summary.csv"
    )
  )
  membership <- utils::read.csv(
    files[["membership.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(nrow(membership), nrow(recon$membership))
  pairs <- utils::read.csv(
    files[["pairs.csv"]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(nrow(pairs), nrow(recon$pairs))

  no_pairs <- .rc_recon(sim, pairs = "none")
  expect_null(no_pairs$pairs)
  no_pairs_files <- write_result_tables(
    no_pairs, withr::local_tempdir()
  )
  expect_false("pairs.csv" %in% names(no_pairs_files))
})

test_that("export validates every table before writing any file", {
  sim <- .rc_sim()
  recon <- .rc_recon(sim, pairs = "all")
  bad <- recon
  bad$pairs$extra_list <- I(as.list(seq_len(nrow(bad$pairs))))
  directory <- withr::local_tempdir()

  expect_error(
    write_result_tables(bad, directory),
    "list columns"
  )
  expect_identical(list.files(directory), character(0))
})

test_that("no-pairs export rejects or removes a stale pairs.csv", {
  sim <- .rc_sim()
  all <- .rc_recon(sim, pairs = "all")
  none <- .rc_recon(sim, pairs = "none")
  directory <- withr::local_tempdir()
  write_result_tables(all, directory)
  expect_true(file.exists(file.path(directory, "pairs.csv")))
  notes <- file.path(directory, "notes.txt")
  writeLines("keep me", notes)

  expect_error(
    write_result_tables(none, directory, overwrite = FALSE),
    "pairs.csv"
  )
  expect_true(file.exists(file.path(directory, "pairs.csv")))

  files <- write_result_tables(none, directory, overwrite = TRUE)
  expect_false(file.exists(file.path(directory, "pairs.csv")))
  expect_false("pairs.csv" %in% names(files))
  expect_true(file.exists(notes))

  files <- write_result_tables(all, directory, overwrite = TRUE)
  expect_true("pairs.csv" %in% names(files))
  expect_true(file.exists(file.path(directory, "pairs.csv")))
  expect_true(file.exists(notes))

  only_stale <- withr::local_tempdir()
  writeLines("stale", file.path(only_stale, "pairs.csv"))
  expect_error(
    write_result_tables(none, only_stale, overwrite = FALSE),
    "pairs.csv"
  )
  expect_true(file.exists(file.path(only_stale, "pairs.csv")))
  write_result_tables(none, only_stale, overwrite = TRUE)
  expect_false(file.exists(file.path(only_stale, "pairs.csv")))
})

test_that("the output dictionary covers every exported column", {
  dict <- result_dictionary()
  expect_identical(
    names(dict),
    c("result_class", "table", "column", "type", "description", "na_meaning")
  )
  expect_identical(
    anyDuplicated(paste(dict$result_class, dict$table, dict$column)),
    0L
  )

  sim <- .rc_sim()
  fits <- list(
    plain = .rc_fit(sim),
    bounded = .rc_catalog_fit(sim, store = FALSE),
    full = .rc_catalog_fit(sim, store = TRUE)
  )
  for (fit in fits) {
    files <- write_result_tables(fit, withr::local_tempdir())
    for (file in names(files)) {
      table_name <- sub("\\.csv$", "", file)
      exported <- names(utils::read.csv(
        files[[file]],
        check.names = FALSE, nrows = 1L
      ))
      covered <- dict$column[
        dict$result_class == "sibswift_result" & dict$table == table_name
      ]
      expect_true(
        all(exported %in% covered),
        info = paste(table_name, paste(setdiff(exported, covered), collapse = ","))
      )
    }
  }

  recon <- .rc_recon(sim, pairs = "all")
  files <- write_result_tables(recon, withr::local_tempdir())
  for (file in names(files)) {
    table_name <- sub("\\.csv$", "", file)
    exported <- names(utils::read.csv(
      files[[file]],
      check.names = FALSE, nrows = 1L
    ))
    covered <- dict$column[
      dict$result_class == "sibswift_fs_reconstruction" &
        dict$table == table_name
    ]
    expect_true(
      all(exported %in% covered),
      info = paste(table_name, paste(setdiff(exported, covered), collapse = ","))
    )
  }

  deleted <- c(
    "top1_conditional_log_bf", "top2_conditional_log_bf", "score",
    "evidence_score", "confidence", "family_gap_log_bf",
    "known_vs_unknown_llr", "unknown_margin", "parent_support",
    "ref_sib_support", "known_vs_unknown_log_bf"
  )
  listed <- dict$column[dict$table == "assignments"]
  expect_false(any(deleted %in% listed))
})

test_that("the output dictionary states evidence levels, units and status roles", {
  dict <- result_dictionary()
  description <- function(result_class, table, column) {
    dict$description[
      dict$result_class == result_class &
        dict$table == table & dict$column == column
    ]
  }
  na_meaning <- function(result_class, table, column) {
    dict$na_meaning[
      dict$result_class == result_class &
        dict$table == table & dict$column == column
    ]
  }
  recon <- "sibswift_fs_reconstruction"
  assignment <- "sibswift_result"

  expect_match(description(recon, "membership", "fs_group_id"), "Model-accepted", fixed = TRUE)
  expect_match(description(recon, "membership", "fs_group_id"), "not pedigree confirmation", fixed = TRUE)
  expect_match(description(recon, "membership", "reason"), "CONFIRMED_FS", fixed = TRUE)
  expect_match(description(recon, "membership", "reason"), "does not mean pedigree confirmation", fixed = TRUE)
  expect_match(description(recon, "membership", "fs_group_id"), "non-membership", fixed = TRUE)
  expect_match(description(recon, "full_sib_groups", "block_margin_bits"), "log2 bits", fixed = TRUE)
  expect_match(description(recon, "full_sib_groups", "block_margin_bits"), "not a probability", fixed = TRUE)
  expect_match(description(recon, "pairs", "relation_status"), "group-membership", fixed = TRUE)
  expect_match(description(recon, "pairs", "relation_status"), "not an independent pair-level test", fixed = TRUE)

  expect_match(description(assignment, "assignments", "assigned_family"), "VIRTUAL:", fixed = TRUE)
  expect_match(description(assignment, "assignments", "assigned_family"), "LATENT:", fixed = TRUE)
  expect_match(description(assignment, "assignments", "assigned_family"), "`REJECT` is not a family ID", fixed = TRUE)
  expect_match(description(assignment, "assignments", "assigned_node_type"), "registered_cross", fixed = TRUE)
  expect_match(description(assignment, "assignments", "assigned_node_type"), "new_mating_candidate", fixed = TRUE)
  expect_match(description(assignment, "assignments", "assigned_node_type"), "latent_parent", fixed = TRUE)
  expect_match(description(assignment, "assignments", "best_mode"), "2P+0O", fixed = TRUE)
  expect_match(description(assignment, "assignments", "best_mode"), "1P+0O", fixed = TRUE)
  expect_match(description(assignment, "assignments", "best_mode"), "never assignment-ready", fixed = TRUE)
  expect_match(description(assignment, "assignments", "top1_log_bf"), "nats", fixed = TRUE)
  expect_match(description(assignment, "assignments", "top1_score"), "nats", fixed = TRUE)
  expect_match(description(assignment, "assignments", "family_gap_log_score"), "nats", fixed = TRUE)
  expect_match(description(assignment, "assignments", "top_alternative_family"), "may equal", fixed = TRUE)
  expect_match(description(assignment, "top_candidates", "conflict"), "Mendelian conflict proportion", fixed = TRUE)
  expect_match(description(assignment, "top_candidates", "conflict"), "not a genotyping error rate", fixed = TRUE)

  expect_match(description(assignment, "reference_families", "status"), "NOT_CHECKED", fixed = TRUE)
  expect_match(description(assignment, "reference_families", "status"), "not that the check failed", fixed = TRUE)
  expect_match(description(assignment, "reference_families", "qualification_tier"), "EXCLUDED", fixed = TRUE)
  expect_match(
    description(assignment, "reference_families", "qualification_tier"),
    "not proof of non-parentage", fixed = TRUE
  )
  expect_match(
    description(assignment, "reference_families", "assignment_ready"),
    "not genetic validation", fixed = TRUE
  )
  expect_match(
    description(assignment, "reference_families", "external_authorised"),
    "Caller-selected external trust", fixed = TRUE
  )
  expect_match(description(assignment, "run_summary", "n_rejected"), "not assigned (status REJECT)", fixed = TRUE)
  expect_match(description(assignment, "run_summary", "n_rejected"), "UNKNOWN controls", fixed = TRUE)
  expect_match(description(assignment, "run_summary", "n_rejected"), "not an error rate", fixed = TRUE)
  expect_match(description(assignment, "run_summary", "n_scored_families"), "VIRTUAL:", fixed = TRUE)
  expect_match(description(assignment, "run_summary", "n_scored_families"), "LATENT:", fixed = TRUE)
  expect_match(
    description(assignment, "run_summary", "n_scored_families"),
    "not a registered-family count", fixed = TRUE
  )
  expect_match(description(recon, "run_summary", "n_fs_groups"), "model-accepted", fixed = TRUE)
  expect_match(
    description(recon, "run_summary", "n_fs_groups"),
    "not a count of pedigree-confirmed families", fixed = TRUE
  )

  expect_match(na_meaning(assignment, "assignments", "top1_posterior"), "prior-dependent posterior", fixed = TRUE)
  expect_match(na_meaning(assignment, "assignments", "reliability"), "does not enter assignment", fixed = TRUE)
  expect_match(na_meaning(recon, "membership", "fs_group_id"), "non-membership", fixed = TRUE)
})

test_that("the reference audit distinguishes provisional scoring from reference approval", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 5, n_snps = 100, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1, n_unknown = 0, seed = 1721
  ))
  sim$parents$dam_id <- NA_character_
  fit <- .rc_fit(sim)
  before <- serialize(fit, NULL)
  expect_silent(s <- summary(fit))
  audit <- s$reference_audit
  expect_identical(serialize(fit, NULL), before)
  expect_true(audit$converged)
  expect_identical(audit$n_checked, 5L)
  expect_identical(audit$n_ready, 0L)
  expect_identical(audit$n_passed, 0L)
  expect_identical(audit$n_scored, 5L)
  expect_identical(audit$n_scored_without_ready, 5L)
  expect_true(all(audit$families$scored))
  expect_identical(audit$families$status, fit$reference_check$families$status)
  unchecked <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, reference_policy = "none"
  ))
  expect_null(summary(unchecked)$reference_audit)
  expect_null(summary(.rc_empty_result())$reference_audit)
})

test_that("a nonconverged reference check can have PASS records but no scored families", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 5, n_snps = 100, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2, n_unknown = 0, seed = 1721
  ))
  sim$parents$dam_id <- NA_character_
  check <- suppressMessages(check_reference_records(
    sim$genotype, parents = sim$parents, ref_sibs = sim$ref_sibs, max_iter = 1L, tol = 1e-12
  ))
  fit <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, reference_check = check
  ))
  expect_silent(s <- summary(fit))
  audit <- s$reference_audit
  expect_false(audit$converged)
  expect_gt(audit$n_passed, 0L)
  expect_identical(audit$n_passed, sum(check$families$status == "PASS"))
  expect_identical(audit$n_passed_unscored, audit$n_passed)
  expect_identical(audit$n_ready, 0L)
  expect_identical(audit$n_scored, 0L)
  expect_false(any(audit$families$scored))
  expect_identical(audit$families$exclusion_reason, check$families$exclusion_reason)
  expect_identical(s$n_rejected, s$n_individuals)
  printed <- paste(capture.output(print(s), type = "message"), collapse = " ")
  expect_match(printed, "did not converge", fixed = TRUE)
})

test_that("the reference audit matches registered IDs across storage layouts", {
  sim <- .rc_sim()
  slim <- .rc_catalog_fit(sim)
  full <- .rc_catalog_fit(sim, store = TRUE)
  audit <- summary(full)$reference_audit
  expect_identical(audit, summary(slim)$reference_audit)
  expect_identical(audit$n_checked, nrow(sim$parents))
  expect_identical(audit$n_scored, sum(sim$parents$family_id %in% colnames(full$score_matrix)))
  expect_identical(audit$n_ready, sum(full$reference_check$families$assignment_ready))
  expect_identical(audit$families$family_id, full$reference_check$families$family_id)
  expect_true(all(audit$families$family_id %in% sim$parents$family_id))
  expect_gt(summary(full)$n_scored_families, audit$n_scored)
})


test_that("family_partition dictionary and export failure atomicity hold", {
  sim <- .rc_sim()
  recon <- .rc_recon(sim, pairs = "none")
  dict <- result_dictionary()
  sub <- dict[
    dict$result_class == "sibswift_fs_reconstruction" & dict$table == "family_partition",
    ,
    drop = FALSE
  ]
  expect_setequal(sub$column, names(recon$family_partition))
  expect_false(any(is.na(sub$description) | !nzchar(sub$description)))
  expect_false(any(is.na(sub$na_meaning) | !nzchar(sub$na_meaning)))

  directory <- withr::local_tempdir()
  files <- write_result_tables(recon, directory)
  expect_true("family_partition.csv" %in% names(files))
  back <- utils::read.csv(
    files[["family_partition.csv"]], check.names = FALSE, stringsAsFactors = FALSE
  )
  expect_identical(names(back), names(recon$family_partition))
  expect_identical(nrow(back), nrow(recon$family_partition))

  # Old-style object missing family_partition must fail before touching files,
  # leaving pre-existing files byte-identical for both overwrite settings.
  for (mode in c("drop_name", "null_value")) {
    old <- recon
    if (mode == "drop_name") {
      old$family_partition <- NULL
    } else {
      old["family_partition"] <- list(NULL)
    }
    d <- withr::local_tempdir()
    marker <- file.path(d, "family_partition.csv")
    unrelated <- file.path(d, "keep_me.txt")
    writeLines("OLD_CONTENT", marker)
    writeLines("UNRELATED", unrelated)
    for (ov in c(FALSE, TRUE)) {
      expect_error(write_result_tables(old, d, overwrite = ov), "family_partition")
    }
    expect_identical(readLines(marker), "OLD_CONTENT")
    expect_identical(readLines(unrelated), "UNRELATED")
    expect_setequal(list.files(d), c("family_partition.csv", "keep_me.txt"))
  }
})
