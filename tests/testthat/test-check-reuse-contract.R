testthat::skip_on_cran()
# ============================================================================
# test-ref_check-reuse-contract.R -- same-source verification for a frozen ref_check
# co-passed with its candidate catalog (design 3.4 / 4.6; adjudication of
# 2026-10-25).
#
# Two things are pinned here, and they are different claims:
#
#   * co-passing a reference check and the catalog it froze reproduces, byte for byte,
#     the one-shot call that re-checked the same materials (normal input,
#     0P/1P families, no reference siblings, boundary inputs, both layouts, both scoring
#     backends, serial/fork/socket lanes);
#   * independent production batches may each finalize against one ref_check, but
#     stitching independently finalized blocks of one cohort is not the same
#     as one full-cohort call and is not tested as if it were.
#
# The reverse controls below are the contract's other half: a catalog,
# genotype, marker axis or parameter that is not the frozen source is refused
# with a message naming the field, individual and marker.
# ============================================================================

.reuse_min_markers <- 40L

# Arguments that `assign_families()` accepts through `control`. The reuse
# helpers route an override with one of these names into the control list so a
# call site can still say `min_effective_markers = 80L` without knowing the
# argument organisation.
.reuse_control_names <- c(
  "tau_known_bf", "tau_gap_bf", "tau_relation_bf", "tau_resolution_bf",
  "max_conflict", "min_effective_markers", "ref_sib_contamination",
  "research_candidates", "cross_multiplicity_correction", "error_consistency",
  "cluster_self_only", "cluster_min_tests", "single_parent_cluster_check",
  "store_full_matrices"
)

.reuse_child <- function(sire, dam) {
  stats::rbinom(length(sire), 1L, sire / 2) +
    stats::rbinom(length(dam), 1L, dam / 2)
}

# Registered families F1 = S1 x D1, F2 = S2 x D2, F3 = S3 x D3 (one reference sibling
# each) and F4 = reference sibling only (0P+1O). T_CROSS* are offspring of the
# unregistered pair SX x D1; SX is in the catalog.
.reuse_scenario <- function(seed = 7121L, n_markers = 320L, n_cross = 1L,
                            n_decoy_sires = 0L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  parent_ids <- c("S1", "D1", "S2", "D2", "S3", "D3", "SX", "S4", "D4")
  parent_geno <- matrix(
    stats::rbinom(length(parent_ids) * n_markers, 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  cross <- do.call(rbind, lapply(seq_len(n_cross), function(index) {
    .reuse_child(parent_geno["SX", ], parent_geno["D1", ])
  }))
  rownames(cross) <- paste0("T_CROSS", seq_len(n_cross))
  test_geno <- rbind(
    cross,
    T_F1 = .reuse_child(parent_geno["S1", ], parent_geno["D1", ])
  )
  ref_sib_geno <- rbind(
    A1 = .reuse_child(parent_geno["S1", ], parent_geno["D1", ]),
    A2 = .reuse_child(parent_geno["S2", ], parent_geno["D2", ]),
    A3 = .reuse_child(parent_geno["S3", ], parent_geno["D3", ]),
    A4 = .reuse_child(parent_geno["S4", ], parent_geno["D4", ])
  )
  genotype <- rbind(parent_geno, test_geno, ref_sib_geno)
  decoy_ids <- character(0)
  if (n_decoy_sires > 0L) {
    decoy_ids <- paste0("SD", seq_len(n_decoy_sires))
    genotype <- rbind(genotype, matrix(
      stats::rbinom(n_decoy_sires * n_markers, 2L, 0.5),
      nrow = n_decoy_sires,
      dimnames = list(decoy_ids, marker_ids)
    ))
  }
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("S1", "S2", "S3", NA),
    dam_id = c("D1", "D2", "D3", NA),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2", "A3", "A4"),
    family_id = c("F1", "F2", "F3", "F4"),
    stringsAsFactors = FALSE
  )
  catalog_ids <- c(parent_ids, decoy_ids)
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = catalog_ids,
      role = ifelse(catalog_ids %in% c("D1", "D2", "D3", "D4"), "DAM", "SIRE"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    candidates = candidates,
    test_ids = c(paste0("T_CROSS", seq_len(n_cross)), "T_F1"),
    population_af = rep(0.5, n_markers)
  )
}

.reuse_check <- function(scenario, ...) {
  overrides <- list(...)
  args <- list(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    candidate_parents = scenario$candidates,
    population_af = scenario$population_af,
    min_effective_markers = .reuse_min_markers
  )
  args[names(overrides)] <- NULL
  suppressMessages(do.call(check_reference_records, c(args, overrides)))
}

.reuse_assign <- function(scenario, candidate_parents = scenario$candidates,
                          reference_check = NULL, ...) {
  overrides <- list(...)
  control_names <- intersect(names(overrides), .reuse_control_names)
  control <- list(
    min_effective_markers = .reuse_min_markers,
    store_full_matrices = TRUE
  )
  control[control_names] <- overrides[control_names]
  overrides[control_names] <- NULL
  args <- list(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    candidate_parents = candidate_parents,
    population_af = scenario$population_af,
    control = control,
    reference_check = reference_check
  )
  args[names(overrides)] <- NULL
  suppressMessages(do.call(assign_families, c(args, overrides)))
}

# Compare every published component, not only assignment and X: the verdict's
# third comparison layer names top-k, the candidate support table, the ordered
# supporting-individual list and the provisional parent pairs. Reporting the
# differing component names first keeps a failure readable before the whole
# object diff.
#
# The two calls deliberately perform different amounts of native work: the
# one-shot call builds its own reference check, while the co-passing call reuses
# the frozen one. Candidate/H3 call counters are run-scoped diagnostics, not
# biological results, so their values are not part of this equality. Remove
# only those counter fields; every other field, including
# `native_status$requested`, `dispatch`, eligibility, reason, symbol/build
# flags and `counts_scope`, still participates in both comparisons below.
.reuse_compare_result <- function(one, co) {
  # Resolve the shared helper from the test environment; this file is checked
  # independently from helper-package.R.
  strip_counts <- get(
    "strip_native_call_counts", envir = environment(), mode = "function"
  )
  one <- strip_counts(one)
  co <- strip_counts(co)
  same <- vapply(names(one), function(field) {
    identical(one[[field]], co[[field]])
  }, logical(1))
  testthat::expect_identical(names(one)[!same], character(0),
                             label = "differing result components")
  testthat::expect_identical(one, co)
}

# Lanes change the run record (`n_cores`), so the whole object is not expected
# to match a serial run; the published scoring components are.
.reuse_compare_scoring <- function(one, co) {
  for (field in c(
    "assignment", "topk", "new_mating_candidates",
    "provisional_parent_pairs", "reference_family_table"
  )) {
    testthat::expect_identical(one[[field]], co[[field]], label = field)
  }
  invisible(TRUE)
}

# Counts calls to the posterior-predictive scoring entry point for the rest of
# the calling test. "Refused before scoring" is a claim about ordering, and an
# error raised after the first scoring call still produces an error -- so the
# negative tests below read this counter instead of trusting the error alone.
.reuse_count_scoring <- function() {
  scored <- getFromNamespace(".family_predictive_scores", test_pkg_name()) # nolint: object_usage_linter. # helper fn
  counter <- new.env(parent = emptyenv())
  counter$calls <- 0L
  testthat::local_mocked_bindings(
    .family_predictive_scores = function(...) {
      counter$calls <- counter$calls + 1L
      scored(...)
    },
    .env = parent.frame()
  )
  counter
}

.reuse_expect_equal <- function(scenario, ...) {
  ref_check <- .reuse_check(scenario)
  one <- .reuse_assign(scenario, ...)
  co <- .reuse_assign(scenario, reference_check = ref_check, ...)
  .reuse_compare_result(one, co)
  invisible(list(one = one, co = co, ref_check = ref_check))
}

.reuse_fixture <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      scenario <- .reuse_scenario()
      ref_check <- .reuse_check(scenario)
      cached <<- list(
        scenario = scenario,
        ref_check = ref_check,
        one = .reuse_assign(scenario),
        co = .reuse_assign(scenario, reference_check = ref_check)
      )
    }
    cached
  }
})

.reuse_list_parents <- function(scenario) {
  rows <- scenario$parents
  missing_geno <- stats::setNames(
    rep(NA_real_, ncol(scenario$genotype)), colnames(scenario$genotype)
  )
  entries <- lapply(seq_len(nrow(rows)), function(index) {
    row <- rows[index, ]
    list(
      family_id = row$family_id,
      sire_id = row$sire_id,
      sire_geno = if (is.na(row$sire_id)) {
        missing_geno
      } else {
        scenario$genotype[row$sire_id, ]
      },
      dam_id = row$dam_id,
      dam_geno = if (is.na(row$dam_id)) {
        missing_geno
      } else {
        scenario$genotype[row$dam_id, ]
      }
    )
  })
  names(entries) <- rows$family_id
  class(entries) <- "sibswift_parents"
  entries
}

test_that("a frozen ref_check records the full source of its candidate catalog", {
  fixture <- .reuse_fixture()
  contract <- fixture$ref_check$contract

  expect_identical(contract$version, "sibswift-reference-contract-v2")
  expect_true(contract$candidate_roster$frozen)
  expect_identical(
    contract$candidate_parent_ids,
    sort(fixture$scenario$candidates$parent_id)
  )
  expect_identical(
    contract$candidate_roster$ids,
    as.character(fixture$scenario$candidates$parent_id)
  )
  expect_identical(contract$candidate_roster$roles,
                   as.character(fixture$scenario$candidates$role))
  expect_identical(
    rownames(contract$reference_genotype),
    contract$reference_ids
  )
  expect_setequal(
    contract$reference_ids,
    stats::na.omit(c(
      with(fixture$scenario$parents, c(sire_id, dam_id)),
      fixture$scenario$ref_sibs$individual_id,
      fixture$scenario$candidates$parent_id
    ))
  )
  expect_false(any(fixture$scenario$test_ids %in% contract$reference_ids))
  expect_identical(contract$marker_ids, colnames(fixture$scenario$genotype))
  expect_identical(contract$error_rate_mode, "scalar")
  expect_false(contract$permutation_applied)
})

test_that("co-passing the frozen ref_check reproduces the one-shot call byte for byte", {
  fixture <- .reuse_fixture()
  cross_id <- fixture$scenario$test_ids[[1L]]

  .reuse_compare_result(fixture$one, fixture$co)
  # The equality above is only meaningful if X actually competed in both runs.
  expect_identical(
    fixture$co$assignment$assigned_node_type[
      fixture$co$assignment$individual_id == cross_id
    ],
    "new_mating_candidate"
  )
  expect_identical(
    fixture$co$assignment$top1_family[
      fixture$co$assignment$individual_id == cross_id
    ],
    "VIRTUAL:SXxD1"
  )
})

test_that("0P/1P families, no reference siblings, boundary inputs and layouts stay identical", {
  scenario <- .reuse_scenario()

  one_parent <- scenario
  one_parent$parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("S1", NA, "S3", NA),
    dam_id = c("D1", "D2", "D3", NA),
    stringsAsFactors = FALSE
  )
  .reuse_expect_equal(one_parent)

  no_ref_sibs <- scenario
  no_ref_sibs$ref_sibs <- NULL
  .reuse_expect_equal(no_ref_sibs)

  single_test <- scenario
  single_test$test_ids <- scenario$test_ids[[1L]]
  .reuse_expect_equal(single_test)

  single_candidate <- scenario
  single_candidate$candidates <- .build_candidate_parents(
    role_table = data.frame(sample_id = "S1", role = "SIRE"),
    genotype = scenario$genotype
  )
  .reuse_expect_equal(single_candidate)

  .reuse_expect_equal(scenario, store_full_matrices = FALSE)
  .reuse_expect_equal(scenario, backend = "R")

  # The frozen reference is read by ID, so moving rows around is allowed.
  ref_check <- .reuse_check(scenario)
  reordered <- scenario
  reordered$genotype <- scenario$genotype[rev(rownames(scenario$genotype)), ]
  one <- .reuse_assign(reordered)
  co <- .reuse_assign(reordered, reference_check = ref_check)
  .reuse_compare_result(one, co)
})

# A lane comparison only says something about the fork backend if forking
# actually happened: the package falls back to serial when a backend cannot
# start, and a serial run compared with a serial run would pass while proving
# nothing. Each test below therefore reads the run record (`params$n_cores`)
# and, for the backends that can, records the worker PIDs that did the work.
# Where the backend cannot run in this session the capability item is skipped
# by name; the fallback itself is a separate test.
test_that("fork lanes give the same reuse result from real child processes", {
  fixture <- .reuse_fixture()

  skip_without_fork()
  skip_beyond_core_limit(2L)
  lanes <- test_lanes(2L, length(fixture$scenario$test_ids))
  testthat::skip_if(
    lanes < 2L,
    "this session runs one lane, so no fork can be observed"
  )
  master_pid <- Sys.getpid()
  dir <- tempfile("reuse-fork-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  worker <- getFromNamespace(".parallel_worker", test_pkg_name())
  withr::local_options(sibswift.parallel_backend = "fork")
  testthat::local_mocked_bindings(
    .parallel_worker = function(job, fun, jit_level, score_backend = NULL,
                                     wrap = FALSE, worker_options = NULL) {
      file.create(file.path(
        dir, paste0(Sys.getpid(), "-", basename(tempfile("w")))
      ))
      worker(job, fun, jit_level, score_backend, wrap, worker_options)
    }
  )
  forked <- .reuse_assign(
    fixture$scenario, reference_check = fixture$ref_check, n_cores = lanes
  )
  if (forked$params$n_cores < lanes) {
    testthat::skip("the fork backend did not run in this session")
  }
  pids <- as.integer(sub("-.*$", "", list.files(dir)))
  expect_identical(forked$params$n_cores, as.integer(lanes))
  expect_identical(forked$params$n_cores_requested, as.integer(lanes))
  # More than one dispatch happens in one call, so the same child may write
  # several records; what matters is that at least `lanes` distinct child
  # processes existed and that the master was not among them.
  expect_gte(length(unique(pids)), lanes)
  expect_false(master_pid %in% pids)
  .reuse_compare_scoring(fixture$one, forked)
})

# Socket lanes get their own test: on a platform without forking the guard
# above skips this file's fork test, and the socket comparison must still run
# there (design 10.5; verdict section 6.1). A socket worker is a fresh R
# session, so the worker PIDs are read from the cluster the call builds, not
# from anything the master could stand in for.
test_that("socket lanes give the same reuse result from real worker sessions", {
  fixture <- .reuse_fixture()

  test_socket_library()
  skip_beyond_core_limit(2L)
  lanes <- test_lanes(2L, length(fixture$scenario$test_ids))
  testthat::skip_if(
    lanes < 2L,
    "this session runs one lane, so no socket worker can be observed"
  )
  master_pid <- Sys.getpid()
  worker_pids <- integer(0)
  init <- getFromNamespace(".parallel_cluster_init", test_pkg_name())
  withr::local_options(sibswift.parallel_backend = "psock")
  testthat::local_mocked_bindings(
    .parallel_cluster_init = function(cl) {
      worker_pids <<- as.integer(unlist(parallel::clusterCall(cl, Sys.getpid)))
      init(cl)
    }
  )
  unavailable <- NULL
  socket <- withCallingHandlers(
    .reuse_assign(
      fixture$scenario, reference_check = fixture$ref_check, n_cores = lanes
    ),
    sibswift_parallel_unavailable = function(w) {
      unavailable <<- w
      invokeRestart("muffleWarning")
    }
  )
  if (socket$params$n_cores < lanes) {
    testthat::skip(paste0(
      "the socket backend could not start a cluster in this session: ",
      if (is.null(unavailable)) "none started" else conditionMessage(unavailable)
    ))
  }
  expect_identical(socket$params$n_cores, as.integer(lanes))
  expect_identical(socket$params$n_cores_requested, as.integer(lanes))
  expect_length(unique(worker_pids), lanes)
  expect_false(master_pid %in% worker_pids)
  .reuse_compare_scoring(fixture$one, socket)
})

# The other half of the pair: a backend that cannot start is a serial run with
# the request kept beside it. This test is where that behaviour is checked; it
# is not evidence that socket lanes ran.
test_that("a socket backend that cannot start is recorded as serial, not as socket lanes", {
  fixture <- .reuse_fixture()

  testthat::local_mocked_bindings(
    .parallel_psock = function(jobs, fun, jit_level, ...) {
      simpleError("cannot open a socket in this session")
    }
  )
  withr::local_options(sibswift.parallel_backend = "psock")
  seen <- NULL
  fallback <- withCallingHandlers(
    .reuse_assign(
      fixture$scenario, reference_check = fixture$ref_check, n_cores = 2L
    ),
    sibswift_parallel_unavailable = function(w) {
      seen <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(seen, "sibswift_parallel_unavailable")
  expect_identical(fallback$params$n_cores, 1L)
  expect_identical(fallback$params$n_cores_requested, 2L)
  .reuse_compare_scoring(fixture$one, fallback)
})

test_that("the frozen ref_check survives a save/reload round trip", {
  fixture <- .reuse_fixture()
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fixture$ref_check, path)
  reloaded <- readRDS(path)

  expect_identical(reloaded, fixture$ref_check)
  result <- .reuse_assign(fixture$scenario, reference_check = reloaded)
  expect_identical(fixture$co$assignment, result$assignment)
  expect_identical(
    fixture$co$new_mating_candidates, result$new_mating_candidates
  )
})

test_that("min_effective_markers is recorded at both places it acts", {
  fixture <- .reuse_fixture()
  ref_check <- fixture$ref_check
  one <- .reuse_assign(fixture$scenario, min_effective_markers = 80L)
  co <- .reuse_assign(
    fixture$scenario, reference_check = ref_check, min_effective_markers = 80L
  )

  expect_identical(ref_check$params$min_effective_markers, .reuse_min_markers)
  expect_identical(co$params$min_effective_markers, 80L)
  expect_identical(one$assignment, co$assignment)
  expect_identical(one$new_mating_candidates, co$new_mating_candidates)
})

test_that("the error-rate input form is recorded, not part of source matching", {
  fixture <- .reuse_fixture()
  n <- ncol(fixture$scenario$genotype)
  vector_check <- .reuse_check(
    fixture$scenario, error_rate = rep(0.004, n)
  )
  expect_identical(vector_check$contract$error_rate_mode, "marker_vector")

  # The same value in the other input form is the same source. Scoring uses
  # the reference check's frozen vector; the form label only records what was supplied.
  one <- .reuse_assign(fixture$scenario, error_rate = rep(0.004, n))
  co <- .reuse_assign(
    fixture$scenario, reference_check = vector_check, error_rate = 0.004
  )
  .reuse_compare_scoring(one, co)
  # The ref_check keeps the form it recorded; the result scores the frozen vector.
  expect_identical(co$reference_check$error_rate_mode, "marker_vector")
  expect_identical(co$params$error_rate, rep(0.004, n))
})

test_that("a reference check built with a catalog is not reused without that catalog", {
  fixture <- .reuse_fixture()
  expect_error(
    .reuse_assign(fixture$scenario, candidate_parents = NULL,
                  reference_check = fixture$ref_check),
    "was built with a candidate catalog"
  )
})

# The stored frequency and error vectors are the ones scoring reads, so their
# marker correspondence is part of the source. A change that only relabels
# them would be invisible to a values-only comparison while the downstream
# name sort pairs every value with a different marker; these two cases are the
# verdict's counterexamples, one per vector, each required to be refused before
# any scoring call is made.
test_that("a stored frequency or error vector off the frozen marker axis is refused before scoring", {
  scenario <- .reuse_scenario()
  ids <- colnames(scenario$genotype)
  af <- stats::setNames(seq(0.25, 0.75, length.out = length(ids)), ids)
  errors <- stats::setNames(
    rep(c(0.001, 0.005, 0.02, 0.05), length.out = length(ids)), ids
  )
  scenario$population_af <- af
  ref_check <- .reuse_check(scenario, error_rate = errors)
  # Both named inputs are stored on the frozen marker axis.
  expect_identical(names(ref_check$population_af), ids)
  expect_identical(names(ref_check$error_rate), ids)

  counter <- .reuse_count_scoring()
  base <- .reuse_assign(scenario, reference_check = ref_check)
  # The counter has to be able to move before a zero can mean anything.
  expect_gt(counter$calls, 0L)

  labels <- c(
    population_af = "population frequencies is not on the frozen marker axis",
    error_rate = "error rate is not on the frozen marker axis"
  )
  for (field in names(labels)) {
    changed <- ref_check
    names(changed[[field]]) <- rev(names(changed[[field]]))
    counter$calls <- 0L
    message <- tryCatch(
      .reuse_assign(scenario, reference_check = changed),
      error = conditionMessage
    )
    expect_type(message, "character")
    flat <- gsub("\\s+", " ", message)
    expect_match(flat, labels[[field]], fixed = TRUE)
    expect_match(
      flat, "Marker order differs at position 1 (`M320` versus `M1`)",
      fixed = TRUE
    )
    expect_identical(counter$calls, 0L, label = paste(field, "scoring calls"))
  }

  # Legitimate caller naming is not what was refused: the same named values in
  # another order are re-sorted to the frozen axis and score the same result.
  legal <- .reuse_assign(
    scenario, reference_check = ref_check,
    population_af = af[rev(ids)], error_rate = errors[rev(ids)]
  )
  .reuse_compare_scoring(base, legal)
})

# The no-catalog reuse path predates the source record; checks that carry the
# current record still get the axis check on their stored vectors, while an
# older record keeps its old value tolerance.
test_that("a no-catalog reuse refuses a relabelled stored vector but keeps legacy tolerance", {
  scenario <- .reuse_scenario()
  ids <- colnames(scenario$genotype)
  scenario$population_af <- stats::setNames(
    seq(0.25, 0.75, length.out = length(ids)), ids
  )
  errors <- stats::setNames(
    rep(c(0.001, 0.005, 0.02, 0.05), length.out = length(ids)), ids
  )
  ref_check <- .reuse_check(scenario, candidate_parents = NULL,
                        error_rate = errors)
  counter <- .reuse_count_scoring()
  clean <- .reuse_assign(scenario, candidate_parents = NULL,
                         reference_check = ref_check)
  expect_gt(counter$calls, 0L)

  for (field in c("population_af", "error_rate")) {
    changed <- ref_check
    names(changed[[field]]) <- rev(names(changed[[field]]))
    counter$calls <- 0L
    message <- tryCatch(
      .reuse_assign(scenario, candidate_parents = NULL,
                    reference_check = changed),
      error = conditionMessage
    )
    expect_type(message, "character")
    expect_match(
      gsub("\\s+", " ", message), "not on the frozen marker axis",
      fixed = TRUE
    )
    expect_identical(counter$calls, 0L, label = paste(field, "scoring calls"))
  }

  # An older record (no current version) still goes through the old value
  # comparison: the same material and an unchanged ref_check succeed.
  legacy <- ref_check
  legacy$contract <- legacy$contract[c(
    "marker_ids", "family_ids", "parent_ids", "ref_sib_ids", "parent_map",
    "ref_sib_map", "reference_genotype", "candidate_parent_ids"
  )]
  legacy_result <- .reuse_assign(scenario, candidate_parents = NULL,
                                 reference_check = legacy)
  expect_identical(legacy_result$assignment, clean$assignment)
  # Its old tolerance still accepts a small value shift, as it did before this
  # change; that behaviour is not part of the current contract.
  shifted <- scenario
  shifted$population_af[[1L]] <- shifted$population_af[[1L]] + 1e-10
  expect_no_error(
    .reuse_assign(shifted, candidate_parents = NULL, reference_check = legacy)
  )
})

# The outer use flag is a second, mutable copy of the source record's own
# statement. Clearing or dropping it on one side must not open the omission
# route the frozen record closes.
test_that("a catalog the frozen source records cannot be omitted by clearing the outer flag", {
  fixture <- .reuse_fixture()
  scenario <- fixture$scenario
  ref_check <- fixture$ref_check
  counter <- .reuse_count_scoring()

  for (kind in c("FALSE", "NULL", "NA")) {
    changed <- ref_check
    changed$params$candidate_parents_used <- if (kind == "FALSE") {
      FALSE
    } else if (kind == "NULL") {
      NULL
    } else {
      NA
    }
    counter$calls <- 0L
    message <- tryCatch(
      .reuse_assign(scenario, candidate_parents = NULL,
                    reference_check = changed),
      error = conditionMessage
    )
    expect_type(message, "character")
    expect_match(message, "was built with a candidate catalog")
    expect_identical(counter$calls, 0L, label = paste(kind, "scoring calls"))
  }

  # The frozen ref_check conditions alone (roster removed, outer flag cleared) are
  # still evidence that a catalog was used.
  changed <- ref_check
  changed$params$candidate_parents_used <- FALSE
  changed$contract$candidate_roster <- NULL
  counter$calls <- 0L
  expect_error(
    .reuse_assign(scenario, candidate_parents = NULL,
                  reference_check = changed),
    "records candidate-parent use but does not carry a frozen catalog source record"
  )
  expect_identical(counter$calls, 0L)

  # So are the frozen candidate IDs, with the conditions flag cleared as well.
  changed$contract$check_conditions$candidate_parents_used <- FALSE
  counter$calls <- 0L
  expect_error(
    .reuse_assign(scenario, candidate_parents = NULL,
                  reference_check = changed),
    "records candidate-parent use but does not carry a frozen catalog source record"
  )
  expect_identical(counter$calls, 0L)

  # The reverse single-sided change is refused too: the outer flag claiming a
  # catalog the source record does not freeze.
  changed <- .reuse_check(scenario[c("genotype", "parents", "ref_sibs",
                                     "population_af")])
  changed$params$candidate_parents_used <- TRUE
  counter$calls <- 0L
  expect_error(
    .reuse_assign(scenario, candidate_parents = NULL,
                  reference_check = changed),
    "records candidate-parent use but does not carry a frozen catalog source record"
  )
  expect_identical(counter$calls, 0L)

  # A genuine legacy no-catalog object keeps its standalone reuse: no frozen
  # evidence of a catalog, and the outer flag says the same.
  no_catalog <- .reuse_check(scenario, candidate_parents = NULL)
  one <- .reuse_assign(scenario, candidate_parents = NULL)
  reused <- .reuse_assign(scenario, candidate_parents = NULL,
                          reference_check = no_catalog)
  expect_identical(reused$assignment, one$assignment)
  expect_gt(counter$calls, 0L)
})

test_that("catalog, materials and parameters that are not the frozen source are refused", {
  fixture <- .reuse_fixture()
  scenario <- fixture$scenario
  ref_check <- fixture$ref_check

  changed <- scenario$candidates
  attr(changed, "geno")[2, 5] <- setdiff(0:2, attr(changed, "geno")[2, 5])[[1L]]
  expect_error(
    .reuse_assign(scenario, candidate_parents = changed, reference_check = ref_check),
    "Frozen candidate parent genotype attributes do not match"
  )

  # An attribute-only change is still a different catalog: neither the
  # genotype attribute nor the table attributes may be skipped because the IDs
  # and values match.
  changed <- scenario$candidates
  changed_geno <- attr(changed, "geno")
  attr(changed_geno, "platform") <- "OTHER"
  attr(changed, "geno") <- changed_geno
  expect_error(
    .reuse_assign(scenario, candidate_parents = changed, reference_check = ref_check),
    "shape, marker axis or attributes changed"
  )

  changed <- scenario$candidates
  attr(changed, "source_note") <- "other"
  expect_error(
    .reuse_assign(scenario, candidate_parents = changed, reference_check = ref_check),
    "Attributes other than the table columns and genotype matrix changed"
  )

  changed <- scenario$candidates
  changed$role[1] <- if (changed$role[1] == "SIRE") "DAM" else "SIRE"
  expect_error(
    .reuse_assign(scenario, candidate_parents = changed, reference_check = ref_check),
    "roles do not match the catalog frozen"
  )

  changed <- scenario$candidates[c(2, 1, seq_len(nrow(scenario$candidates))[-c(1, 2)]), ]
  attr(changed, "geno") <- attr(scenario$candidates, "geno")[
    as.character(changed$parent_id), , drop = FALSE
  ]
  expect_error(
    .reuse_assign(scenario, candidate_parents = changed, reference_check = ref_check),
    "First order difference at position 1"
  )

  changed <- scenario$candidates[-1, ]
  attr(changed, "geno") <- attr(scenario$candidates, "geno")[-1, , drop = FALSE]
  expect_error(
    .reuse_assign(scenario, candidate_parents = changed, reference_check = ref_check),
    "Missing \\(frozen\\)"
  )

  extra <- .reuse_scenario(n_decoy_sires = 2L)
  expect_error(
    .reuse_assign(scenario, candidate_parents = extra$candidates,
                  reference_check = ref_check),
    "Added \\(not frozen\\)"
  )

  changed <- scenario
  changed$genotype["S1", 3] <- setdiff(
    0:2, changed$genotype["S1", 3]
  )[[1L]]
  expect_error(
    .reuse_assign(changed, reference_check = ref_check),
    "Frozen reference genotypes do not match"
  )

  # Reordering the marker axis on both the genotype and its catalog still
  # differs from the frozen axis, and the reuse check names the axis.
  order <- c(2L, 1L, 3L:ncol(scenario$genotype))
  changed <- scenario
  changed$genotype <- scenario$genotype[, order]
  attr(changed$candidates, "geno") <-
    attr(scenario$candidates, "geno")[, order]
  changed$population_af <- scenario$population_af[order]
  expect_error(
    .reuse_assign(changed, reference_check = ref_check),
    "marker IDs do not match"
  )

  # Renaming one marker in the same two places is refused the same way.
  changed <- scenario
  colnames(changed$genotype)[1] <- "M1b"
  attr(changed$candidates, "geno") <-
    `colnames<-`(attr(scenario$candidates, "geno"), c(
      "M1b", colnames(attr(scenario$candidates, "geno"))[-1L]
    ))
  expect_error(
    .reuse_assign(changed, reference_check = ref_check),
    "marker IDs do not match"
  )

  changed <- scenario
  changed$population_af[1] <- changed$population_af[1] +
    .Machine$double.eps
  expect_error(
    .reuse_assign(changed, reference_check = ref_check),
    "does not match the frequencies"
  )

  expect_error(
    .reuse_assign(scenario, reference_check = ref_check, error_rate = 0.002),
    "does not match the values frozen"
  )
  expect_error(
    .reuse_assign(scenario, reference_check = ref_check,
                  ref_sib_contamination = 0.02),
    "does not match the value frozen"
  )

  changed <- scenario
  changed$ref_sibs <- structure(
    scenario$ref_sibs,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = scenario$genotype[scenario$ref_sibs$individual_id, , drop = FALSE]
  )
  attr(changed$ref_sibs, "geno")["A1", 4] <- setdiff(
    0:2, attr(changed$ref_sibs, "geno")["A1", 4]
  )[[1L]]
  expect_error(
    .reuse_assign(changed, reference_check = ref_check),
    "Frozen reference-sibling genotype attributes do not match"
  )

  # Marker order alone is not a source difference for a reference-sibling genotype
  # attribute: the one-shot path aligns it by marker name, and so does this
  # check. The marker set must still match exactly.
  reordered_ref_sibs <- scenario
  reordered_ref_sibs$ref_sibs <- structure(
    scenario$ref_sibs,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = scenario$genotype[
      scenario$ref_sibs$individual_id, rev(colnames(scenario$genotype)),
      drop = FALSE
    ]
  )
  reordered_result <- .reuse_assign(
    reordered_ref_sibs, reference_check = ref_check
  )
  expect_identical(reordered_result$assignment, fixture$one$assignment)

  list_parents <- .reuse_list_parents(scenario)
  list_parents[["F1"]]$sire_geno[2] <- setdiff(
    0:2, list_parents[["F1"]]$sire_geno[2]
  )[[1L]]
  expect_error(
    .reuse_assign(scenario, reference_check = ref_check,
                  parents = list_parents),
    "does not match the genotype row for parent"
  )

  # An ref_check condition changed after the reference check was built is caught against
  # the reference check's own source record, even though every supplied input still
  # matches the material the reference check was built from.
  tampered <- ref_check
  tampered$params$min_effective_markers <- .reuse_min_markers + 1L
  expect_error(
    .reuse_assign(scenario, reference_check = tampered),
    "ref_check conditions do not match its source record"
  )

  tampered <- ref_check
  tampered$params$apply_permutation <- TRUE
  expect_error(
    .reuse_assign(scenario, reference_check = tampered),
    "ref_check conditions do not match its source record"
  )
})

# A reorder has to be located where it actually is. Comparing the whole ID
# vector with `identical()` answers one boolean for the pair, so an earlier
# version always named position 1 -- the one row the caller had left alone.
test_that("a roster reordered below an unchanged first row names the real position", {
  fixture <- .reuse_fixture()
  scenario <- fixture$scenario
  roster <- scenario$candidates
  order <- c(1L, 3L, 2L, seq_len(nrow(roster))[-c(1L, 2L, 3L)])
  changed <- roster[order, , drop = FALSE]
  attr(changed, "geno") <- attr(roster, "geno")[
    as.character(changed$parent_id), , drop = FALSE
  ]

  message <- tryCatch(
    .reuse_assign(
      scenario, candidate_parents = changed, reference_check = fixture$ref_check
    ),
    error = conditionMessage
  )
  flat <- gsub("\\s+", " ", message)
  expect_match(flat, "First order difference at position 2", fixed = TRUE)
  expect_match(flat, "(`S2` versus `D1`)", fixed = TRUE)
})

test_that("a tampered conclusion is refused even when every input still matches", {
  fixture <- .reuse_fixture()
  ref_check <- fixture$ref_check

  tampered <- ref_check
  tampered$families$assignment_ready[1] <- !tampered$families$assignment_ready[1]
  expect_error(
    .reuse_assign(fixture$scenario, reference_check = tampered),
    "ref_check conclusions do not match"
  )

  tampered <- ref_check
  tampered$parents$status[1] <- "CONTRADICTED"
  expect_error(
    .reuse_assign(fixture$scenario, reference_check = tampered),
    "ref_check conclusions do not match"
  )

  # The effective reference-sibling genotypes are re-derived from the frozen reference,
  # so a one-sided value change in them is caught and names the individual.
  tampered <- ref_check
  ref_sib_geno <- attr(ref_check$checked_ref_sibs, "geno")
  ref_sib_geno[1, 2] <- setdiff(0:2, ref_sib_geno[1, 2])[[1L]]
  tampered$checked_ref_sibs <- structure(
    ref_check$checked_ref_sibs,
    class = class(ref_check$checked_ref_sibs),
    geno = ref_sib_geno
  )
  expect_error(
    .reuse_assign(fixture$scenario, reference_check = tampered),
    "Frozen effective reference-sibling genotypes do not match the supplied material"
  )

  # The two reference-sibling evidence matrices are ref_check outputs and never enter
  # assignment scoring. Their shape and axis are frozen; their content is not
  # re-derived, so a one-sided value change is passed through unchanged. This
  # pins the trade-off recorded in design section 6.3.2.
  tampered <- ref_check
  tampered$ref_sib_log_bf_matrix[1, 1] <-
    tampered$ref_sib_log_bf_matrix[1, 1] + 1
  passed <- .reuse_assign(fixture$scenario, reference_check = tampered)
  expect_identical(passed$assignment, fixture$one$assignment)
  expect_identical(
    passed$reference_check$ref_sib_log_bf_matrix,
    tampered$ref_sib_log_bf_matrix
  )
})

test_that("a reference check without the catalog source, or an older record, cannot be upgraded", {
  fixture <- .reuse_fixture()
  scenario <- fixture$scenario

  without_roster <- .reuse_check(scenario[c("genotype", "parents", "ref_sibs",
                                            "population_af")])
  expect_error(
    .reuse_assign(scenario, reference_check = without_roster),
    "does not record the source of a full candidate catalog"
  )

  old_record <- fixture$ref_check
  old_record$contract$version <- "sibswift-reference-contract-v1"
  expect_error(
    .reuse_assign(scenario, reference_check = old_record),
    "does not carry the versioned source record"
  )

  ids_only <- fixture$ref_check
  ids_only$contract$candidate_roster <- NULL
  expect_error(
    .reuse_assign(scenario, reference_check = ids_only),
    "does not record the source of a full candidate catalog"
  )
})

test_that("test individuals inside the frozen catalog are refused before scoring", {
  fixture <- .reuse_fixture()
  scenario <- fixture$scenario
  overlapping <- scenario
  # SX is a catalog sire who is neither registered nor a reference sibling, so the
  # candidate-overlap check is the one that must speak.
  overlapping$test_ids <- c(scenario$test_ids, "SX")

  expect_error(
    .reuse_assign(overlapping, reference_check = fixture$ref_check),
    "must not contain test individuals"
  )
  expect_error(
    .reuse_assign(overlapping, candidate_parents = NULL,
                  reference_check = fixture$ref_check),
    "Frozen `reference_check` candidate parents must not contain test individuals"
  )
})

test_that("registered keys excluded by the reference check do not re-enter X as new parents", {
  scenario <- .reuse_scenario()
  scenario$parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("S2", "S3", NA, NA),
    dam_id = c("D1", "D2", "D3", NA),
    stringsAsFactors = FALSE
  )
  ref_check <- .reuse_check(scenario)
  one <- .reuse_assign(scenario)
  co <- .reuse_assign(scenario, reference_check = ref_check)

  expect_identical(one$assignment, co$assignment)
  expect_identical(one$new_mating_candidates, co$new_mating_candidates)
  expect_false(ref_check$families$assignment_ready[
    ref_check$families$family_id == "F1"
  ])
  candidates <- co$new_mating_candidates$candidates
  expect_false(any(candidates$sire_id %in% c("S2", "S3")))
  expect_true(all(c("S1", "SX") %in% candidates$sire_id))
})

test_that("an applied reference-sibling permutation is consumed as the material it produced", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3, n_snps = 300, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, n_unknown = 0, missing_rate = 0,
    error_rate = 0, seed = 8117
  ))
  parents <- sim$parents
  parents$dam_id <- NA_character_
  ref_sibs <- sim$ref_sibs
  swap_families <- sort(unique(ref_sibs$family_id))[1:2]
  first <- which(ref_sibs$family_id == swap_families[[1L]])
  second <- which(ref_sibs$family_id == swap_families[[2L]])
  ref_sibs$family_id[c(first, second)] <-
    c(ref_sibs$family_id[second], ref_sibs$family_id[first])
  parent_ids <- c(
    unique(stats::na.omit(parents$sire_id)),
    unique(stats::na.omit(sim$true_parents$dam_id))
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = parent_ids,
      role = ifelse(parent_ids %in% parents$sire_id, "SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = sim$genotype
  )
  scenario <- list(
    genotype = sim$genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    candidates = catalog,
    test_ids = utils::head(grep("_OFF", rownames(sim$genotype), value = TRUE), 2),
    population_af = NULL
  )
  ref_check <- .reuse_check(scenario, min_effective_markers = 20L,
                        apply_permutation = TRUE)
  expect_true(ref_check$permutation_applied)
  expect_false(identical(
    ref_check$contract$ref_sib_map, ref_check$contract$ref_sib_effective_map
  ))

  co <- .reuse_assign(scenario, reference_check = ref_check,
                      min_effective_markers = 20L)

  # The applied reference check's effective material is the original reference siblings with the
  # permutation map applied. Re-checking exactly that material one-shot is the
  # same-source baseline; the caller's default one-shot is not, because it
  # never applies the permutation.
  relabelled <- ref_sibs
  relabelled$family_id[
    match(ref_check$permutation_map$individual_id, relabelled$individual_id)
  ] <- ref_check$permutation_map$to_family
  baseline <- .reuse_assign(
    list(
      genotype = scenario$genotype,
      parents = parents,
      ref_sibs = relabelled,
      candidates = catalog,
      test_ids = scenario$test_ids,
      population_af = NULL
    ),
    min_effective_markers = 20L
  )
  expect_identical(baseline$assignment, co$assignment)
  expect_identical(baseline$new_mating_candidates, co$new_mating_candidates)

  # A changed permutation map no longer describes the frozen effective labels.
  tampered <- ref_check
  tampered$contract$permutation_map$to_family[[1L]] <- "TAMPERED"
  expect_error(
    .reuse_assign(scenario, reference_check = tampered,
                  min_effective_markers = 20L),
    "source record is internally inconsistent"
  )
})

test_that("a requested permutation that finds no swap leaves a reusable ref_check", {
  scenario <- .reuse_scenario()
  scenario$ref_sibs <- NULL
  ref_check <- .reuse_check(scenario, apply_permutation = TRUE)

  # The setting records the request, not an outcome: with no unambiguous
  # two-family swap nothing was applied, and the frozen source stays reusable.
  expect_false(ref_check$permutation_applied)
  expect_true(isTRUE(ref_check$params$apply_permutation))
  one <- .reuse_assign(scenario)
  co <- .reuse_assign(scenario, reference_check = ref_check)
  expect_identical(one$assignment, co$assignment)
  expect_identical(one$new_mating_candidates, co$new_mating_candidates)
})

test_that("independent production batches may each finalize against one ref_check", {
  scenario <- .reuse_scenario(n_cross = 2L)
  reference_rows <- rownames(scenario$genotype)[!grepl("^T_", rownames(scenario$genotype))]
  batch <- function(test_ids) {
    out <- scenario
    out$genotype <- scenario$genotype[c(reference_rows, test_ids), , drop = FALSE]
    out$test_ids <- test_ids
    out
  }
  first_batch <- batch(c("T_CROSS1", "T_F1"))
  second_batch <- batch("T_CROSS2")

  # One ref_check, built on the first batch, serves both. Each batch finalizes on
  # its own and equals its own one-shot call; the batches are not stitched.
  ref_check <- .reuse_check(first_batch)
  for (current in list(first_batch, second_batch)) {
    one <- .reuse_assign(current)
    co <- .reuse_assign(current, reference_check = ref_check)
    expect_identical(one$assignment, co$assignment)
    expect_identical(one$new_mating_candidates, co$new_mating_candidates)
  }
})

test_that("stitching independently finalized blocks is not a full-cohort call", {
  scenario <- .reuse_scenario(n_cross = 2L)
  full <- .reuse_assign(scenario)

  parts <- lapply(scenario$test_ids, function(test_id) {
    block <- scenario
    block$test_ids <- test_id
    .reuse_assign(block)
  })
  stitched <- do.call(rbind, lapply(parts, function(part) part$assignment))
  order <- match(full$assignment$individual_id, stitched$individual_id)
  stitched <- stitched[order, , drop = FALSE]

  full_cross <- full$assignment[
    full$assignment$individual_id == "T_CROSS1", ,
    drop = FALSE
  ]
  split_cross <- stitched[stitched$individual_id == "T_CROSS1", , drop = FALSE]
  expect_identical(full_cross$n_candidate_support, 2L)
  expect_identical(split_cross$n_candidate_support, 1L)
  expect_true(full_cross$cohort_supported)
  expect_false(split_cross$cohort_supported)
  expect_false(identical(
    full$assignment[, c("individual_id", "n_candidate_support",
                        "cohort_supported", "pair_gap_corrected_log_bf")],
    stitched[, c("individual_id", "n_candidate_support",
                 "cohort_supported", "pair_gap_corrected_log_bf")]
  ))
})

test_that("an unrelated test row may change without touching the reference", {
  fixture <- .reuse_fixture()
  changed <- fixture$scenario
  changed$genotype["T_F1", 3] <- setdiff(
    0:2, changed$genotype["T_F1", 3]
  )[[1L]]

  one <- .reuse_assign(changed)
  co <- .reuse_assign(changed, reference_check = fixture$ref_check)
  expect_identical(one$assignment, co$assignment)
  expect_identical(one$new_mating_candidates, co$new_mating_candidates)
})
