# ============================================================================
# test-parent-pair-discovery-input.R — Zero-registration input preparation
# ============================================================================

discovery_genotype <- function() {
  individuals <- c(
    paste0("SIRE", 1:10),
    paste0("DAM", 1:10),
    "T1", "T2", "EXTRA"
  )
  markers <- paste0("M", 1:5)
  genotype <- outer(
    seq_along(individuals),
    seq_along(markers),
    function(i, j) (i + j) %% 3
  )
  dimnames(genotype) <- list(individuals, markers)
  storage.mode(genotype) <- "double"
  genotype
}

discovery_candidates <- function(genotype,
                                 ids = c(paste0("SIRE", 1:10), paste0("DAM", 1:10)),
                                 roles = rep(c("SIRE", "DAM"), each = 10L)) {
  catalog <- data.frame(
    parent_id = ids,
    role = roles,
    stringsAsFactors = FALSE
  )
  structure(
    catalog,
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = genotype[ids, , drop = FALSE]
  )
}

empty_discovery_candidates <- function(genotype) {
  structure(
    data.frame(
      parent_id = character(0),
      role = character(0),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = matrix(
      numeric(0),
      nrow = 0L,
      ncol = ncol(genotype),
      dimnames = list(character(0), colnames(genotype))
    )
  )
}

candidate_only_af <- function(genotype, candidates) {
  ids <- as.character(candidates$parent_id)
  colMeans(
    genotype[ids, , drop = FALSE],
    na.rm = TRUE
  ) / 2
}

candidate_observation_counts <- function(genotype, candidates) {
  ids <- as.character(candidates$parent_id)
  counts <- as.integer(
    colSums(!is.na(genotype[ids, , drop = FALSE]))
  )
  names(counts) <- colnames(genotype)
  counts
}

capture_discovery_warnings <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(
    force(expr),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = messages)
}

normalize_discovery_warning <- function(warnings) {
  gsub("\\s+", " ", paste(warnings, collapse = " "))
}

discovery_background_fields <- c(
  "frequency_source", "sample_ids", "marker_ids", "n_reference_samples",
  "n_all_missing_markers", "candidate_observation_counts",
  "zero_observation_candidate_ids"
)

coerced_parent_pair_fixture <- function(id_type = c("numeric", "factor"),
                                        n_markers = 160L,
                                        seed = 20261106L) {
  id_type <- match.arg(id_type)
  set.seed(seed)
  labels <- c("101", "205", "310", "402")
  parents <- matrix(
    sample(0:2, length(labels) * n_markers, replace = TRUE),
    nrow = length(labels),
    dimnames = list(labels, paste0("M", seq_len(n_markers)))
  )
  transmit <- function(parent) {
    apply(parent, 2L, function(g) {
      if (g == 0L) {
        0L
      } else if (g == 2L) {
        1L
      } else {
        sample(c(0L, 1L), 1L)
      }
    })
  }
  offspring <- transmit(parents["101", , drop = FALSE]) +
    transmit(parents["402", , drop = FALSE])
  offspring <- matrix(
    offspring,
    nrow = 1L,
    dimnames = list("900", colnames(parents))
  )
  genotype <- rbind(parents, offspring)
  storage.mode(genotype) <- "numeric"
  genotype <- genotype[
    c("900", "402", "101", "310", "205"),
    ,
    drop = FALSE
  ]

  parent_id <- if (id_type == "numeric") {
    as.numeric(labels)
  } else {
    factor(labels, levels = c("402", "101", "310", "205"))
  }
  candidates <- structure(
    data.frame(
      parent_id = parent_id,
      role = c("SIRE", "SIRE", "DAM", "DAM"),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = genotype[labels, , drop = FALSE]
  )
  list(
    genotype = genotype,
    candidates = candidates,
    labels = labels,
    population_af = rep(0.5, n_markers)
  )
}

expect_prepared_candidate_ids <- function(id_type) {
  fixture <- coerced_parent_pair_fixture(id_type)
  captured <- capture_discovery_warnings(
    .prepare_parent_pair_input( # nolint: object_usage_linter.
      fixture$genotype, fixture$candidates,
      test_ids = "900"
    )
  )
  prepared <- captured$value
  message <- normalize_discovery_warning(captured$warnings)

  testthat::expect_false(is.factor(prepared$candidate_parents$parent_id))
  testthat::expect_true(is.character(prepared$candidate_parents$parent_id))
  testthat::expect_identical(
    prepared$candidate_parents$parent_id,
    fixture$labels
  )
  testthat::expect_identical(
    prepared$candidate_parents$role,
    fixture$candidates$role
  )
  testthat::expect_identical(
    attr(prepared$candidate_parents, "geno"),
    attr(fixture$candidates, "geno")
  )
  testthat::expect_identical(
    fixture$genotype[
      prepared$candidate_parents$parent_id,
      ,
      drop = FALSE
    ],
    attr(prepared$candidate_parents, "geno")
  )
  testthat::expect_identical(
    prepared$background_metadata$sample_ids,
    fixture$labels
  )
  testthat::expect_equal(
    unname(prepared$population_af),
    unname(candidate_only_af(fixture$genotype, fixture$candidates))
  )
  testthat::expect_identical(
    prepared$background_metadata$candidate_observation_counts,
    candidate_observation_counts(fixture$genotype, fixture$candidates)
  )
  testthat::expect_length(captured$warnings, 1L)
  testthat::expect_true(
    grepl("small candidate-parent reference", message, fixed = TRUE)
  )
}

expect_discovery_id_lookup <- function(id_type) {
  fixture <- coerced_parent_pair_fixture(id_type)
  result <- discover_parent_pairs( # nolint: object_usage_linter.
    genotype = fixture$genotype,
    candidate_parents = fixture$candidates,
    test_ids = "900",
    population_af = fixture$population_af,
    error_rate = 0.01,
    min_effective_markers = 10L,
    top_k = 3L,
    backend = "R"
  )

  testthat::expect_identical(result$discovery$discovery_status, "CANDIDATE")
  testthat::expect_true(is.character(result$discovery$sire_id))
  testthat::expect_true(is.character(result$discovery$dam_id))
  testthat::expect_identical(result$discovery$sire_id, "101")
  testthat::expect_identical(result$discovery$dam_id, "402")
  testthat::expect_true(is.character(result$topk[["900"]]$sire_id))
  testthat::expect_true(is.character(result$topk[["900"]]$dam_id))
  testthat::expect_true(all(result$topk[["900"]]$sire_id %in% fixture$labels))
  testthat::expect_true(all(result$topk[["900"]]$dam_id %in% fixture$labels))
  testthat::expect_identical(
    result$params$background_metadata$frequency_source,
    "user_supplied"
  )
  testthat::expect_identical(
    result$params$background_metadata$sample_ids,
    character(0)
  )
  testthat::expect_identical(
    result$params$background_metadata$zero_observation_candidate_ids,
    character(0)
  )
}

test_that("input helper exposes the agreed zero-registration contract", {
  defaults <- formals(.prepare_parent_pair_input)

  expect_identical(
    names(defaults),
    c(
      "genotype", "candidate_parents", "test_ids", "population_af",
      "error_rate", "parent_role"
    )
  )
  expect_null(defaults$test_ids)
  expect_null(defaults$population_af)
  expect_identical(defaults$error_rate, 0.01)
  expect_identical(defaults$parent_role, "pair")
})

test_that("prepares zero-registration inputs from genotype rows and candidates", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  prepared <- NULL
  expect_silent(
    prepared <- .prepare_parent_pair_input(genotype, candidates)
  )

  expect_named(
    prepared,
    c(
      "test_ids", "candidate_parents", "population_af", "error_rate",
      "background_metadata"
    )
  )
  expect_identical(prepared$test_ids, c("T1", "T2", "EXTRA"))
  expect_identical(prepared$candidate_parents, candidates)
  expect_identical(names(prepared$population_af), colnames(genotype))
  expect_equal(
    unname(prepared$population_af),
    unname(candidate_only_af(genotype, candidates))
  )
  expect_identical(
    unname(prepared$error_rate),
    rep(0.01, ncol(genotype))
  )
  expect_named(
    prepared$background_metadata,
    discovery_background_fields
  )
  expect_identical(
    prepared$background_metadata$frequency_source,
    "candidate_parents_unvalidated"
  )
  expect_identical(
    prepared$background_metadata$sample_ids,
    candidates$parent_id
  )
  expect_identical(
    prepared$background_metadata$marker_ids,
    colnames(genotype)
  )
  expect_identical(
    prepared$background_metadata$n_reference_samples,
    20L
  )
  expect_identical(
    prepared$background_metadata$n_all_missing_markers,
    0L
  )
  expect_identical(
    prepared$background_metadata$candidate_observation_counts,
    candidate_observation_counts(genotype, candidates)
  )
  expect_identical(
    prepared$background_metadata$zero_observation_candidate_ids,
    character(0)
  )
})

test_that("frequency estimation excludes tests and unrelated genotype rows", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)
  expected <- unname(candidate_only_af(genotype, candidates))

  changed <- genotype
  changed[c("T1", "T2", "EXTRA"), ] <- 2

  requested <- NULL
  expect_silent(
    requested <- .prepare_parent_pair_input(
      changed, candidates,
      test_ids = "T1"
    )
  )
  expect_equal(unname(requested$population_af), expected)
  expect_identical(requested$test_ids, "T1")
  expect_identical(
    requested$background_metadata$sample_ids,
    candidates$parent_id
  )
  expect_identical(
    requested$background_metadata$n_reference_samples,
    20L
  )

  default <- NULL
  expect_silent(
    default <- .prepare_parent_pair_input(changed, candidates)
  )
  expect_equal(unname(default$population_af), expected)
  expect_identical(default$test_ids, c("T1", "T2", "EXTRA"))
})

test_that("all-missing candidate markers use frequency 0.5 and are counted", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)
  genotype[candidates$parent_id, "M2"] <- NA_real_
  attr(candidates, "geno") <- genotype[candidates$parent_id, , drop = FALSE]

  captured <- capture_discovery_warnings(
    .prepare_parent_pair_input(genotype, candidates)
  )
  prepared <- captured$value
  message <- normalize_discovery_warning(captured$warnings)

  expect_length(captured$warnings, 1L)
  expect_true(grepl("1 marker has no candidate-parent observations", message, fixed = TRUE))
  expect_true(grepl("received allele frequency 0.5", message, fixed = TRUE))
  expect_true(grepl("M2", message, fixed = TRUE))
  expect_false(grepl("small candidate-parent reference", message, fixed = TRUE))
  expect_identical(unname(prepared$population_af[["M2"]]), 0.5)
  other <- setdiff(colnames(genotype), "M2")
  expect_equal(
    unname(prepared$population_af[other]),
    unname(colMeans(genotype[candidates$parent_id, other, drop = FALSE]) / 2)
  )
  expect_identical(
    prepared$background_metadata$n_all_missing_markers,
    1L
  )
  expect_identical(
    prepared$background_metadata$candidate_observation_counts[["M2"]],
    0L
  )
  expect_identical(
    prepared$background_metadata$zero_observation_candidate_ids,
    character(0)
  )
})

test_that("a small candidate reference warns but still prepares inputs", {
  genotype <- discovery_genotype()
  small_ids <- c("SIRE1", "SIRE2", "DAM1", "DAM2")
  candidates <- discovery_candidates(
    genotype,
    ids = small_ids,
    roles = c("SIRE", "SIRE", "DAM", "DAM")
  )

  prepared <- NULL
  expect_warning(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c("T1", "T2", "EXTRA")
    ),
    "small candidate-parent reference"
  )

  expect_identical(
    prepared$background_metadata$n_reference_samples,
    4L
  )
  expect_equal(
    unname(prepared$population_af),
    unname(candidate_only_af(genotype, candidates))
  )
})

test_that("the small-reference warning threshold is twenty usable candidates", {
  genotype <- discovery_genotype()
  ids_19 <- c(paste0("SIRE", 1:9), paste0("DAM", 1:10))
  candidates_19 <- discovery_candidates(
    genotype,
    ids = ids_19,
    roles = c(rep("SIRE", 9L), rep("DAM", 10L))
  )

  expect_warning(
    .prepare_parent_pair_input(
      genotype, candidates_19,
      test_ids = c("T1", "T2", "EXTRA")
    ),
    "small candidate-parent reference"
  )

  candidates_20 <- discovery_candidates(genotype)
  expect_silent(
    .prepare_parent_pair_input(genotype, candidates_20)
  )
})

test_that("supplied frequencies are aligned by marker and bypass estimation", {
  genotype <- discovery_genotype()
  small_ids <- c("SIRE1", "SIRE2", "DAM1", "DAM2")
  candidates <- discovery_candidates(
    genotype,
    ids = small_ids,
    roles = c("SIRE", "SIRE", "DAM", "DAM")
  )
  supplied <- c(M3 = 0.3, M1 = 0.1, M5 = 0.5, M2 = 0.2, M4 = 0.4)

  prepared <- NULL
  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c("T1", "T2", "EXTRA"),
      population_af = supplied
    )
  )

  expect_identical(names(prepared$population_af), colnames(genotype))
  expect_equal(
    unname(prepared$population_af),
    c(0.1, 0.2, 0.3, 0.4, 0.5)
  )
  expect_identical(
    prepared$background_metadata$frequency_source,
    "user_supplied"
  )
  expect_identical(
    prepared$background_metadata$sample_ids,
    character(0)
  )
  expect_identical(
    prepared$background_metadata$n_reference_samples,
    0L
  )
  expect_identical(
    prepared$background_metadata$n_all_missing_markers,
    0L
  )
  expect_identical(
    prepared$background_metadata$candidate_observation_counts,
    candidate_observation_counts(genotype, candidates)
  )
  expect_identical(
    prepared$background_metadata$zero_observation_candidate_ids,
    character(0)
  )
})

test_that("positional and scalar frequencies follow the existing rules", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)
  positional <- c(0.1, 0.2, 0.3, 0.4, 0.5)

  prepared <- NULL
  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      population_af = positional
    )
  )
  expect_equal(unname(prepared$population_af), positional)

  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      population_af = 0.25
    )
  )
  expect_equal(
    unname(prepared$population_af),
    rep(0.25, ncol(genotype))
  )
})

test_that("frequency vectors reject misaligned or invalid values", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = c(M1 = 0.1, M2 = 0.2, M3 = 0.3, M4 = 0.4)
    ),
    "one value per marker"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = c(M1 = 0.1, M2 = 0.2, M3 = 0.3, M4 = 0.4, M6 = 0.5)
    ),
    "match the genotype marker IDs exactly"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = c(M1 = 0.1, M1 = 0.2, M2 = 0.3, M3 = 0.4, M4 = 0.5)
    ),
    "unique, non-missing marker names"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = c(M1 = 0.25)
    ),
    "named .*population_af.*scalar"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = c(0.1, 0.2)
    ),
    "scalar or have one value per marker"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = 1.5
    ),
    "must be in"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = NA_real_
    ),
    "missing"
  )
})

test_that("error rates accept scalar and marker-aligned inputs", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)
  n_markers <- ncol(genotype)

  prepared <- NULL
  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = 0.02
    )
  )
  expect_identical(unname(prepared$error_rate), rep(0.02, n_markers))

  named <- c(M4 = 0.04, M1 = 0.01, M5 = 0.05, M3 = 0.03, M2 = 0.02)
  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = named
    )
  )
  expect_equal(
    unname(prepared$error_rate),
    c(0.01, 0.02, 0.03, 0.04, 0.05)
  )

  positional <- c(0.01, 0.02, 0.03, 0.04, 0.05)
  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = positional
    )
  )
  expect_equal(unname(prepared$error_rate), positional)

  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = 0
    )
  )
  expect_identical(unname(prepared$error_rate), rep(0, n_markers))
})

test_that("error rates reject misaligned or invalid values", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = c(0.01, 0.02)
    ),
    "scalar or have one value per marker"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = c(M1 = 0.01, M2 = 0.01, M3 = 0.01, M4 = 0.01, M6 = 0.01)
    ),
    "match the genotype marker IDs exactly"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = 1
    ),
    "must be in"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = -0.1
    ),
    "must be in"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      error_rate = NA_real_
    ),
    "missing"
  )
})

test_that("candidate rosters require candidates, one sire, and one dam", {
  genotype <- discovery_genotype()

  expect_error(
    .prepare_parent_pair_input(
      genotype,
      empty_discovery_candidates(genotype)
    ),
    "at least one candidate parent"
  )

  dams_only <- discovery_candidates(
    genotype,
    ids = paste0("DAM", 1:10),
    roles = rep("DAM", 10L)
  )
  expect_error(
    .prepare_parent_pair_input(genotype, dams_only),
    "usable.*SIRE"
  )

  sires_only <- discovery_candidates(
    genotype,
    ids = paste0("SIRE", 1:10),
    roles = rep("SIRE", 10L)
  )
  expect_error(
    .prepare_parent_pair_input(genotype, sires_only),
    "usable.*DAM"
  )
})

test_that("a role with no observed calls is not usable", {
  genotype <- discovery_genotype()

  no_sire <- genotype
  no_sire[paste0("SIRE", 1:10), ] <- NA_real_
  candidates <- discovery_candidates(no_sire)
  expect_error(
    .prepare_parent_pair_input(no_sire, candidates),
    "No SIRE candidate has an observed genotype call"
  )

  no_dam <- genotype
  no_dam[paste0("DAM", 1:10), ] <- NA_real_
  candidates <- discovery_candidates(no_dam)
  expect_error(
    .prepare_parent_pair_input(no_dam, candidates),
    "No DAM candidate has an observed genotype call"
  )
})

test_that("a single-parent role requires only that role and keeps the others", {
  genotype <- discovery_genotype()
  dams_only <- discovery_candidates(
    genotype,
    ids = paste0("DAM", 1:10),
    roles = rep("DAM", 10L)
  )
  sires_only <- discovery_candidates(
    genotype,
    ids = paste0("SIRE", 1:10),
    roles = rep("SIRE", 10L)
  )

  expect_error(
    .prepare_parent_pair_input(genotype, dams_only, parent_role = "dam"),
    "Single-parent discovery requires `population_af`",
    fixed = TRUE
  )
  prepared <- .prepare_parent_pair_input(genotype, dams_only, population_af = 0.5, parent_role = "dam")
  expect_identical(prepared$candidate_parents$parent_id, paste0("DAM", 1:10))
  prepared <- .prepare_parent_pair_input(genotype, sires_only, population_af = 0.5, parent_role = "sire")
  expect_identical(prepared$candidate_parents$parent_id, paste0("SIRE", 1:10))
  expect_error(
    .prepare_parent_pair_input(genotype, sires_only, parent_role = "dam"),
    "No DAM candidate has an observed genotype call"
  )
  expect_error(
    .prepare_parent_pair_input(genotype, dams_only, parent_role = "sire"),
    "No SIRE candidate has an observed genotype call"
  )

  candidates <- discovery_candidates(genotype)
  expect_message(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      population_af = 0.5, parent_role = "dam"
    ),
    "10 candidate parents outside role DAM are not searched",
    fixed = TRUE
  )
  expect_identical(prepared$candidate_parents$parent_id, candidates$parent_id)
  expect_identical(prepared$background_metadata$frequency_source, "user_supplied")
  expect_identical(prepared$background_metadata$sample_ids, character())

  no_dam <- genotype
  no_dam[paste0("DAM", 1:10), ] <- NA_real_
  expect_error(
    suppressMessages(.prepare_parent_pair_input(
      no_dam, discovery_candidates(no_dam),
      parent_role = "dam"
    )),
    "No DAM candidate has an observed genotype call"
  )
  expect_error(
    .prepare_parent_pair_input(genotype, candidates, parent_role = "both"),
    "parent_role"
  )
})

test_that("candidate rows with no calls stay out of the frequency reference", {
  genotype <- discovery_genotype()
  genotype <- rbind(
    genotype,
    matrix(
      NA_real_,
      nrow = 1L,
      ncol = ncol(genotype),
      dimnames = list("SIRE11", colnames(genotype))
    )
  )
  candidates <- discovery_candidates(
    genotype,
    ids = c(paste0("SIRE", 1:10), "SIRE11", paste0("DAM", 1:10)),
    roles = c(rep("SIRE", 11L), rep("DAM", 10L))
  )

  captured <- capture_discovery_warnings(
    .prepare_parent_pair_input(genotype, candidates)
  )
  prepared <- captured$value
  message <- normalize_discovery_warning(captured$warnings)

  expect_length(captured$warnings, 1L)
  expect_true(grepl("1 candidate parent has no observed genotype calls", message, fixed = TRUE))
  expect_true(grepl("SIRE11", message, fixed = TRUE))
  expect_false(grepl("small candidate-parent reference", message, fixed = TRUE))
  expect_identical(
    prepared$background_metadata$sample_ids,
    c(paste0("SIRE", 1:10), paste0("DAM", 1:10))
  )
  expect_identical(
    prepared$background_metadata$n_reference_samples,
    20L
  )
  expect_identical(
    prepared$background_metadata$zero_observation_candidate_ids,
    "SIRE11"
  )
  expect_identical(
    prepared$background_metadata$candidate_observation_counts,
    candidate_observation_counts(genotype, candidates)
  )
  expect_equal(
    unname(prepared$population_af),
    unname(candidate_only_af(genotype, candidates))
  )
})

test_that("ungenotyped candidate warnings name at most five excluded IDs", {
  genotype <- discovery_genotype()
  extra_ids <- paste0("NULL", 1:7)
  genotype <- rbind(
    genotype,
    matrix(
      NA_real_,
      nrow = length(extra_ids),
      ncol = ncol(genotype),
      dimnames = list(extra_ids, colnames(genotype))
    )
  )
  candidates <- discovery_candidates(
    genotype,
    ids = c(paste0("SIRE", 1:10), paste0("DAM", 1:10), extra_ids),
    roles = c(rep("SIRE", 10L), rep("DAM", 10L), rep("SIRE", 7L))
  )

  captured <- capture_discovery_warnings(
    .prepare_parent_pair_input(genotype, candidates)
  )
  prepared <- captured$value
  message <- normalize_discovery_warning(captured$warnings)

  expect_length(captured$warnings, 1L)
  expect_true(
    grepl("7 candidate parents have no observed genotype calls", message, fixed = TRUE)
  )
  for (id in extra_ids[1:5]) {
    expect_true(grepl(id, message, fixed = TRUE))
  }
  expect_false(grepl("NULL6", message, fixed = TRUE))
  expect_false(grepl("NULL7", message, fixed = TRUE))
  expect_false(grepl("small candidate-parent reference", message, fixed = TRUE))
  expect_identical(
    prepared$background_metadata$zero_observation_candidate_ids,
    extra_ids
  )
  expect_identical(
    prepared$background_metadata$n_reference_samples,
    20L
  )
  expect_identical(
    prepared$background_metadata$candidate_observation_counts,
    candidate_observation_counts(genotype, candidates)
  )
  expect_equal(
    unname(prepared$population_af),
    unname(candidate_only_af(genotype, candidates))
  )
})

test_that("supplied frequencies still warn about ungenotyped candidates", {
  genotype <- discovery_genotype()
  genotype <- rbind(
    genotype,
    matrix(
      NA_real_,
      nrow = 1L,
      ncol = ncol(genotype),
      dimnames = list("NULL1", colnames(genotype))
    )
  )
  candidates <- discovery_candidates(
    genotype,
    ids = c(paste0("SIRE", 1:10), paste0("DAM", 1:10), "NULL1"),
    roles = c(rep("SIRE", 10L), rep("DAM", 10L), "DAM")
  )
  supplied <- c(M1 = 0.1, M2 = 0.2, M3 = 0.3, M4 = 0.4, M5 = 0.5)

  captured <- capture_discovery_warnings(
    .prepare_parent_pair_input(
      genotype, candidates,
      population_af = supplied
    )
  )
  prepared <- captured$value
  message <- normalize_discovery_warning(captured$warnings)

  expect_length(captured$warnings, 1L)
  expect_true(
    grepl("1 candidate parent has no observed genotype calls", message, fixed = TRUE)
  )
  expect_true(grepl("NULL1", message, fixed = TRUE))
  expect_false(grepl("allele frequency", message, fixed = TRUE))
  expect_identical(
    prepared$background_metadata$frequency_source,
    "user_supplied"
  )
  expect_identical(
    prepared$background_metadata$sample_ids,
    character(0)
  )
  expect_identical(
    prepared$background_metadata$n_all_missing_markers,
    0L
  )
  expect_identical(
    prepared$background_metadata$zero_observation_candidate_ids,
    "NULL1"
  )
  expect_identical(
    prepared$background_metadata$candidate_observation_counts,
    candidate_observation_counts(genotype, candidates)
  )
  expect_equal(
    unname(prepared$population_af),
    unname(supplied)
  )
})

test_that("numeric candidate IDs are returned as character", {
  expect_prepared_candidate_ids("numeric")
})

test_that("factor candidate IDs are returned as character", {
  expect_prepared_candidate_ids("factor")
})

test_that("numeric candidate IDs keep downstream lookup by ID", {
  expect_discovery_id_lookup("numeric")
})

test_that("factor candidate IDs keep downstream lookup by ID", {
  expect_discovery_id_lookup("factor")
})

test_that("candidate genotypes must match the genotype matrix", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  changed <- candidates
  changed_geno <- attr(changed, "geno")
  changed_geno[1L, 1L] <- (changed_geno[1L, 1L] + 1) %% 3
  attr(changed, "geno") <- changed_geno
  expect_error(
    .prepare_parent_pair_input(genotype, changed),
    "must match the candidate rows in `genotype`"
  )

  reordered <- candidates
  attr(reordered, "geno") <- attr(reordered, "geno")[
    , rev(colnames(genotype)), drop = FALSE
  ]
  expect_error(
    .prepare_parent_pair_input(genotype, reordered),
    "marker IDs do not match"
  )

  shortened <- candidates
  attr(shortened, "geno") <- attr(shortened, "geno")[, 1:4, drop = FALSE]
  expect_error(
    .prepare_parent_pair_input(genotype, shortened),
    "one column per genotype marker"
  )

  missing <- candidates
  missing_geno <- attr(missing, "geno")
  rownames(missing_geno)[1L] <- "GHOST"
  missing$parent_id[1L] <- "GHOST"
  attr(missing, "geno") <- missing_geno
  expect_error(
    .prepare_parent_pair_input(genotype, missing),
    "not found in `genotype`"
  )

  shuffled <- candidates[c(2:20, 1L), ]
  expect_error(
    .prepare_parent_pair_input(genotype, shuffled),
    "same order as"
  )
})

test_that("duplicate candidate IDs and invalid roles are rejected", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  # One individual placed in both roles must not become a self-pair.
  duplicate <- candidates
  duplicate$parent_id[2L] <- duplicate$parent_id[1L]
  duplicate$role[2L] <- "DAM"
  duplicate_geno <- attr(duplicate, "geno")
  rownames(duplicate_geno)[2L] <- duplicate$parent_id[2L]
  attr(duplicate, "geno") <- duplicate_geno
  expect_error(
    .prepare_parent_pair_input(genotype, duplicate),
    "unique and non-missing"
  )

  bad_role <- candidates
  bad_role$role[1L] <- "BOTH"
  expect_error(
    .prepare_parent_pair_input(genotype, bad_role),
    "SIRE.*DAM"
  )
})

test_that("dosage encoding is enforced for genotype and candidate genotypes", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  bad_genotype <- genotype
  bad_genotype[1L, 1L] <- 3
  expect_error(
    .prepare_parent_pair_input(bad_genotype, candidates),
    "dosage encoding"
  )

  bad_candidates <- candidates
  bad_candidate_geno <- attr(bad_candidates, "geno")
  bad_candidate_geno[1L, 1L] <- -1
  attr(bad_candidates, "geno") <- bad_candidate_geno
  expect_error(
    .prepare_parent_pair_input(genotype, bad_candidates),
    "dosage encoding"
  )
})

test_that("test individuals must be non-empty, unique, present, and non-candidates", {
  genotype <- discovery_genotype()
  candidates <- discovery_candidates(genotype)

  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = character(0)
    ),
    "No test individuals"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c("T1", "T1")
    ),
    "unique individual IDs"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c("T1", "")
    ),
    "non-empty"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c("T1", "GHOST")
    ),
    "not found"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c("T1", "SIRE1")
    ),
    "must not also be candidate parents"
  )
  expect_error(
    .prepare_parent_pair_input(
      genotype[candidates$parent_id, , drop = FALSE],
      candidates
    ),
    "No test individuals"
  )

  prepared <- NULL
  expect_silent(
    prepared <- .prepare_parent_pair_input(
      genotype, candidates,
      test_ids = c(first = "T1", second = "T2")
    )
  )
  expect_identical(prepared$test_ids, c("T1", "T2"))
  expect_null(names(prepared$test_ids))
})
