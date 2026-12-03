# test-registered-cross-discovery.R — Registered-parent cross candidates

test_cross_child <- function(sire, dam) {
  sire_allele <- stats::rbinom(length(sire), 1L, sire / 2)
  dam_allele <- stats::rbinom(length(dam), 1L, dam / 2)
  sire_allele + dam_allele
}

.registered_cross_scenario <- function(seed = 1701L, n_markers = 600L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  parent_genotype <- matrix(
    stats::rbinom(4L * n_markers, 2L, 0.5),
    nrow = 4L,
    dimnames = list(c("S1", "D1", "S2", "D2"), marker_ids)
  )
  unsampled <- matrix(
    stats::rbinom(2L * n_markers, 2L, 0.5),
    nrow = 2L
  )
  test_genotype <- rbind(
    T_CROSS_1 = test_cross_child(parent_genotype["S1", ], parent_genotype["D2", ]),
    T_CROSS_2 = test_cross_child(parent_genotype["S1", ], parent_genotype["D2", ]),
    T_F1 = test_cross_child(parent_genotype["S1", ], parent_genotype["D1", ]),
    T_UNKNOWN = test_cross_child(unsampled[1L, ], unsampled[2L, ]),
    T_SHARED_SIRE = test_cross_child(parent_genotype["S1", ], unsampled[2L, ])
  )
  genotype <- rbind(parent_genotype, test_genotype)
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("S1", "S2"),
    dam_id = c("D1", "D2"),
    stringsAsFactors = FALSE
  )
  list(genotype = genotype, parents = parents)
}

.registered_parent_entries <- function(
  scenario, family_ids = scenario$parents$family_id) {
  rows <- scenario$parents[
    match(family_ids, scenario$parents$family_id),
    ,
    drop = FALSE
  ]
  entries <- lapply(seq_len(nrow(rows)), function(index) {
    list(
      family_id = rows$family_id[[index]],
      sire_id = rows$sire_id[[index]],
      dam_id = rows$dam_id[[index]],
      sire_geno = scenario$genotype[rows$sire_id[[index]], ],
      dam_geno = scenario$genotype[rows$dam_id[[index]], ]
    )
  })
  names(entries) <- rows$family_id
  entries
}

.registered_cross_candidates <- function(
  scenario, policy = "annotate", parent_check = NULL,
  family_ids = scenario$parents$family_id) {
  entries <- .registered_parent_entries(scenario, family_ids)
  catalog <- .reg_parent_records(
    parent_entries = entries,
    parent_check = parent_check,
    policy = policy
  )
  records <- catalog$records
  candidates <- .reg_cross_candidates(
    records[records$role == "sire", , drop = FALSE],
    records[records$role == "dam", , drop = FALSE],
    entries
  )
  list(entries = entries, catalog = catalog, candidates = candidates)
}

test_that("shared candidate generation pairs unregistered parent records", {
  scenario <- .registered_cross_scenario()
  generated <- .registered_cross_candidates(scenario)

  expect_setequal(
    generated$candidates$proposed_family_id,
    c("VIRTUAL:S1xD2", "VIRTUAL:S2xD1")
  )
  expect_true(all(
    generated$candidates$candidate_reference_class == "NOT_CHECKED"
  ))

  scored <- .score_registered_crosses(
    genotype = scenario$genotype,
    candidates = generated$candidates,
    test_ids = c("T_CROSS_1", "T_F1"),
    error_rate = rep(0.001, ncol(scenario$genotype)),
    population_af = rep(0.5, ncol(scenario$genotype)),
    backend = "R"
  )
  expect_identical(
    dimnames(scored$loglik),
    list(
      c("T_CROSS_1", "T_F1"),
      generated$candidates$proposed_family_id
    )
  )
  expect_identical(
    colnames(scored$loglik)[which.max(scored$loglik["T_CROSS_1", ])],
    "VIRTUAL:S1xD2"
  )
})

test_that("compiled cross scoring matches the pure-R truth oracle", {
  scenario <- .registered_cross_scenario(n_markers = 173L)
  generated <- .registered_cross_candidates(scenario)
  arguments <- list(
    genotype = scenario$genotype,
    candidates = generated$candidates,
    test_ids = c("T_CROSS_1", "T_F1", "T_UNKNOWN", "T_SHARED_SIRE"),
    population_af = rep(0.5, ncol(scenario$genotype)),
    error_rate = seq(0.001, 0.01, length.out = ncol(scenario$genotype))
  )

  expected <- do.call(
    .score_registered_crosses,
    c(arguments, list(backend = "R"))
  )
  observed <- do.call(
    .score_registered_crosses,
    c(arguments, list(backend = "cpp"))
  )

  expect_identical(dimnames(observed$loglik), dimnames(expected$loglik))
  expect_equal(
    observed$loglik,
    expected$loglik,
    tolerance = 1e-10
  )
  expect_identical(observed$effective, expected$effective)
  expect_equal(
    observed$conflict,
    expected$conflict,
    tolerance = 0
  )
  expect_identical(
    observed$conflict_effective,
    expected$conflict_effective
  )
  expect_identical(
    attr(observed$conflict, "effective_marker_count"),
    observed$conflict_effective
  )
  expect_identical(
    attr(expected$conflict, "effective_marker_count"),
    expected$conflict_effective
  )
  expect_identical(observed$backend_used, "cpp")
  expect_identical(expected$backend_used, "R")
})

test_that("all registered combinations produce an empty candidate set", {
  scenario <- .registered_cross_scenario()
  generated <- .registered_cross_candidates(scenario, family_ids = "F1")

  expect_equal(nrow(generated$candidates), 0L)
  scored <- .score_registered_crosses(
    genotype = scenario$genotype,
    candidates = generated$candidates,
    test_ids = "T_F1",
    error_rate = rep(0.001, ncol(scenario$genotype)),
    population_af = rep(0.5, ncol(scenario$genotype)),
    backend = "R"
  )
  expect_identical(dim(scored$loglik), c(1L, 0L))
  expect_null(colnames(scored$loglik))
})

test_that("virtual family IDs remain unique when parent IDs contain separators", {
  candidates <- .reg_cross_candidates(
    data.frame(parent_id = c("A", "AxB"), role = "sire"),
    data.frame(parent_id = c("BxC", "C"), role = "dam"),
    list()
  )

  expect_identical(anyDuplicated(candidates$proposed_family_id), 0L)
})

test_that("parent ref_check policies act on shared parent records", {
  scenario <- .registered_cross_scenario(n_markers = 120L)
  parent_check <- data.frame(
    family_id = c("F1", "F2"),
    status = c("POSSIBLE_ERROR", "SUPPORTED"),
    stringsAsFactors = FALSE
  )

  strict <- .registered_cross_candidates(
    scenario,
    policy = "exclude_flagged",
    parent_check = parent_check
  )
  expect_setequal(strict$catalog$excluded$parent_id, c("S1", "D1"))
  expect_true(all(strict$catalog$excluded$reference_class == "FLAGGED"))
  expect_setequal(strict$catalog$records$parent_id, c("S2", "D2"))
  expect_setequal(strict$catalog$records$reference_class, "SUPPORTED")
  expect_equal(nrow(strict$candidates), 0L)

  annotated <- .registered_cross_candidates(
    scenario,
    policy = "annotate",
    parent_check = parent_check
  )
  expect_equal(nrow(annotated$catalog$excluded), 0L)
  expect_setequal(
    annotated$catalog$records$parent_id,
    c("S1", "S2", "D1", "D2")
  )
  flagged <- match(
    c("S1", "D1"),
    annotated$catalog$records$parent_id
  )
  expect_identical(
    annotated$catalog$records$reference_class[flagged],
    c("FLAGGED", "FLAGGED")
  )
  expect_setequal(
    annotated$candidates$proposed_family_id,
    c("VIRTUAL:S1xD2", "VIRTUAL:S2xD1")
  )
  expect_true(all(
    annotated$candidates$candidate_reference_class == "FLAGGED"
  ))

  unverified_check <- parent_check
  unverified_check$status <- c("INSUFFICIENT_INFORMATION", "SUPPORTED")
  unverified <- .registered_cross_candidates(
    scenario,
    policy = "exclude_flagged",
    parent_check = unverified_check
  )
  expect_equal(nrow(unverified$catalog$excluded), 0L)
  unverified_rows <- match(
    c("S1", "D1"),
    unverified$catalog$records$parent_id
  )
  expect_identical(
    unverified$catalog$records$reference_class[unverified_rows],
    c("UNVERIFIED", "UNVERIFIED")
  )
  expect_true(all(
    unverified$candidates$candidate_reference_class == "UNVERIFIED"
  ))
})

test_that("cross-candidate scoring never requests conflict_probability", {
  testthat::skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "the compiled predictive kernel is not available"
  )

  find_call <- function(expr, name) {
    if (is.call(expr)) {
      if (identical(expr[[1L]], as.name(name))) {
        return(expr)
      }
      parts <- as.list(expr)
      for (index in seq_along(parts)[-1L]) {
        hit <- find_call(parts[[index]], name)
        if (!is.null(hit)) {
          return(hit)
        }
      }
    }
    NULL
  }

  kernel_call <- find_call(body(.cross_scores_cpp), ".Call")
  expect_false(is.null(kernel_call))
  expect_identical(kernel_call[[2L]], "family_predictive_scores_cpp")
  positional <- as.list(kernel_call)[-(1:2)]
  tags <- names(positional)
  positional <- positional[is.null(tags) | !nzchar(tags)]
  expect_length(positional, 11L)
  # The kernel signature ends with return_model, request_conflict_probability.
  # Cross-candidate scoring must keep both FALSE: asking for the matrix here
  # would allocate one family-by-marker matrix for every discarded
  # unregistered cross in the cartesian product.
  expect_identical(positional[[10L]], FALSE)
  expect_identical(positional[[11L]], FALSE)

  scenario <- .registered_cross_scenario(n_markers = 60L)
  cross_parents <- list(
    NEW_1 = list(
      family_id = "NEW_1",
      sire_id = "S1",
      dam_id = "D2",
      sire_geno = scenario$genotype["S1", ],
      dam_geno = scenario$genotype["D2", ]
    )
  )
  class(cross_parents) <- "sibswift_parents"
  scored <- .cross_scores_cpp(
    genotype = scenario$genotype,
    parents = cross_parents,
    test_ids = c("T_CROSS_1", "T_F1"),
    error_rate = rep(0.001, ncol(scenario$genotype)),
    population_af = rep(0.5, ncol(scenario$genotype))
  )
  expect_identical(
    names(scored),
    c(
      "loglik",
      "log_bf",
      "effective",
      "relationship_effective",
      "paternal_half_sib_loglik",
      "maternal_half_sib_loglik"
    )
  )
  expect_false("conflict_probability" %in% names(scored))
})
