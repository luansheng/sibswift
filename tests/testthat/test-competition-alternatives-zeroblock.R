testthat::skip_on_cran()
# ============================================================================
# test-competition-alternatives-zeroblock.R — Design section 4.6.3 / 3.3.1 in
# the implementation.
#
# A registered family with no offspring evidence of its own (`2P+0O`, `1P+0O`)
# is scored and diagnosed, competes for the family ranking and enters the
# relation alternative sets. Whether it may write a `family_id` is the separate
# question of design 3.3.1: a `1P+0O` record never does, and a `2P+0O` record
# does only where the reference already authorised it. Section 12.1 pins
# the four behaviours that adding such candidates must leave untouched:
# shared parents, equivalent candidates, an unbindable candidate winning, and
# the isolation of parents the reference check concluded wrong.
#
# Design 3.3.1 also fixes which records the default allele frequency is
# estimated from: the formally bindable families, not the zero-reference-sibling layer
# that is scored against it. Adding a candidate therefore cannot move the
# numbers the formal families are scored with, while it can still move their
# gaps and refusals, because it does compete in their alternative sets.
# ============================================================================

.zb_child <- function(sire, dam, n = 1L) {
  out <- t(vapply(seq_len(n), function(i) {
    stats::rbinom(length(sire), 1L, sire / 2) +
      stats::rbinom(length(sire), 1L, dam / 2)
  }, numeric(length(sire))))
  colnames(out) <- names(sire)
  out
}

# Three registered families: F1 and F2 carry two confirmed offspring each, F3
# carries none unless `candidate_ref_sibs` says otherwise. A fourth, unregistered
# pair supplies the unknown-origin individuals. The allele frequencies are held
# fixed and handed to the run, so a control run that drops F3 changes the
# candidate set and nothing else.
.zb_scenario <- function(seed = 20261008L, n_markers = 300L, n_offspring = 4L,
                         n_unknown = 2L, candidate_ref_sibs = 0L) {
  set.seed(seed)
  marker_ids <- paste0("SNP", seq_len(n_markers))
  af <- stats::runif(n_markers, 0.1, 0.9)
  names(af) <- marker_ids
  founders <- matrix(
    stats::rbinom(8L * n_markers, 2L, af),
    nrow = 8L,
    dimnames = list(
      c("S1", "D1", "S2", "D2", "S3", "D3", "U1", "U2"),
      marker_ids
    )
  )
  ref_sib_blocks <- list(
    .zb_child(founders["S1", ], founders["D1", ], 2L),
    .zb_child(founders["S2", ], founders["D2", ], 2L)
  )
  ref_sib_ids <- list(c("A1_1", "A1_2"), c("A2_1", "A2_2"))
  if (candidate_ref_sibs > 0L) {
    ref_sib_blocks[[3L]] <- .zb_child(
      founders["S3", ], founders["D3", ], candidate_ref_sibs
    )
    ref_sib_ids[[3L]] <- paste0("A3_", seq_len(candidate_ref_sibs))
  }
  ref_sibs <- do.call(rbind, ref_sib_blocks)
  rownames(ref_sibs) <- unlist(ref_sib_ids)
  offspring <- do.call(rbind, list(
    .zb_child(founders["S1", ], founders["D1", ], n_offspring),
    .zb_child(founders["S2", ], founders["D2", ], n_offspring),
    .zb_child(founders["S3", ], founders["D3", ], n_offspring)
  ))
  rownames(offspring) <- c(
    paste0("F1_OFF", seq_len(n_offspring)),
    paste0("F2_OFF", seq_len(n_offspring)),
    paste0("F3_OFF", seq_len(n_offspring))
  )
  unknown <- .zb_child(founders["U1", ], founders["U2", ], n_unknown)
  rownames(unknown) <- paste0("UNK", seq_len(n_unknown))
  genotype <- rbind(founders, ref_sibs, offspring, unknown)
  storage.mode(genotype) <- "integer"
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("F1", "F2", "F3"),
      sire_id = c("S1", "S2", "S3"),
      dam_id = c("D1", "D2", "D3"),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = unlist(ref_sib_ids),
      family_id = rep(
        c("F1", "F2", "F3")[seq_along(ref_sib_ids)],
        lengths(ref_sib_ids)
      ),
      weight = 1,
      stringsAsFactors = FALSE
    ),
    test_ids = c(rownames(offspring), rownames(unknown)),
    population_af = af,
    families = c("F1", "F2", "F3")
  )
}

.zb_assign <- function(scenario, error_rate = 0,
                       population_af = scenario$population_af,
                       research_candidates = NULL, ...) {
  control <- list()
  if (!is.null(research_candidates)) {
    control$research_candidates <- research_candidates
  }
  suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    population_af = population_af,
    error_rate = error_rate,
    backend = "R",
    control = control,
    ...
  ))
}

.zb_control <- function(scenario, error_rate = 0,
                        population_af = scenario$population_af, ...) {
  suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents[scenario$parents$family_id != "F3", ],
    ref_sibs = scenario$ref_sibs[scenario$ref_sibs$family_id != "F3", ],
    test_ids = scenario$test_ids,
    population_af = population_af,
    error_rate = error_rate,
    backend = "R",
    ...
  ))
}

.zb_rows <- function(result, ids) {
  result$assignment[match(ids, result$assignment$individual_id), , drop = FALSE]
}

test_that("a zero-reference-sibling family is scored as a research candidate and never bound", {
  scenario <- .zb_scenario()
  result <- .zb_assign(scenario)
  table_value <- result$reference_family_table
  row <- table_value[table_value$family_id == "F3", ]
  f3_offspring <- paste0("F3_OFF", 1:4)

  # Design 3.3.1: the tier restricts the label, not the scoring.
  expect_identical(row$reference_composition, "2P+0O")
  expect_false(row$reference_assignment_ready)
  expect_false(row$assignment_ready)
  expect_identical(row$qualification_tier, "RESEARCH_CANDIDATE")
  expect_true("F3" %in% colnames(result$score_matrix))
  expect_true(all(vapply(
    result$topk[f3_offspring],
    function(ranked) "F3" %in% ranked$family_id,
    logical(1)
  )))

  # Design 4.6.3: no external identity evidence, so no formal `family_id`.
  expect_false(any(result$assignment$assigned_family == "F3", na.rm = TRUE))
  expect_true(all(vapply(
    result$topk,
    function(ranked) {
      all(is.na(ranked$assigned_family[ranked$family_id == "F3"]) |
        ranked$assigned_family[ranked$family_id == "F3"] != "F3")
    },
    logical(1)
  )))

  # Design 6.3.1: the frozen ref_check carries the same verdict, column by column.
  ref_check <- suppressMessages(check_reference_records(
    scenario$genotype,
    scenario$parents,
    scenario$ref_sibs,
    population_af = scenario$population_af,
    error_rate = 0,
    min_effective_markers = 20
  ))
  frozen <- ref_check$families
  expect_identical(
    frozen$qualification_tier,
    table_value$qualification_tier[match(frozen$family_id, table_value$family_id)]
  )
  scored <- colnames(result$score_matrix)
  expect_setequal(frozen$family_id[frozen$qualification_tier != "EXCLUDED"], scored)
  excluded <- frozen$family_id[frozen$qualification_tier == "EXCLUDED"]
  expect_false(any(excluded %in% scored))
  expect_true(all(frozen$exclusion_reason[frozen$qualification_tier == "EXCLUDED"] != ""))
  expect_true(all(frozen$exclusion_basis[frozen$qualification_tier == "EXCLUDED"] != ""))
})

test_that("an unbindable candidate winning is rejected, not passed down to the next family", {
  scenario <- .zb_scenario()
  result <- .zb_assign(scenario)
  ids <- paste0("F3_OFF", 1:4)
  rows <- .zb_rows(result, ids)

  expect_true(all(rows$status == "REJECT"))
  expect_identical(unique(rows$assigned_family), "REJECT")
  expect_true(all(grepl("reference_family_not_ready;", rows$reject_reason, fixed = TRUE)))
  expect_false(any(grepl("insufficient_gap", rows$reject_reason, fixed = TRUE)))

  for (id in ids) {
    ranked <- result$topk[[id]]
    expect_identical(ranked$family_id[[1]], "F3")
    # The next family is bindable and stays unbound: the ranking does not
    # hand the individual to the runner-up.
    expect_true(ranked$family_id[[2]] %in% c("F1", "F2"))
  }
  expect_true(all(.zb_rows(result, paste0("F1_OFF", 1:4))$assigned_family == "F1"))
  expect_true(all(.zb_rows(result, paste0("F2_OFF", 1:4))$assigned_family == "F2"))
})

test_that("the same family with offspring evidence binds normally", {
  # The refusal above is about missing evidence, not about the family.
  scenario <- .zb_scenario(candidate_ref_sibs = 2L)
  result <- .zb_assign(scenario)
  row <- result$reference_family_table[
    result$reference_family_table$family_id == "F3", ]
  rows <- .zb_rows(result, paste0("F3_OFF", 1:4))

  expect_identical(row$reference_composition, "2P+2O")
  expect_true(row$assignment_ready)
  expect_identical(row$qualification_tier, "FORMAL")
  expect_true(all(rows$assigned_family == "F3"))
  expect_true(all(rows$status == "ASSIGNED"))
})

test_that("the candidate mask follows the section 4.6.3 inclusion conditions", {
  mask <- get(".research_candidate_mask", envir = asNamespace(test_pkg_name()))
  families <- data.frame(
    family_id = c("A", "B", "C", "D", "E", "F"),
    reference_composition = c("2P+0O", "2P+0O", "1P+0O", "1P+0O", "0P+2O", "0P+0O"),
    parent_status = c("INSUFFICIENT_INFORMATION", "CONTRADICTED", "PASS", "PASS",
      "INSUFFICIENT_INFORMATION", "INSUFFICIENT_INFORMATION"),
    stringsAsFactors = FALSE
  )
  keep <- mask(families, scoring_parent_n = c(2L, 2L, 1L, 1L, 0L, 0L))
  # A `2P+0O` family competes; once the reference check has concluded a parent wrong it
  # carries no explanation to compete with. A `1P+0O` family competes in every
  # case, and `0P+*O` is outside the section. The mask reads the composition
  # alone, so external trust does not move a family out of it -- whether such a
  # family may carry a label is the separate question below.
  expect_identical(keep, c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE))
})

test_that("external trust decides the label, not the tier", {
  # Design 3.3.1: the tier records what the genotype evidence says, so a
  # `2P+0O` record stays a research candidate however the reference was
  # trusted; `reference_assignment_ready` is what the run was allowed to do.
  non_binding <- get(".non_binding_families", envir = asNamespace(test_pkg_name()))
  families <- data.frame(
    family_id = c("authorised_pair", "bare_pair", "trusted_single", "full"),
    reference_composition = c("2P+0O", "2P+0O", "1P+0O", "2P+3O"),
    reference_assignment_ready = c(TRUE, FALSE, TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  expect_identical(
    non_binding(families),
    c(FALSE, TRUE, TRUE, FALSE)
  )
  # The cohort-aware diagnostic can use activation only for a `2P+0O` record;
  # the single-parent record stays out either way.
  families$joint_activated <- c(FALSE, TRUE, TRUE, FALSE)
  expect_identical(
    non_binding(families, include_cohort = TRUE),
    c(FALSE, FALSE, TRUE, FALSE)
  )
})

test_that("a trusted zero-reference-sibling record keeps the label it always had", {
  # The unchecked route's blanket trust and `allow_unverified_parents = TRUE`
  # are the caller's explicit external trust (design 6.3.1), so a `2P+0O`
  # record binds there exactly as it did before the tier became
  # composition-based -- while still being published as a research candidate.
  scenario <- .zb_scenario()
  offspring <- paste0("F3_OFF", 1:4)

  unchecked <- .zb_assign(scenario, reference_policy = "none")
  row <- unchecked$reference_family_table[
    unchecked$reference_family_table$family_id == "F3", ]
  expect_identical(row$reference_composition, "2P+0O")
  expect_true(row$reference_assignment_ready)
  expect_true(row$assignment_ready)
  expect_identical(row$qualification_tier, "RESEARCH_CANDIDATE")
  expect_true(all(.zb_rows(unchecked, offspring)$assigned_family == "F3"))

  trusted <- suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    population_af = scenario$population_af,
    error_rate = 0,
    backend = "R",
    reference_check = suppressMessages(check_reference_records(
      scenario$genotype,
      scenario$parents,
      scenario$ref_sibs,
      population_af = scenario$population_af,
      error_rate = 0,
      min_effective_markers = 20,
      allow_unverified_parents = TRUE
    ))
  ))
  row <- trusted$reference_family_table[
    trusted$reference_family_table$family_id == "F3", ]
  expect_identical(row$qualification_tier, "RESEARCH_CANDIDATE")
  expect_true(row$assignment_ready)
  expect_true(all(.zb_rows(trusted, offspring)$assigned_family == "F3"))
  # The other two families are untouched by the authorisation.
  expect_true(all(.zb_rows(trusted, paste0("F1_OFF", 1:4))$assigned_family == "F1"))
})

test_that("removing the candidate leaves the frozen decisions untouched", {
  scenario <- .zb_scenario()
  with_candidate <- .zb_assign(scenario)
  control <- .zb_control(scenario)

  expect_false("F3" %in% colnames(control$score_matrix))
  expect_true("F3" %in% colnames(with_candidate$score_matrix))

  columns <- c("assigned_family", "status", "reject_reason")
  shared <- .zb_rows(with_candidate, scenario$test_ids[1:8])
  reference <- .zb_rows(control, scenario$test_ids[1:8])
  for (column in columns) {
    expect_identical(shared[[column]], reference[[column]], info = column)
  }
  # Attribute the run-level change item by item: only the candidate's own
  # offspring move, and they move from unassigned noise to the explicit
  # "not ready" refusal. Every other row, including both unknown-origin
  # individuals, keeps its reason token for token.
  moved <- with_candidate$assignment$individual_id[
    with_candidate$assignment$reject_reason != control$assignment$reject_reason
  ]
  expect_setequal(moved, paste0("F3_OFF", 1:4))
  expect_true(all(grepl(
    "reference_family_not_ready;",
    with_candidate$assignment$reject_reason[with_candidate$assignment$individual_id %in% moved],
    fixed = TRUE
  )))
})

test_that("a noisy run moves exactly the rows where the candidate ranks", {
  # Section 4.6.3 additive contract, second half: with genotyping error the
  # candidate can take the runner-up slot and move the second-family gap, so
  # the movement is attributed item by item instead of being asserted away.
  scenario <- .zb_scenario()
  noisy <- .zb_assign(scenario, error_rate = 0.01)
  control <- .zb_control(scenario, error_rate = 0.01)

  # No assignment or status flips, on any row.
  expect_identical(noisy$assignment$assigned_family, control$assignment$assigned_family)
  expect_identical(noisy$assignment$status, control$assignment$status)

  changed <- noisy$assignment$individual_id[
    noisy$assignment$reject_reason != control$assignment$reject_reason
  ]
  expect_gt(length(changed), 0L)
  ranked <- vapply(
    noisy$topk,
    function(ranked_row) {
      "F3" %in% ranked_row$family_id[seq_len(min(2L, nrow(ranked_row)))]
    },
    logical(1)
  )
  # Every row whose reason moved is a row the candidate ranks in; the
  # candidate cannot reach a row it does not compete for.
  expect_true(all(changed %in% names(ranked)[ranked]))
  expect_true(all(
    noisy$assignment$status[noisy$assignment$individual_id %in% changed] == "REJECT"
  ))
})

test_that("the default frequency is estimated without the research layer", {
  # Design 3.3.1 (adjudication of 2026-10-08, Q2): one frequency serves every
  # hypothesis, and the zero-reference-sibling layer is scored against it without helping
  # to estimate it. A candidate therefore cannot move the frequency the formal
  # families are scored with. It can still move their gaps and refusals, since
  # it does join their alternative sets -- that half is the attribution test
  # below.
  scenario <- .zb_scenario()
  with_candidate <- .zb_assign(scenario, error_rate = 0.01, population_af = NULL)
  control <- .zb_control(scenario, error_rate = 0.01, population_af = NULL)

  # The estimation sample is the formally bindable families' parents and
  # reference siblings; F3 has nothing bindable and contributes only itself to the
  # ranking. The control run, with F3 gone, estimates from the same records.
  bindable <- c("S1", "D1", "A1_1", "A1_2", "S2", "D2", "A2_1", "A2_2")
  expect_setequal(with_candidate$background_metadata$sample_ids, bindable)
  expect_setequal(control$background_metadata$sample_ids, bindable)
  expect_identical(
    with_candidate$background_metadata$frequency_source,
    "reference_records_unvalidated"
  )
  expected_af <- colMeans(scenario$genotype[bindable, , drop = FALSE]) / 2
  expect_equal(
    unname(with_candidate$params$population_af),
    unname(expected_af),
    tolerance = 1e-12
  )

  # One frequency in both runs, so the formal families' scores are the same
  # numbers in both -- the movement the layer causes is decision-level, not
  # score-level.
  expect_identical(
    with_candidate$params$population_af,
    control$params$population_af
  )

  # And what the formal families were scored with is untouched by the
  # candidate being scored alongside them.
  formal <- c("F1", "F2")
  expect_identical(
    with_candidate$score_matrix[, formal, drop = FALSE],
    control$score_matrix[, formal, drop = FALSE]
  )
  expect_identical(
    with_candidate$conditional_score_matrix[, formal, drop = FALSE],
    control$conditional_score_matrix[, formal, drop = FALSE]
  )
  expect_identical(
    with_candidate$assignment$assigned_family,
    control$assignment$assigned_family
  )
  expect_identical(with_candidate$assignment$status, control$assignment$status)
})

test_that("the movement the default-frequency run does show is attributable", {
  # Second half of the same adjudication: fixing the frequency removes the
  # movement background frequency changes would have caused; it does not make
  # the run identical. Every moved row has to be one the candidate competes
  # for, and every moved token has to be the refusal to bind it.
  scenario <- .zb_scenario()
  with_candidate <- .zb_assign(scenario, error_rate = 0.01, population_af = NULL)
  control <- .zb_control(scenario, error_rate = 0.01, population_af = NULL)

  moved <- with_candidate$assignment$individual_id[
    with_candidate$assignment$reject_reason != control$assignment$reject_reason
  ]
  expect_gt(length(moved), 0L)
  competing <- vapply(
    with_candidate$topk,
    function(ranked) "F3" %in% ranked$family_id,
    logical(1)
  )
  expect_true(all(moved %in% names(competing)[competing]))

  # The only token the candidate can add is its own refusal: the run's other
  # judgments do not change because a candidate joined the ranking.
  reasons <- function(result, id) {
    strsplit(
      result$assignment$reject_reason[result$assignment$individual_id == id],
      ";",
      fixed = TRUE
    )[[1L]]
  }
  for (id in moved) {
    after <- reasons(with_candidate, id)
    before <- reasons(control, id)
    expect_true("reference_family_not_ready" %in% after)
    expect_setequal(setdiff(after, before), "reference_family_not_ready")
    # A refusal the run used to emit falls away only where the candidate
    # outranks that family: there the candidate is the individual's
    # best-supported explanation, so the weaker family's refusal no longer
    # describes it. That is a decision the candidate changed, and it is the
    # change the adjudication says cannot be asserted away.
    if (length(setdiff(before, after)) > 0L) {
      expect_identical(with_candidate$topk[[id]]$family_id[[1L]], "F3")
    }
  }
})

test_that("a candidate sharing a known parent cannot absorb that family's offspring", {
  # Section 12.1, first of the four classes: the shared-parent structure of
  # section 4.6 keeps a family sharing a declared parent with the new candidate
  # out of the candidate's competing alternatives, so the same explanation is
  # not counted twice. Here F3 is recorded as S1 x D3 -- it shares the sire with
  # F1 -- carries no reference siblings, and its four offspring really are that cross.
  scenario <- .zb_scenario()
  scenario$genotype[paste0("F3_OFF", 1:4), ] <-
    .zb_child(scenario$genotype["S1", ], scenario$genotype["D3", ], 4L)
  scenario$parents$sire_id[scenario$parents$family_id == "F3"] <- "S1"
  mating <- list(allow_sire_reuse = TRUE, allow_dam_reuse = FALSE)

  result <- suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    population_af = scenario$population_af,
    error_rate = 0,
    mating_system = mating,
    backend = "R"
  ))
  row <- result$reference_family_table[result$reference_family_table$family_id == "F3", ]
  expect_identical(row$qualification_tier, "RESEARCH_CANDIDATE")
  expect_false(row$assignment_ready)
  expect_true("F3" %in% colnames(result$score_matrix))

  # The sire-sharing family keeps every one of its own offspring, with no
  # collapsed gap: had the candidate been counted as a second, incompatible
  # explanation of the same sire, the distance to it would have shrunk.
  own <- .zb_rows(result, paste0("F1_OFF", 1:4))
  expect_true(all(own$assigned_family == "F1"))
  expect_true(all(own$status == "ASSIGNED"))
  expect_false(any(grepl("insufficient_gap", own$reject_reason, fixed = TRUE)))

  # And the candidate's offspring are refused rather than handed to the family
  # that shares its sire.
  rows <- .zb_rows(result, paste0("F3_OFF", 1:4))
  expect_true(all(rows$status == "REJECT"))
  expect_identical(unique(rows$reject_reason), "reference_family_not_ready;")
  expect_false(any(result$assignment$assigned_family == "F3", na.rm = TRUE))
})

test_that("a single-parent record the reference check trusts externally still never binds", {
  # Design 3.3.1: `1P+0O` is scored and diagnosed but never binds, and external
  # identity evidence cannot lift it -- with one parent and no offspring of its
  # own, the full-sib and the corresponding half-sib model are the same thing
  # (section 4.6), which is what `relation_gate_scope` records. Here the reference check
  # is run with `allow_unverified_parents = TRUE`, so the record clears the
  # trust channel: readiness still stays FALSE, because readiness asks for
  # structural bindability as well (adjudication of 2026-10-08, Q1).
  scenario <- .zb_scenario()
  scenario$parents$dam_id[scenario$parents$family_id == "F3"] <- NA_character_

  ref_check <- suppressMessages(check_reference_records(
    scenario$genotype,
    scenario$parents,
    scenario$ref_sibs,
    population_af = scenario$population_af,
    error_rate = 0.01,
    min_effective_markers = 20,
    allow_unverified_parents = TRUE
  ))
  frozen <- ref_check$families[ref_check$families$family_id == "F3", ]
  expect_identical(frozen$reference_composition, "1P+0O")
  expect_identical(frozen$parent_status, "INSUFFICIENT_INFORMATION")
  expect_identical(frozen$status, "PASS_UNVERIFIED")
  # The ref_check records the trust in its own column and keeps readiness apart:
  # the reference cleared the record, and the reference check says so, but cleared is not
  # bindable here.
  expect_true(frozen$external_authorised)
  expect_false(frozen$assignment_ready)
  expect_identical(frozen$qualification_tier, "PARENT_OFFSPRING_EVIDENCE")

  result <- suppressMessages(assign_families(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    test_ids = scenario$test_ids,
    population_af = scenario$population_af,
    error_rate = 0.01,
    reference_check = ref_check,
    backend = "R"
  ))
  row <- result$reference_family_table[result$reference_family_table$family_id == "F3", ]
  expect_identical(row$qualification_tier, "PARENT_OFFSPRING_EVIDENCE")
  expect_true(row$reference_assignment_ready)
  expect_false(row$assignment_ready)
  expect_true("F3" %in% colnames(result$score_matrix))

  rows <- .zb_rows(result, paste0("F3_OFF", 1:4))
  expect_true(all(rows$status == "REJECT"))
  expect_true(all(grepl(
    "single_parent_without_offspring_evidence;", rows$reject_reason,
    fixed = TRUE
  )))
  expect_identical(unique(rows$relation_gate_scope), "SINGLE_PARENT_DEGENERATE_EXEMPT")
  expect_false(any(result$assignment$assigned_family == "F3", na.rm = TRUE))
  # The other families keep working in the same run.
  expect_true(all(.zb_rows(result, paste0("F1_OFF", 1:4))$assigned_family == "F1"))
})

test_that("a prior written before the candidate existed names the family it misses", {
  # A caller's prior is checked against the scored set exactly as before; what
  # the message adds is which IDs moved, because a zero-reference-sibling candidate is
  # scored without appearing in the family records the caller worked from.
  scenario <- .zb_scenario()
  prior <- c(F1 = 0.45, F2 = 0.45)
  expect_error(
    suppressMessages(assign_families(
      genotype = scenario$genotype,
      parents = scenario$parents,
      ref_sibs = scenario$ref_sibs,
      test_ids = scenario$test_ids,
      population_af = scenario$population_af,
      error_rate = 0,
      family_prior = prior,
      unknown_prior = 0.1,
      backend = "R"
    )),
    "Missing: F3"
  )
  # The other direction: a name the run no longer scores is reported too, and
  # the strict equality still refuses the call.
  stale <- c(F1 = 0.3, F2 = 0.3, F3 = 0.3, F9 = 0.1)
  expect_error(
    suppressMessages(assign_families(
      genotype = scenario$genotype,
      parents = scenario$parents,
      ref_sibs = scenario$ref_sibs,
      test_ids = scenario$test_ids,
      population_af = scenario$population_af,
      error_rate = 0,
      family_prior = stale[names(stale) != "F3"],
      unknown_prior = 0.1,
      backend = "R"
    )),
    "Not scored: F9"
  )
  # A prior that covers the scored set, candidate included, runs.
  ok <- .zb_assign(scenario, family_prior = c(F1 = 0.3, F2 = 0.3, F3 = 0.3),
                   unknown_prior = 0.1)
  expect_setequal(names(ok$params$family_prior), scenario$families)
})

test_that("families of one equivalence set are counted once, candidate present", {
  # F2 is recorded as the very same cross as F1, so the two are one
  # explanation in `C_named` and in the family ranking; F3 stays the
  # zero-reference-sibling candidate of the same run.
  scenario <- .zb_scenario()
  genotype <- scenario$genotype
  genotype[c("F2_OFF1", "F2_OFF2", "F2_OFF3", "F2_OFF4", "A2_1", "A2_2"), ] <-
    genotype[c("F1_OFF1", "F1_OFF2", "F1_OFF3", "F1_OFF4", "A1_1", "A1_2"), ]
  scenario$genotype <- genotype
  scenario$parents$sire_id[scenario$parents$family_id == "F2"] <- "S1"
  scenario$parents$dam_id[scenario$parents$family_id == "F2"] <- "D1"
  result <- .zb_assign(scenario)
  table_value <- result$reference_family_table

  expect_identical(
    table_value$equivalence_set[table_value$family_id == "F1"],
    table_value$equivalence_set[table_value$family_id == "F2"]
  )
  expect_false(any(table_value$family_identifiable[table_value$family_id %in% c("F1", "F2")]))
  expect_true(table_value$family_identifiable[table_value$family_id == "F3"])

  rows <- .zb_rows(result, paste0("F1_OFF", 1:4))
  # The set is reported as one non-identifiable explanation. Had the ranking
  # counted the partner a second time, the gap to the "runner-up" would have
  # collapsed to zero and `insufficient_gap` would appear.
  expect_true(all(grepl("non_identifiable_family_set", rows$reject_reason, fixed = TRUE)))
  expect_false(any(grepl("insufficient_gap", rows$reject_reason, fixed = TRUE)))
})

test_that("a family the reference check concluded wrong neither scores nor competes", {
  # F3 records a wrong pair and offers one true offspring as its only
  # evidence, so the reference check contradicts both sides and the family falls to
  # `0P+1O`. It must stay out of the scoring set and out of every alternative
  # set, while the zero-reference-sibling candidate F2 keeps competing.
  scenario <- .zb_scenario(candidate_ref_sibs = 0L)
  genotype <- scenario$genotype
  extra <- .zb_child(genotype["S3", ], genotype["D3", ], 2L)
  rownames(extra) <- c("A3_1", "A3_2")
  genotype <- rbind(genotype, extra)
  storage.mode(genotype) <- "integer"
  parents <- scenario$parents
  parents$sire_id[parents$family_id == "F3"] <- "U1"
  parents$dam_id[parents$family_id == "F3"] <- "U2"
  # F2 loses its reference siblings too, so the same run still holds a zero-reference-sibling
  # candidate that must keep competing.
  ref_sibs <- rbind(
    scenario$ref_sibs[scenario$ref_sibs$family_id != "F2", ],
    data.frame(
      individual_id = c("A3_1", "A3_2"),
      family_id = "F3",
      weight = 1,
      stringsAsFactors = FALSE
    )
  )
  result <- suppressMessages(assign_families(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = scenario$test_ids,
    population_af = scenario$population_af,
    error_rate = 0,
    backend = "R"
  ))
  ref_check <- suppressMessages(check_reference_records(
    genotype,
    parents,
    ref_sibs,
    population_af = scenario$population_af,
    error_rate = 0,
    min_effective_markers = 20
  ))
  frozen <- ref_check$families
  excluded <- frozen[frozen$family_id == "F3", ]

  expect_identical(frozen$parent_status[frozen$family_id == "F3"], "CONTRADICTED")
  expect_identical(excluded$reference_composition, "0P+2O")
  expect_identical(excluded$qualification_tier, "EXCLUDED")
  expect_identical(excluded$exclusion_reason, "contradicted_reference_record")
  expect_identical(excluded$exclusion_basis, "parent_status")
  expect_false("F3" %in% colnames(result$score_matrix))
  expect_false("F3" %in% result$reference_family_table$family_id)
  alternatives <- unique(unlist(lapply(result$topk, function(ranked) {
    c(ranked$family_id, ranked$top_alternative_family)
  })))
  expect_false("F3" %in% alternatives)
  expect_true(all(.zb_rows(result, paste0("F1_OFF", 1:4))$assigned_family == "F1"))

  # The zero-reference-sibling candidate of the same run still competes and still binds
  # nothing.
  expect_true("F2" %in% colnames(result$score_matrix))
  expect_identical(
    result$reference_family_table$qualification_tier[
      result$reference_family_table$family_id == "F2"
    ],
    "RESEARCH_CANDIDATE"
  )
  expect_false(result$reference_family_table$assignment_ready[
    result$reference_family_table$family_id == "F2"
  ])
})

# ---------------------------------------------------------------------------
# The control run of design 4.6.3, carried by the `research_candidates` switch
# ---------------------------------------------------------------------------
#
# Design 4.6.3 requires every change the zero-reference-sibling layer causes to be
# attributed against a control run with that layer removed. The attribution is
# only readable if the control differs in that one axis and nothing else, so
# the reference handed to the reference check has to stay exactly as it was and only the
# competition loses the candidates. Dropping the families from the reference --
# the shape the tests above use -- also removes them from the reference check, which is a
# different question with a different answer. The switch is what makes the two
# runs one axis apart, and the tests below pin that it lands on the run the
# package produced before the layer existed.

test_that("the candidate switch is inert unless asked for", {
  scenario <- .zb_scenario()
  default <- .zb_assign(scenario)
  explicit <- .zb_assign(scenario, research_candidates = "include")

  expect_identical(default$assignment, explicit$assignment)
  expect_identical(default$reference_check, explicit$reference_check)
})

test_that("excluding the candidates reproduces the pre-layer run exactly", {
  # Before the layer existed the same population was run without those
  # families in the reference at all. The control has to reach the same
  # numbers without touching the reference, at both error rates.
  for (rate in c(0, 0.01)) {
    scenario <- .zb_scenario()
    excluded <- .zb_assign(scenario, error_rate = rate, research_candidates = "exclude")
    before <- .zb_control(scenario, error_rate = rate)

    expect_identical(excluded$assignment, before$assignment, info = rate)
    expect_identical(excluded$score_matrix, before$score_matrix, info = rate)
  }
})

test_that("the control differs from the run in the competition alone", {
  scenario <- .zb_scenario()
  full <- .zb_assign(scenario)
  control <- .zb_assign(scenario, research_candidates = "exclude")

  # One axis: the frozen ref_check is the same value in both runs, so the tier, the
  # composition and the label verdicts cannot explain any movement the control
  # shows. That is the property the attribution rests on.
  expect_identical(full$reference_check, control$reference_check)

  # The layer leaves the competition ...
  offspring <- paste0("F3_OFF", 1:4)
  expect_true("F3" %in% colnames(full$score_matrix))
  expect_false("F3" %in% colnames(control$score_matrix))
  expect_true("F3" %in% full$reference_family_table$family_id)
  expect_false("F3" %in% control$reference_family_table$family_id)
  expect_true(all(vapply(
    full$topk[offspring],
    function(ranked) "F3" %in% ranked$family_id,
    logical(1)
  )))
  expect_false(any(vapply(
    control$topk[offspring],
    function(ranked) "F3" %in% ranked$family_id,
    logical(1)
  )))

  # ... and the families that were already in the run keep both their seed
  # source and every decision on their own rows and on the unknown-origin
  # individuals.
  target <- c("F1", "F2")
  expect_identical(
    full$reference_family_table$joint_seed_source[
      match(target, full$reference_family_table$family_id)
    ],
    control$reference_family_table$joint_seed_source[
      match(target, control$reference_family_table$family_id)
    ]
  )
  untouched <- c(
    paste0("F1_OFF", 1:4), paste0("F2_OFF", 1:4), paste0("UNK", 1:2)
  )
  for (column in c("assigned_family", "status", "reject_reason")) {
    expect_identical(
      .zb_rows(full, untouched)[[column]],
      .zb_rows(control, untouched)[[column]],
      info = column
    )
  }
})

test_that("the control attributes the movement to the family gap", {
  # Design 4.6.3 asks which component moved, item by item, rather than how many
  # rows moved. Every row the control changes is one of the candidate's own
  # offspring, and the token that leaves is the family-gap refusal.
  scenario <- .zb_scenario()
  full <- .zb_assign(scenario)
  control <- .zb_assign(scenario, research_candidates = "exclude")

  moved <- full$assignment$individual_id[
    full$assignment$reject_reason != control$assignment$reject_reason
  ]
  expect_setequal(moved, paste0("F3_OFF", 1:4))
  expect_true(all(grepl(
    "reference_family_not_ready;",
    full$assignment$reject_reason[full$assignment$individual_id %in% moved],
    fixed = TRUE
  )))

  # The count the report reads: rows refused because the best-supported
  # family has no offspring evidence of its own. With the layer removed it
  # falls to zero, which is what makes the reading attributable to the layer
  # rather than to any other component.
  refusals <- function(result) {
    sum(grepl(
      "reference_family_not_ready;", result$assignment$reject_reason, fixed = TRUE
    ))
  }
  expect_identical(refusals(full), 4L)
  expect_identical(refusals(control), 0L)

  # No assignment and no status moves in either direction, which is the
  # additive half of the contract: the layer can change a gap and a refusal,
  # not a binding.
  expect_identical(full$assignment$assigned_family, control$assignment$assigned_family)
  expect_identical(full$assignment$status, control$assignment$status)
})

test_that("the switch rejects a value outside its two states", {
  scenario <- .zb_scenario()
  expect_error(
    .zb_assign(scenario, research_candidates = "drop"),
    "should be one of"
  )
})

test_that("a named prior written for the full reference still runs the control", {
  # The control is the same input with the candidates taken out, so a caller's
  # `family_prior` names the candidate too. The scored families keep the values
  # supplied -- renormalising the remainder would move every one of them and
  # add a second axis to the comparison.
  scenario <- .zb_scenario()
  prior <- stats::setNames(c(0.4, 0.4, 0.15), c("F1", "F2", "F3"))
  full <- .zb_assign(scenario, family_prior = prior, unknown_prior = 0.05)
  control <- .zb_assign(
    scenario,
    family_prior = prior, unknown_prior = 0.05,
    research_candidates = "exclude"
  )

  expect_true("F3" %in% colnames(full$score_matrix))
  expect_false("F3" %in% colnames(control$score_matrix))
  # The caller's vector is read, never rewritten.
  expect_identical(names(prior), c("F1", "F2", "F3"))
  expect_identical(unname(prior), c(0.4, 0.4, 0.15))
  # And the axis really is the one: every individual that is not the
  # candidate's own offspring reads the same in both runs.
  untouched <- c(
    paste0("F1_OFF", 1:4), paste0("F2_OFF", 1:4), "UNK1", "UNK2"
  )
  for (column in c("assigned_family", "status", "reject_reason")) {
    expect_identical(
      .zb_rows(full, untouched)[[column]],
      .zb_rows(control, untouched)[[column]],
      info = column
    )
  }
})

test_that("the prior checks still catch everything the control does not drop", {
  scenario <- .zb_scenario()
  named <- function(values, ids) stats::setNames(values, ids)

  # A name the control never removed is still an error.
  expect_error(
    .zb_assign(
      scenario,
      family_prior = named(c(0.45, 0.45, 0.05), c("F1", "F2", "F9")),
      unknown_prior = 0.05, research_candidates = "exclude"
    ),
    "Not scored: F9"
  )
  # So is a scored family the caller forgot.
  expect_error(
    .zb_assign(
      scenario,
      family_prior = named(c(0.5, 0.45), c("F1", "F3")),
      unknown_prior = 0.05, research_candidates = "exclude"
    ),
    "Missing: F2"
  )
  # The total is checked on the vector as the caller wrote it, in both runs.
  for (mode in c("include", "exclude")) {
    expect_error(
      .zb_assign(
        scenario,
        family_prior = named(c(0.4, 0.4, 0.3), c("F1", "F2", "F3")),
        unknown_prior = 0.05, research_candidates = mode
      ),
      "must sum to one",
      info = mode
    )
  }
  # The full run keeps its strict coverage rule.
  expect_error(
    .zb_assign(
      scenario,
      family_prior = named(c(0.5, 0.45), c("F1", "F2")),
      unknown_prior = 0.05
    ),
    "Missing: F3"
  )
})

test_that("the prior exemption is the control's drop set, not every zero-reference-sibling record", {
  # What the control removes is the increment the zero-reference-sibling layer adds. A
  # record that is zero-reference-sibling by composition but was never part of that
  # increment is scored by neither run, so a prior naming it must still come
  # back as `Not scored`. Three such records, one per reason the layer leaves
  # it out, each sitting beside the one record the control does remove.
  families <- data.frame(
    family_id = c("F1", "F3", "F4", "F5"),
    reference_composition = c("2P+2O", "2P+0O", "2P+0O", "2P+0O"),
    reference_assignment_ready = c(TRUE, FALSE, FALSE, FALSE),
    parent_status = c("OK", "OK", "CONTRADICTED", "OK"),
    isolated_sire = c(FALSE, FALSE, TRUE, FALSE),
    isolated_dam = FALSE,
    stringsAsFactors = FALSE
  )
  parents <- stats::setNames(lapply(families$family_id, function(id) {
    if (identical(id, "F5")) {
      # Recorded, but no parent carries scoring evidence.
      return(list(family_id = id))
    }
    list(
      family_id = id,
      sire_id = paste0("S", id),
      dam_id = paste0("D", id),
      sire_geno = 0,
      dam_geno = 0
    )
  }), families$family_id)
  resolved_references <- list(ref_check = list(families = families), parents = parents)
  prior <- stats::setNames(rep(0.2, nrow(families)), families$family_id)

  expect_identical(
    .control_drop_priors(
      research_candidates = "exclude",
      family_prior = prior,
      family_ids = "F1",
      resolved_references = resolved_references,
      parent_entries = NULL
    ),
    "F3"
  )
  # F4 and F5 are the names the exemption must not reach: on their own they
  # come back as extras for the coverage check to report.
  for (id in c("F4", "F5")) {
    expect_false(id %in% .control_drop_priors(
      research_candidates = "exclude",
      family_prior = prior,
      family_ids = "F1",
      resolved_references = resolved_references,
      parent_entries = NULL
    ))
  }
})

test_that("a supplied prior is checked on the vector as written, dropped names included", {
  # The value on a name the control removes is still part of the distribution
  # the caller wrote. Reading the values after the subsetting would accept a
  # vector the ordinary run refuses, on the same input and the same numbers.
  scenario <- .zb_scenario()
  prior <- c(F1 = 0.5, F2 = 0.55, F3 = -0.1)
  expect_error(
    .zb_assign(scenario, family_prior = prior, unknown_prior = 0.05),
    "strictly positive"
  )
  expect_error(
    .zb_assign(
      scenario,
      family_prior = prior, unknown_prior = 0.05,
      research_candidates = "exclude"
    ),
    "strictly positive"
  )
  # A non-finite value rides on the same rail.
  non_finite <- c(F1 = 0.5, F2 = 0.55, F3 = Inf)
  expect_error(
    .zb_assign(
      scenario,
      family_prior = non_finite, unknown_prior = 0.05,
      research_candidates = "exclude"
    ),
    "strictly positive"
  )
})

test_that("the control removes the candidate on the Static route", {
  # Read the removal from the published scoring set and the individual verdicts,
  # not only from the internal seed mask.
  scenario <- .zb_scenario()
  full <- .zb_assign(scenario)
  control <- .zb_assign(
    scenario,
    research_candidates = "exclude"
  )
  offspring <- paste0("F3_OFF", 1:4)

  # One axis again: the frozen ref_check is the same value in both runs.
  expect_identical(full$reference_check, control$reference_check)
  expect_identical(colnames(full$score_matrix), c("F1", "F2", "F3"))
  expect_identical(colnames(control$score_matrix), c("F1", "F2"))
  expect_true(all(vapply(
    full$topk[offspring],
    function(ranked) "F3" %in% ranked$family_id,
    logical(1)
  )))
  expect_false(any(vapply(
    control$topk[offspring],
    function(ranked) "F3" %in% ranked$family_id,
    logical(1)
  )))

  # The row that moves is the candidate's own offspring, the token that leaves
  # is the family-gap refusal, and no assignment or status moves with it.
  moved <- full$assignment$individual_id[
    full$assignment$reject_reason != control$assignment$reject_reason
  ]
  expect_setequal(moved, offspring)
  expect_true(all(grepl(
    "reference_family_not_ready;",
    full$assignment$reject_reason[full$assignment$individual_id %in% moved],
    fixed = TRUE
  )))
  expect_identical(
    full$assignment$assigned_family, control$assignment$assigned_family
  )
  expect_identical(full$assignment$status, control$assignment$status)
})

# ---------------------------------------------------------------------------
# The removal set is the layer's own addition (ruling of 2026-10-10)
# ---------------------------------------------------------------------------
#
# A `2P+0O` record the reference already authorised -- `reference_policy =
# "none"`, or a reference check asked to allow unverified parents -- is bindable before
# the section 4.6.3 layer exists: it sits in the seed set as
# `joint_seed_source = "frozen_reference"` with the layer switched either way.
# The control run therefore leaves it in place. Its removal set is the increment
# the layer itself adds; taking the pre-existing bindable set out as well would
# put a second axis beside the one the control exists to isolate, and the
# section 4.6.3 attribution would mix two questions. A record the layer does add
# leaves in the two runs' difference exactly as before, and `joint_seed_source`
# tells the two classes apart at a glance: `research_candidate` for the rows the
# control removed, `frozen_reference` for the rows it left alone.

test_that("an authorised zero-reference-sibling record is not part of the removal set", {
  scenario <- .zb_scenario()
  ref_check <- suppressMessages(check_reference_records(
    scenario$genotype, scenario$parents, scenario$ref_sibs,
    population_af = scenario$population_af, error_rate = 0,
    min_effective_markers = 20, allow_unverified_parents = TRUE
  ))
  configurations <- list(
    "reference_policy = none" = list(reference_policy = "none"),
    "allow_unverified_parents" = list(reference_check = ref_check)
  )

  for (label in names(configurations)) {
    settings <- configurations[[label]]
    run <- function(mode) {
      do.call(
        .zb_assign,
        c(
          list(
            scenario,
            research_candidates = mode
          ),
          settings
        )
      )
    }
    full <- run("include")
    control <- run("exclude")

    # The frozen reference is one value, so nothing about the reference can
    # explain a difference between the two runs.
    expect_identical(full$reference_check, control$reference_check, info = label)
    # The record was bindable before the layer existed, and the control run
    # says so in the column a reader looks at.
    keep <- control$reference_family_table$family_id == "F3"
    expect_true(any(keep), info = label)
    expect_identical(
      control$reference_family_table$joint_seed_source[keep],
      "frozen_reference",
      info = label
    )
    expect_true(
      control$reference_family_table$assignment_ready[keep],
      info = label
    )

    # So the control's competition is the full run's competition: the record is
    # scored, it binds, and every individual reads the same in both runs.
    expect_identical(
      colnames(control$score_matrix), c("F1", "F2", "F3"),
      info = label
    )
    expect_true(any(full$assignment$assigned_family %in% "F3"), info = label)
    expect_true(any(control$assignment$assigned_family %in% "F3"), info = label)
    for (column in c("assigned_family", "status", "reject_reason", "top1_family")) {
      expect_identical(
        full$assignment[[column]],
        control$assignment[[column]],
        info = paste(label, column)
      )
    }
    # The two runs differ in the switch and nothing else.
    expect_identical(full$params$research_candidates, "include", info = label)
    expect_identical(control$params$research_candidates, "exclude", info = label)
  }
})

test_that("the removal follows the frozen readiness, not the door or the composition", {
  # The same two doors with the authorisation taken away. A `1P+0O` record the
  # ref_check was not asked to trust is scored but can never bind (section 3.3.1),
  # so it entered the scoring set through section 4.6.3 and the control takes it
  # out; the `2P+0O` record of the default ref_check goes the same way (the earlier
  # tests in this file pin that on both routes). Readiness is the criterion:
  # the record of the test above keeps its place because the run was authorised
  # to bind it, not because of how it was spelled.
  scenario <- .zb_scenario()
  scenario$parents$dam_id[scenario$parents$family_id == "F3"] <- NA_character_
  full <- .zb_assign(scenario)
  control <- .zb_assign(
    scenario,
    research_candidates = "exclude"
  )
  f3 <- full$reference_family_table$family_id == "F3"

  expect_identical(colnames(full$score_matrix), c("F1", "F2", "F3"))
  expect_identical(colnames(control$score_matrix), c("F1", "F2"))
  # The unauthorised record enters through the research-candidate layer, not
  # the pre-existing frozen reference, so the control removes exactly that row.
  expect_false(full$reference_family_table$assignment_ready[f3])
  expect_identical(
    full$reference_family_table$joint_seed_source[f3], "research_candidate"
  )
})

test_that("the layer binds what the reference authorised, and never a 1P+0O record", {
  # The rule the documentation states, checked here against the behaviour so the
  # two cannot drift: an unauthorised `2P+0O` record and every `1P+0O` record
  # are scored and diagnosed but write no `family_id`; a `2P+0O` record the
  # reference already authorised binds as it did before this layer existed. The
  # layer-wide claim the documentation used to carry ("never lets it write a
  # `family_id`") reads a legitimate authorised `2P+0O` label as a violation,
  # which is what this test exists to prevent from coming back.
  scenario <- .zb_scenario()
  single_parent <- scenario
  single_parent$parents$dam_id[
    single_parent$parents$family_id == "F3"
  ] <- NA_character_
  checked <- function(shape) {
    suppressMessages(check_reference_records(
      shape$genotype, shape$parents, shape$ref_sibs,
      population_af = shape$population_af, error_rate = 0,
      min_effective_markers = 20, allow_unverified_parents = TRUE
    ))
  }
  bound <- function(shape, ...) {
    result <- .zb_assign(shape, ...)
    "F3" %in% result$assignment$assigned_family
  }

  # Two parents, no offspring evidence, no authorisation: scored, not bound.
  expect_false(bound(scenario))
  # The same record through either authorisation door: bound.
  expect_true(bound(scenario, reference_policy = "none"))
  expect_true(bound(scenario, reference_check = checked(scenario)))

  # One parent, no offspring evidence: not bound on any door. Authorising the
  # record does not lift a structural identity (design 4.9) -- the full-sib and
  # half-sib models coincide, so external trust has nothing to attach to.
  expect_false(bound(single_parent))
  expect_false(bound(single_parent, reference_policy = "none"))
  expect_false(bound(single_parent, reference_check = checked(single_parent)))
})

test_that("the control run retiers nobody: the tier reads composition, not the ablation", {
  # Design 3.3.1 / 4.6.3: the qualification tier records what the genotype
  # evidence says about a record, so it may not move when the control run takes
  # the layer out of play. Reading the tier through the ablation-aware mask --
  # all-false under "exclude" by construction -- published `FORMAL` for a
  # retained authorised `2P+0O` record and `EXCLUDED` for a retained `1P+0O`
  # one: the very rows the control keeps, retiered purely because the
  # experiment changed.
  scenario <- .zb_scenario()
  single_parent <- scenario
  single_parent$parents$dam_id[
    single_parent$parents$family_id == "F3"
  ] <- NA_character_
  tier_of <- function(shape, ...) {
    table_value <- .zb_assign(shape, ...)$reference_family_table
    table_value$qualification_tier[table_value$family_id == "F3"]
  }

  # An authorised `2P+0O` record stays a research candidate on both runs.
  expect_identical(tier_of(scenario, reference_policy = "none"),
                   "RESEARCH_CANDIDATE")
  expect_identical(tier_of(scenario, reference_policy = "none",
                           research_candidates = "exclude"),
                   "RESEARCH_CANDIDATE")
  # A `1P+0O` record stays parent-offspring evidence on both runs -- the run
  # still scores it, so it cannot read as excluded.
  expect_identical(tier_of(single_parent, reference_policy = "none"),
                   "PARENT_OFFSPRING_EVIDENCE")
  expect_identical(tier_of(single_parent, reference_policy = "none",
                           research_candidates = "exclude"),
                   "PARENT_OFFSPRING_EVIDENCE")

  # The general rule, which is what the public contract actually says: every
  # family the control keeps carries the tier the full run gave it.
  tiers <- function(result) {
    table_value <- result$reference_family_table
    stats::setNames(table_value$qualification_tier, table_value$family_id)
  }
  full <- tiers(.zb_assign(scenario,
                           reference_policy = "none"))
  control <- tiers(.zb_assign(scenario,
                              reference_policy = "none",
                              research_candidates = "exclude"))
  shared <- intersect(names(full), names(control))
  expect_gt(length(shared), 0L)
  expect_identical(full[shared], control[shared])

  # The unauthorised `2P+0O` record is the layer's own addition, so the control
  # removes it outright. That is the ablation working, not a tier move.
  strict_control <- .zb_assign(scenario,
                               research_candidates = "exclude")
  expect_false("F3" %in% strict_control$reference_family_table$family_id)
})

test_that("the control run excuses no prior name it did not remove", {
  # `reference_policy = "none"` trusts its records, so the control run removes
  # nothing there and has nothing to excuse: the caller's prior is read exactly
  # as written, and a name this run does not score is still an error. The
  # allowance is granted on the checked route alone, where the control really
  # does remove records (the test above at "a named prior written for the full
  # reference still runs the control").
  scenario <- .zb_scenario()
  prior <- stats::setNames(c(0.4, 0.4, 0.15), c("F1", "F2", "F3"))
  control <- .zb_assign(
    scenario,
    reference_policy = "none",
    family_prior = prior, unknown_prior = 0.05,
    research_candidates = "exclude"
  )

  # Nothing left, so the named record is scored as usual.
  expect_identical(colnames(control$score_matrix), c("F1", "F2", "F3"))
  expect_true(any(control$assignment$assigned_family %in% "F3"))
  # The caller's vector is read, never rewritten.
  expect_identical(names(prior), c("F1", "F2", "F3"))
  expect_identical(unname(prior), c(0.4, 0.4, 0.15))
  expect_error(
    .zb_assign(
      scenario,
      reference_policy = "none",
      family_prior = stats::setNames(c(0.4, 0.4, 0.15, 0.05),
                                     c("F1", "F2", "F9", "F3")),
      unknown_prior = 0.05, research_candidates = "exclude"
    ),
    "Not scored: F9"
  )
})
