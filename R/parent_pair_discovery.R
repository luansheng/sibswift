#' Discover candidate parent pairs without registered families
#'
#' Enumerate role-compatible sire and dam pairs and score every pair against
#' every test individual with the same posterior-predictive Bayes-factor kernel
#' used by the assignment pipeline. This entry point requires no registered
#' families or reference siblings. It reports candidate discovery and uncertainty
#' diagnostics; it does not register a registered family, assign a `family_id`, or
#' independently confirm a final parent pair.
#'
#' Sparse parental coverage is not evidence that a pair is clean. The
#' one-parent-unsampled and relative alternatives are evaluated even when a
#' parent has only a few observed calls; such a pair normally stays
#' `UNCERTAIN` because the alternatives are nearly as likely as the pair. A
#' clean candidate and its effective-marker count still do not establish
#' sufficient independent evidence for each parent individually; inspect
#' parental genotype coverage and validate proposed pairs independently before
#' pedigree registration. When only one pair can be scored, an infinite pair
#' gap means that no second-place competitor exists; it is not infinite identity
#' certainty.
#'
#' Each candidate pair is compared with the strongest of the unsampled
#' background, a one-parent-unsampled hypothesis, and IBD-marginalized first-
#' and second-degree relative hypotheses. This reduces false `CANDIDATE` labels
#' when the true parent is absent and a close relative is present, but it does
#' not make an absent parent identifiable. If a candidate is genetically
#' indistinguishable from the true parent at the observed markers (for example,
#' an identical on-roster genotype copy), genotype-only inference cannot detect
#' the substitution. Excess Mendelian conflicts flag the leading candidate
#' for review by default. Review the genotype calls and pedigree records
#' before using a flagged candidate as an inferred parent.
#'
#' With `parent_role = "dam"` or `"sire"`, the same engine searches single
#' parents instead of pairs (for example a genotyped dam roster with no
#' genotyped sires). A candidate's ID is `DAM:<dam_id>` or `SIRE:<sire_id>`,
#' and the unsearched side's `sire_id` or `dam_id` is `NA`. The pair-named
#' output columns (`pair_gap_log_bf`, `n_pool_sire`, ...) keep their names and
#' then refer to single-parent candidates; the unsearched role's pool count is
#' `0`.
#'
#' @param genotype Numeric matrix with individuals in rows and markers in
#'   columns, using dosage encoding `0/1/2/NA`. It must contain every candidate
#'   parent and test individual.
#' @param candidate_parents An `sibswift_candidate_parents` catalog from
#'   [read_candidate_parents()], with unique parent IDs, `SIRE`/`DAM` roles, and
#'   an aligned genotype matrix in `attr(candidate_parents, "geno")`.
#' @param test_ids Character vector of test individual IDs. If `NULL`, all
#'   genotype rows not listed as candidate parents are used.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies (the allele counted by dosage `2`), one value per marker, in
#'   `[0, 1]`. This is not the `reference_allele` and not the folded
#'   minor-allele frequency. Named values are aligned by marker ID; an unnamed
#'   vector must follow marker column order. An unnamed scalar is broadcast to
#'   every marker; a named scalar is not broadcast and must name every marker
#'   or the call errors. For pair discovery with `NULL`, frequencies are
#'   estimated only from candidate-parent rows. The roster can be an
#'   unrepresentative frequency reference. Single-parent discovery requires
#'   supplied frequencies from the relevant breeding population.
#'   After QC, subset by retained marker names.
#' @param error_rate Scalar or marker-length vector of genotyping error rates in
#'   `[0, 1]`. Defaults to `0.01` when omitted for both `parent_role = "pair"`
#'   and `"dam"`/`"sire"`; an explicit value is used unchanged. `0` requests
#'   an error-free likelihood model. In that mode an
#'   observed genotype that is impossible under every candidate can make a log
#'   likelihood or Bayes factor `-Inf`. A gap can then be `-Inf` or `Inf`, while
#'   `-Inf - (-Inf)` is `NA`. These are arithmetic boundary indicators, not
#'   posterior probabilities or evidence that the search failed. The call emits
#'   a warning when any supplied rate is zero. Use a positive rate or
#'   marker-error estimates for finite diagnostics.
#' @param top_k Number of candidate pairs to retain per test individual.
#' @param tau_known_bf Minimum candidate-pair-versus-unknown log Bayes factor.
#' @param tau_gap_bf Minimum raw and multiplicity-corrected log Bayes-factor gap
#'   between the best two candidate pairs.
#' @param tau_relation_bf Minimum full-sib-versus-relationship-alternative log
#'   likelihood-ratio gap. The alternative set now includes the unsampled
#'   population background, one-parent-unsampled hypotheses, and
#'   IBD-marginalized first- and second-degree relative hypotheses.
#' @param max_conflict Optional numeric conflict-rate ceiling in `[0, 1]`.
#'   The default `NULL` leaves conflict handling to `conflict_action`.
#'   A numeric ceiling uses fixed rejection and replaces the marker-specific
#'   check.
#' @param conflict_action `"flag"` (default when the ceiling is omitted),
#'   `"reject"`, or `"off"`. For the leading candidate, the trio check uses a
#'   Poisson upper tail at 0.001 with the exact per-marker Mendelian conflict
#'   expectations. The duo check uses the opposite-homozygote error bound
#'   at 0.01. Both use only markers typed for all members of the comparison.
#'   The trio error rates can increase for this check if the median observed
#'   to expected conflict count exceeds one across at least 20 candidates
#'   that pass the other evidence checks. The likelihood uses the supplied
#'   `error_rate`. Tail probabilities assume independent markers.
#'   `"reject"` makes a flagged candidate `UNCERTAIN`. `"off"` skips the check.
#' @param min_effective_markers Minimum number of informative markers required
#'   for a clean candidate.
#' @param backend Computation backend. `"cpp"` (the default) requires the
#'   compiled kernel and stops with a toolchain-oriented error when the required
#'   symbol is not loaded, the package was compiled with relaxed floating-point
#'   settings (for example `-ffast-math`), or the native build is otherwise
#'   unavailable. `"R"` selects the pure-R numerical reference. The
#'   candidate-parent kernel and score options retain their own controls; for
#'   a fully pure-R comparison, set them together:
#'   `options(sibswift.candidate_kernel = "R",
#'   sibswift.score_backend = "R", sibswift.h3_family_model = "r")`.
#' @param n_cores Number of candidate-block and decision lanes. `1L` runs the
#'   serial path. Parallel dispatch preserves candidate order, ties, and
#'   decision outputs and follows the same nesting and backend rules as
#'   [assign_families()].
#' @param store_full_matrices Logical. `FALSE` uses bounded aggregation and does
#'   not retain test-by-candidate matrices. `TRUE` retains the full matrices.
#'   Both layouts examine the same complete candidate set and return the same
#'   discovery, top-k, and candidate summaries.
#' @param cross_multiplicity_correction `"log_n"` subtracts
#'   `log(n_examined)` from the winning pair gap; `"none"` disables that
#'   correction for controlled comparisons. This is a conservative search-size
#'   adjustment, not a calibrated false-positive probability.
#' @param cross_block_bytes Optional positive candidate-block memory budget in
#'   bytes. The default follows `options(sibswift.cross_block_bytes = )`. Blocking
#'   limits working storage; it does not reduce the complete search's
#'   `O(N_test * N_pair * N_marker)` scoring work.
#' @param parent_role Candidate unit of the search. `"pair"` (the default)
#'   scores every role-compatible sire-dam pair. `"dam"` or `"sire"` runs
#'   single-parent discovery: each usable candidate of that role is one
#'   candidate, the other parent is treated as unsampled and drawn from the
#'   population frequencies, and the catalog needs no candidate of the other
#'   role. Single parents are ranked by their raw log Bayes factors. The leader
#'   must pass the evidence checks to be proposed, and the `log_n` correction
#'   applies to the gap between the two highest-scoring candidates. The relative
#'   alternatives are a first- or second-degree relative of the true parent and
#'   a full sib of the test individual. They are evaluated for every retained
#'   candidate. The conflict check uses parent-offspring opposite homozygotes.
#'   With fewer informative markers, a correct parent is more often left
#'   `UNCERTAIN`. Single-parent discovery requires `population_af` from the
#'   relevant breeding population. Aim for at least 500 informative markers.
#'   Use [reconstruct_sibships()] to distinguish full sibs from
#'   half sibs sharing the candidate parent.
#' @return An object of class `sibswift_parent_pair_discovery`, containing:
#'   \describe{
#'     \item{schema_version}{Integer output-structure version (`1L`).}
#'     \item{package_version}{Package version that produced the result.}
#'     \item{discovery}{One row per test individual, with `candidate_id`,
#'       `sire_id`, `dam_id`, `discovery_status`, evidence gaps, conflict and
#'       marker diagnostics, and descriptive cohort support. The conflict check
#'       returns `conflict_expected` (an upper bound for a duo), `conflict_tail_p`,
#'       `conflict_flag` and `review_reason`. A flagged `CANDIDATE` retains
#'       its rank and has `clean_new_mating_candidate = FALSE`; it contributes
#'       no support. `UNCERTAIN` reports failed checks in `reject_reason`.}
#'     \item{topk}{A named list of per-individual candidate-pair data frames.}
#'     \item{candidates}{The complete examined pair catalog and descriptive
#'       clean-candidate support counts. `candidate_id` is an internal,
#'       stable computational key, not a registered `family_id`.}
#'     \item{background_loglik}{Per-test unsampled-population log likelihoods.}
#'     \item{score_matrix}{Conditional log Bayes-factor matrix when
#'       `store_full_matrices = TRUE`, otherwise `NULL`.}
#'     \item{predictive_loglik_matrix}{Candidate-pair log-likelihood matrix when
#'       full matrices are requested, otherwise `NULL`.}
#'     \item{conflict_matrix}{Mendelian conflict-rate matrix when full matrices
#'       are requested, otherwise `NULL`.}
#'     \item{effective_marker_count}{Informative-marker counts for the top pairs
#'       are always in `discovery` and `topk`; the complete matrix is retained
#'       only when full matrices are requested.}
#'     \item{params}{Input frequencies and their reference metadata, thresholds,
#'       candidate and block counts, backend, parallel run record, complete
#'       search status, the searched `parent_role`, and the
#'       `conflict_calibration` record. The marker-specific check records
#'       the diagnostic `error_rate_estimated` vector, its scaling factor,
#'       the number of eligible calibration trios, and both tail thresholds.}
#'   }
#' @family assignment
#' @examples
#' sim <- simulate_sibship_data(n_families = 2, n_snps = 100, seed = 1)
#' parent_ids <- c(sim$parents$sire_id, sim$parents$dam_id)
#' candidates <- structure(
#'   data.frame(
#'     parent_id = parent_ids,
#'     role = rep(c("SIRE", "DAM"), each = nrow(sim$parents)),
#'     stringsAsFactors = FALSE
#'   ),
#'   class = c("sibswift_candidate_parents", "data.frame"),
#'   geno = sim$genotype[parent_ids, , drop = FALSE]
#' )
#' pairs <- discover_parent_pairs(
#'   sim$genotype,
#'   candidates,
#'   test_ids = sim$ref_sibs$individual_id[1],
#'   population_af = rep(0.5, ncol(sim$genotype)),
#'   min_effective_markers = 10
#' )
#' pairs$discovery
#' pairs$topk[[1]]
#'
#' # Single-parent discovery from a dam-only roster.
#' dams <- candidates[candidates$role == "DAM", , drop = FALSE]
#' attr(dams, "geno") <- sim$genotype[dams$parent_id, , drop = FALSE]
#' dam_hits <- discover_parent_pairs(
#'   sim$genotype,
#'   dams,
#'   test_ids = sim$ref_sibs$individual_id[1],
#'   population_af = rep(0.5, ncol(sim$genotype)),
#'   min_effective_markers = 10,
#'   parent_role = "dam"
#' )
#' dam_hits$discovery
#' @export
discover_parent_pairs <- function(
    genotype, candidate_parents, test_ids = NULL,
    population_af = NULL, error_rate = 0.01, top_k = 5L,
    tau_known_bf = log(100), tau_gap_bf = log(10),
    tau_relation_bf = log(10), max_conflict = NULL,
    min_effective_markers = 20L, backend = c("cpp", "R"),
    n_cores = 1L, store_full_matrices = FALSE,
    cross_multiplicity_correction = c("log_n", "none"),
    cross_block_bytes = NULL,
    parent_role = c("pair", "dam", "sire"), conflict_action = "flag") {
  backend <- match.arg(backend)
  parent_role <- match.arg(parent_role)
  conflict_policy <- .conflict_policy( # nolint: object_usage_linter. # Defined in cross_competition.R.
    max_conflict, if (missing(conflict_action)) NULL else conflict_action
  )
  max_conflict <- conflict_policy$limit
  single <- !identical(parent_role, "pair")
  # As in assign_families(), every native error in this call names the complete
  # pure-R recipe, including the candidate and H3 component options.
  recipe_context <- .native_message_context_begin()
  on.exit(.native_message_context_end(recipe_context), add = TRUE)
  .native_fp_admit(backend, "parent-pair discovery")
  .native_fp_admit_score_option("parent-pair discovery")
  cross_multiplicity_correction <- match.arg(cross_multiplicity_correction)
  checkmate::assert_count(top_k, positive = TRUE)
  checkmate::assert_number(tau_known_bf, finite = FALSE)
  checkmate::assert_number(tau_gap_bf, finite = FALSE)
  checkmate::assert_number(tau_relation_bf, finite = FALSE)
  checkmate::assert_count(min_effective_markers)
  checkmate::assert_flag(store_full_matrices)
  checkmate::assert_count(n_cores, positive = TRUE)

  input <- .prepare_parent_pair_input( # nolint: object_usage_linter.
    genotype = genotype,
    candidate_parents = candidate_parents,
    test_ids = test_ids,
    population_af = population_af,
    error_rate = error_rate,
    parent_role = parent_role
  )
  test_ids <- input$test_ids
  candidate_parents <- input$candidate_parents
  population_af <- input$population_af
  error_rate <- input$error_rate
  if (any(error_rate == 0)) {
    cli::cli_warn(c(
      "`error_rate = 0` requests an error-free likelihood model.",
      "i" = paste0(
        "Zero-probability observations can produce `-Inf`, `Inf` or `NA` ",
        "diagnostic gaps; these are arithmetic boundary values, not ",
        "posterior probabilities."
      )
    ))
  }

  n_cores_requested <- as.integer(n_cores)
  .parallel_guard(n_cores_requested, "discover_parent_pairs()")
  n_cores <- .resolve_cores(n_cores_requested)
  .parallel_hint_cores(n_cores)
  saved_workers <- .parallel_scope_begin( # nolint: object_usage_linter. # parent_role is used below.
    n_cores,
    axis_bound = max(
      length(test_ids),
      .cross_scan_axis(candidate_parents, list(), parent_role) # nolint: object_usage_linter.
    )
  )
  on.exit(.parallel_scope_end(saved_workers), add = TRUE)
  .parallel_outer_hint(n_cores)

  predictive <- .pair_empty_predictive(
    genotype = genotype,
    test_ids = test_ids,
    population_af = population_af,
    error_rate = error_rate
  )
  mating_system <- .normalize_mating_system(NULL)
  predictive <- .apply_topology_gate(
    predictive = predictive,
    parents = list(),
    mating_system = mating_system
  )
  reference_family_table <- .pair_empty_reference()
  prior <- .prepare_priors(character(0), NULL, NULL)
  cross_competition <- .setup_cross_competition( # nolint: object_usage_linter.
    genotype = genotype,
    parent_entries = list(),
    candidate_parents = candidate_parents,
    reference_check = NULL,
    predictive = predictive,
    mode_table = predictive$mode_table,
    reference_family_table = reference_family_table,
    prior = prior,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    multiplicity_correction = cross_multiplicity_correction,
    cross_block_bytes = cross_block_bytes,
    bounded = !store_full_matrices,
    top_k = top_k,
    mating_system = mating_system,
    n_cores = n_cores,
    x_scope = "full",
    tau_pair_gap = tau_gap_bf,
    parent_role = parent_role
  )
  if (is.null(cross_competition)) {
    cli::cli_abort(if (identical(parent_role, "pair")) {
      "No role-compatible candidate parent pairs could be constructed."
    } else {
      sprintf("No usable candidate %ss could be scored.", parent_role)
    })
  }
  conflict_calibration <- list(method = "user_supplied")
  if (!single) {
    cross_competition <- .calibrate_cross(
      cross_competition, genotype, test_ids, error_rate, population_af, backend,
      tau_known_bf, tau_relation_bf, min_effective_markers, max_conflict, n_cores
    )
  }

  predictive <- cross_competition$predictive
  mode_table <- cross_competition$mode_table
  reference_family_table <- cross_competition$reference_family_table
  prior <- cross_competition$prior
  conditional_score_mat <- predictive$log_bf_matrix
  score_mat <- .decision_score(
    conditional_score_mat,
    prior$family_log_odds
  )
  decision_score_mat <- .cross_gate_scores(score_mat, cross_competition)
  effective_mat <- predictive$effective_marker_count
  reliability_mat <- .predictive_reliability(
    effective_marker_count = effective_mat,
    mode_table = mode_table
  )
  family_ids <- colnames(score_mat)
  diagnostics <- .assignment_diagnostics(
    genotype = genotype,
    parents = list(),
    ref_sibs = NULL,
    test_ids = test_ids,
    family_ids = family_ids,
    backend = backend
  )
  conflict_augmented <- .cross_conflict_augment(
    diagnostics$conflict,
    diagnostics$conflict_effective,
    cross_competition
  )
  x_state <- .cross_state_of(cross_competition) # nolint: object_usage_linter.
  record_ids <- .public_record_ids( # nolint: object_usage_linter.
    family_ids,
    x_state,
    cross_competition$registered_family_ids
  )
  decisions <- .decide_assignments( # nolint: object_usage_linter.
    test_ids = test_ids,
    family_ids = family_ids,
    top_k = top_k,
    score_mat = decision_score_mat,
    conditional_score_mat = conditional_score_mat,
    effective_mat = effective_mat,
    reliability_mat = reliability_mat,
    conflict_mat = conflict_augmented$conflict,
    conflict_effective_mat = conflict_augmented$conflict_effective,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    record_log_bf = predictive$record_log_bf[record_ids],
    prior = prior,
    min_effective_markers = min_effective_markers,
    tau_known_bf = tau_known_bf,
    tau_gap_bf = tau_gap_bf,
    max_conflict = max_conflict,
    backend = backend,
    n_cores = n_cores,
    x_state = x_state
  )
  if (single) {
    cross_competition <- .cross_add_single_alternatives( # nolint: object_usage_linter. # cross_competition.R
      cross_competition, decisions$topk, genotype, population_af, error_rate
    )
    predictive <- cross_competition$predictive
  }
  decisions <- .apply_relation_decision( # nolint: object_usage_linter.
    decisions = decisions,
    predictive = predictive,
    tau_relation_bf = tau_relation_bf,
    min_effective_markers = min_effective_markers,
    resolution_context = NULL,
    cross_competition = cross_competition
  )
  cross_final <- .finalize_cross_decisions(
    decisions = decisions,
    cross_competition = cross_competition,
    score_mat = score_mat,
    tau_gap_bf = tau_gap_bf,
    min_cohort_support = 2L
  )
  if (conflict_policy$gof) {
    cross_final <- .cross_conflict_review( # nolint: object_usage_linter. # Defined in cross_competition.R.
      cross_final, genotype, population_af, error_rate, min_effective_markers, conflict_policy$action
    )
    conflict_calibration <- cross_final$conflict_calibration
  } else if (conflict_policy$action == "off") {
    conflict_calibration <- list(method = "off")
  }
  summary <- .cross_result_summary(
    cross_competition = cross_competition,
    assignment = cross_final$decisions$assignment,
    clean_x_top1 = cross_final$clean_x_top1,
    min_cohort_support = 2L
  )

  result <- list(
    schema_version = .sibswift_schema_version,
    package_version = .pkg_version(),
    discovery = .pair_discovery_table(
      assignment = cross_final$decisions$assignment,
      individual = summary$individual,
      candidate = if (conflict_policy$gof) cross_final$candidate_x_top1 else cross_final$clean_x_top1,
      clean = cross_final$clean_x_top1
    ),
    topk = .pair_topk(
      cross_final$decisions$topk,
      cross_competition$candidates
    ),
    candidates = .pair_candidate_table(summary$candidates),
    background_loglik = predictive$background_loglik,
    score_matrix = if (store_full_matrices) cross_competition$cross$log_bf else NULL,
    predictive_loglik_matrix = if (store_full_matrices) {
      cross_competition$cross$loglik
    } else {
      NULL
    },
    conflict_matrix = if (store_full_matrices) {
      cross_competition$cross$conflict
    } else {
      NULL
    },
    conflict_effective_marker_count = if (store_full_matrices) {
      cross_competition$cross$conflict_effective
    } else {
      NULL
    },
    effective_marker_count = if (store_full_matrices) {
      cross_competition$cross$effective
    } else {
      NULL
    },
    params = list(
      model = if (identical(parent_role, "pair")) {
        "parent_pair_discovery_x_v1"
      } else {
        "single_parent_discovery_x_v1"
      },
      parent_role = parent_role,
      task = "candidate_discovery_not_assignment",
      search_status = "COMPLETE",
      x_scope = "full",
      x_layout = cross_competition$cross$layout,
      n_examined = as.integer(cross_competition$n_examined),
      n_pool_sire = as.integer(cross_competition$n_pool_sire),
      n_pool_dam = as.integer(cross_competition$n_pool_dam),
      n_test = length(test_ids),
      n_markers = ncol(genotype),
      top_k = as.integer(top_k),
      tau_known_bf = tau_known_bf,
      tau_gap_bf = tau_gap_bf,
      tau_relation_bf = tau_relation_bf,
      max_conflict = if (conflict_policy$gof || conflict_policy$action == "off") NULL else max_conflict,
      conflict_action = conflict_policy$action,
      conflict_calibration = conflict_calibration,
      min_effective_markers = as.integer(min_effective_markers),
      error_rate = error_rate,
      population_af = population_af,
      background_metadata = input$background_metadata,
      cross_multiplicity_correction = cross_multiplicity_correction,
      multiplicity_penalty_log_bf = if (
        identical(cross_multiplicity_correction, "log_n")
      ) {
        log(cross_competition$n_examined)
      } else {
        0
      },
      min_cohort_support = 2L,
      store_full_matrices = store_full_matrices,
      cross_block_bytes = cross_competition$cross$cross_block_bytes,
      cross_blocks = cross_competition$cross$blocks,
      cross_state_bytes = cross_competition$cross$state_bytes,
      cross_state_peak_bytes = cross_competition$cross$state_peak_bytes,
      backend = backend,
      backend_used = cross_competition$cross$backend_used,
      n_cores = .parallel_workers_used(),
      n_cores_requested = n_cores_requested
    )
  )
  class(result) <- "sibswift_parent_pair_discovery"
  result
}

.pair_empty_predictive <- function(genotype, test_ids,
                                               population_af, error_rate) {
  withCallingHandlers(
    .empty_predictive_scores(
      genotype = genotype,
      test_ids = test_ids,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = 0
    ),
    warning = function(w) {
      structural_zero_column <- grepl(
        "data length .*not a sub-multiple or multiple of the number of columns",
        conditionMessage(w)
      )
      if (structural_zero_column) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

.pair_empty_reference <- function() {
  data.frame(
    family_id = character(0),
    status = character(0),
    assignment_ready = logical(0),
    external_authorised = logical(0),
    parent_status = character(0),
    n_usable_parents = integer(0),
    n_confirmed_ref_sibs = integer(0),
    reference_composition = character(0),
    n_flagged_ref_sibs = integer(0),
    closest_confusing_family = character(0),
    equivalence_id = character(0),
    equivalence_set = character(0),
    family_identifiable = logical(0),
    validation_source = character(0),
    reference_assignment_ready = logical(0),
    joint_seed_eligible = logical(0),
    joint_seed_source = character(0),
    joint_support_n = integer(0),
    joint_support_weight = numeric(0),
    joint_activated = logical(0),
    joint_status = character(0),
    stringsAsFactors = FALSE
  )
}

.pair_discovery_table <- function(assignment, individual, candidate, clean) {
  individual_index <- match(assignment$individual_id, individual$individual_id)
  value <- function(column, default) {
    out <- rep(default, nrow(assignment))
    present <- !is.na(individual_index) & column %in% names(individual)
    out[present] <- individual[[column]][individual_index[present]]
    out
  }
  data.frame(
    individual_id = assignment$individual_id,
    candidate_id = assignment$top1_family,
    sire_id = assignment$cross_sire_id,
    dam_id = assignment$cross_dam_id,
    discovery_status = ifelse(candidate, "CANDIDATE", "UNCERTAIN"),
    clean_new_mating_candidate = as.logical(clean),
    candidate_reference_class = value("cross_reference_class", NA_character_),
    cross_vs_unknown_log_bf = assignment$cross_vs_unknown_log_bf,
    pair_gap_log_bf = assignment$pair_gap_log_bf,
    pair_gap_corrected_log_bf = assignment$pair_gap_corrected_log_bf,
    relation_gap_log_bf = assignment$relation_gap_log_bf,
    top_alternative_relationship = assignment$top_alternative_relationship,
    conflict_rate = value("conflict_rate", NA_real_),
    conflict_expected = value("conflict_expected", NA_real_),
    conflict_tail_p = value("conflict_tail_p", NA_real_),
    conflict_flag = value("conflict_flag", NA),
    review_reason = value("review_reason", NA_character_),
    effective_marker_count = assignment$effective_marker_count,
    relationship_effective_marker_count =
      assignment$relationship_effective_marker_count,
    n_candidate_support = assignment$n_candidate_support,
    cohort_supported = assignment$cohort_supported,
    reject_reason = assignment$reject_reason,
    search_status = "COMPLETE",
    stringsAsFactors = FALSE
  )
}

.pair_topk <- function(topk, candidates) {
  lapply(topk, function(current) {
    index <- match(current$family_id, candidates$proposed_family_id)
    out <- data.frame(
      rank = as.integer(current$rank),
      candidate_id = current$family_id,
      sire_id = candidates$sire_id[index],
      dam_id = candidates$dam_id[index],
      log_bf = as.numeric(current$log_bf),
      conflict_rate = as.numeric(current$conflict),
      effective_marker_count = as.integer(current$effective_marker_count),
      relation_gap_log_bf = as.numeric(current$relation_gap_log_bf),
      relationship_effective_marker_count = as.integer(
        current$relationship_effective_marker_count
      ),
      top_alternative_relationship = as.character(
        current$top_alternative_relationship
      ),
      stringsAsFactors = FALSE
    )
    rownames(out) <- NULL
    out
  })
}

.pair_candidate_table <- function(candidates) {
  out <- data.frame(
    candidate_id = candidates$proposed_family_id,
    sire_id = candidates$sire_id,
    dam_id = candidates$dam_id,
    candidate_reference_class = candidates$candidate_reference_class,
    n_candidate_support = as.integer(candidates$n_candidate_support),
    cohort_supported = as.logical(candidates$cohort_supported),
    stringsAsFactors = FALSE
  )
  out$supporting_individual_ids <- candidates$supporting_individual_ids
  rownames(out) <- NULL
  out
}

#' Print method for sibswift_parent_pair_discovery
#'
#' @param x A `sibswift_parent_pair_discovery` object.
#' @param ... Additional arguments (ignored).
#' @return `x`, invisibly.
#' @family assignment
#' @export
print.sibswift_parent_pair_discovery <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' Summary method for sibswift_parent_pair_discovery
#'
#' @param object A `sibswift_parent_pair_discovery` object.
#' @param ... Additional arguments (ignored).
#' @return A `sibswift_discovery_summary` object. The method itself does not
#'   write to the console; use [print.sibswift_discovery_summary()] for display.
#' @details `n_candidate` counts clean test-individual candidates without a
#'   conflict review flag, `n_flagged_candidate` counts `CANDIDATE` rows retained
#'   for review, and `n_uncertain` counts those with `UNCERTAIN`. None of these
#'   counts is an assignment, pedigree registration or independent confirmation.
#'   `rejection_counts` covers only `UNCERTAIN` rows and is not mutually
#'   exclusive: one individual can carry several semicolon-separated reasons.
#'   The numeric summaries count non-finite values as missing, which matters
#'   for an error-free likelihood model where a diagnostic gap can be `-Inf`,
#'   `Inf` or `NA`.
#' @family assignment
#' @export
summary.sibswift_parent_pair_discovery <- function(object, ...) {
  discovery <- object$discovery
  status <- as.character(discovery$discovery_status)
  clean <- discovery$clean_new_mating_candidate %in% TRUE
  flagged <- status == "CANDIDATE" & !clean
  uncertain <- status == "UNCERTAIN"
  rejection_counts <- .discovery_rejection_counts(discovery, uncertain)
  structure(list(
    schema_version = object$schema_version,
    package_version = object$package_version,
    model = object$params$model,
    parent_role = .discovery_parent_role(object$params),
    search_status = object$params$search_status,
    n_individuals = nrow(discovery),
    n_candidate = sum(clean),
    n_flagged_candidate = sum(flagged),
    n_uncertain = sum(uncertain),
    n_examined = as.integer(object$params$n_examined),
    n_pool_sire = as.integer(object$params$n_pool_sire),
    n_pool_dam = as.integer(object$params$n_pool_dam),
    n_markers = as.integer(object$params$n_markers),
    top_k = as.integer(object$params$top_k),
    status_counts = table(factor(
      status,
      levels = c("CANDIDATE", "UNCERTAIN")
    )),
    rejection_counts = rejection_counts,
    rejection_counts_note = paste0(
      "One individual can contribute more than one reason; counts are not ",
      "mutually exclusive. UNCERTAIN means insufficient evidence for a clean ",
      "candidate, not proof that the pair is absent or unrelated."
    ),
    cross_vs_unknown_log_bf = .assignment_summary_numeric(
      discovery$cross_vs_unknown_log_bf
    ),
    pair_gap_log_bf = .assignment_summary_numeric(discovery$pair_gap_log_bf),
    pair_gap_corrected_log_bf = .assignment_summary_numeric(
      discovery$pair_gap_corrected_log_bf
    ),
    relation_gap_log_bf = .assignment_summary_numeric(
      discovery$relation_gap_log_bf
    ),
    frequency_source = object$params$background_metadata$frequency_source,
    backend = object$params$backend_used,
    n_cores_requested = as.integer(object$params$n_cores_requested),
    n_cores = as.integer(object$params$n_cores)
  ), class = "sibswift_discovery_summary")
}

# Results written before single-parent discovery carry no `parent_role`; they
# are pair searches. `x` is a result's `params` or a discovery summary.
.discovery_parent_role <- function(x) {
  role <- x$parent_role
  if (is.null(role)) "pair" else as.character(role)
}

.discovery_rejection_counts <- function(discovery, uncertain) {
  reasons <- unlist(
    strsplit(
      as.character(discovery$reject_reason[uncertain]),
      ";",
      fixed = TRUE
    ),
    use.names = FALSE
  )
  reasons <- trimws(reasons)
  reasons <- reasons[!is.na(reasons) & nzchar(reasons)]
  if (!length(reasons)) {
    return(data.frame(
      reason = character(),
      n_individuals = integer(),
      stringsAsFactors = FALSE
    ))
  }
  counts <- table(reasons)
  out <- data.frame(
    reason = names(counts),
    n_individuals = as.integer(counts),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' @rdname summary.sibswift_parent_pair_discovery
#' @param x A `sibswift_discovery_summary` object.
#' @param ... Additional arguments (ignored).
#' @export
print.sibswift_discovery_summary <- function(x, ...) {
  role <- .discovery_parent_role(x)
  if (identical(role, "pair")) {
    cli::cli_h1(paste(.brand(), "Parent-Pair Discovery Summary"))
    cli::cli_text(
      paste0(
        "Individuals: {x$n_individuals}; clean candidate: {x$n_candidate}; ",
        "flagged: {x$n_flagged_candidate}; uncertain: {x$n_uncertain}; ",
        "examined candidate pairs: {x$n_examined}."
      )
    )
    cli::cli_text(
      paste0(
        "Candidate parents: {x$n_pool_sire} sires and {x$n_pool_dam} dams; ",
        "markers: {x$n_markers}; top-k retained per individual: {x$top_k}."
      )
    )
    cli::cli_text(paste0(
      "CANDIDATE can carry a conflict review flag. UNCERTAIN retains the ",
      "leading pair when available but reports failed checks. Neither status ",
      "is an assignment, pedigree registration or independent confirmation."
    ))
  } else {
    n_pool <- if (identical(role, "sire")) x$n_pool_sire else x$n_pool_dam
    cli::cli_h1(paste(.brand(), "Single-Parent Discovery Summary"))
    cli::cli_text(sprintf(
      "Individuals: %d; clean candidate: %d; flagged: %d; uncertain: %d; examined candidate %ss: %d.",
      x$n_individuals, x$n_candidate, x$n_flagged_candidate,
      x$n_uncertain, role, x$n_examined
    ))
    cli::cli_text(sprintf(
      "Candidate %ss: %d (the other parent is unsampled); markers: %d; top-k retained per individual: %d.",
      role, n_pool, x$n_markers, x$top_k
    ))
    cli::cli_text(paste0(
      "CANDIDATE can carry a conflict review flag. UNCERTAIN retains the ",
      "leading candidate when available but reports failed checks. Neither ",
      "status is an assignment, pedigree registration or independent ",
      "confirmation, and neither separates full sibs from half sibs."
    ))
  }
  cli::cli_h2("Status counts")
  print(x$status_counts)
  cli::cli_h2("Reasons for UNCERTAIN (not mutually exclusive)")
  if (nrow(x$rejection_counts)) {
    print(x$rejection_counts)
  } else {
    cli::cli_text("None.")
  }
  unit <- if (identical(role, "pair")) "pair" else role
  cli::cli_h2(paste0("Candidate-", unit, " vs unsampled log Bayes factor"))
  cli::cli_text(.format_summary_numeric(x$cross_vs_unknown_log_bf))
  cli::cli_h2(if (identical(role, "pair")) {
    "Pair gap log Bayes factor (not a probability)"
  } else {
    "Candidate gap log Bayes factor (not a probability)"
  })
  cli::cli_text(.format_summary_numeric(x$pair_gap_log_bf))
  cli::cli_h2(if (identical(role, "pair")) {
    "Multiplicity-corrected pair gap"
  } else {
    "Multiplicity-corrected candidate gap"
  })
  cli::cli_text(.format_summary_numeric(x$pair_gap_corrected_log_bf))
  cli::cli_h2(if (identical(role, "pair")) {
    "Full-sib vs relationship-alternative gap"
  } else {
    "Parent-offspring vs relationship-alternative gap"
  })
  cli::cli_text(.format_summary_numeric(x$relation_gap_log_bf))
  cli::cli_text(
    paste0(
      "Model: {x$model}; search: {x$search_status}; frequency source: ",
      "{x$frequency_source}; backend: {x$backend}; n_cores: {x$n_cores} ",
      "(requested {x$n_cores_requested})."
    )
  )
  invisible(x)
}
