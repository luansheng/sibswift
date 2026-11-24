# ============================================================================
# reference_check.R — Reference-family ref_check before test assignment
# ============================================================================

#' Check sibswift parent and offspring reference-sibling references
#'
#' Check registered parents and offspring reference siblings before assigning test
#' individuals. Complete QC-passed family bundles are compared before any
#' leave-one-reference-sibling-out localisation. Conditional LOO diagnostics then identify
#' possible outliers or label errors without screening the main bundle input.
#' Parent records are compared with role-compatible alternatives, and
#' reference-sibling-only bundles compare exact full-sib, half-sib, split, and unrelated
#' hypotheses. The original labels are retained; the function only freezes
#' usable records and suggests records for review. A recorded pair decisively
#' beaten by a single-side unsampled candidate is marked `CONTRADICTED`: only
#' the contradicted side is isolated and the family is downgraded to the
#' remaining one-parent or reference-sibling-only configuration. The isolation is a hard
#' conclusion, but when the downgrade lands on `1P+1O` the residual
#' configuration is evidence-limited rather than disproven, so the family is
#' kept as provisional (`INSUFFICIENT_INFORMATION`) and remains usable
#' through the static provisional scoring channel instead of failing outright.
#' Records with
#' insufficient or ambiguous evidence are not errors; they are kept as
#' provisional parent records instead of being cleared. A `1P` record whose
#' missing side is named by a `completion` candidate keeps its recorded side as
#' well: every completion candidate holds the recorded parent fixed, so it
#' evidences that the missing side is identifiable rather than that the
#' recorded side is wrong (design §6.2/§6.3).
#'
#' @param genotype Numeric matrix with individuals in rows, markers in columns,
#'   and dosage encoding `0/1/2/NA`.
#' @param parents Optional parent information accepted by [sibswift_assign()].
#' @param ref_sibs Optional reference-sibling information accepted by [sibswift_assign()].
#' @param error_rate Scalar or marker-length vector of genotype error rates.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies: the frequency of the allele counted by dosage `2`. This is
#'   not the `reference_allele` and not the folded minor-allele frequency.
#'   Names must match the marker IDs; an unnamed vector must have one value per
#'   marker in column order; values must lie in `[0, 1]`. If `NULL`,
#'   frequencies are estimated from the supplied parent and reference-sibling
#'   records and marked as unvalidated. After QC, subset the vector by the
#'   retained marker names.
#' @param ref_sib_contamination Per-marker observation-contamination probability.
#'   This is distinct from the whole-individual `ref_sib_mislabel_prior`.
#' @param ref_sib_mislabel_prior Prior probability that a reference sibling's entire family
#'   label is wrong or that the reference sibling comes from the unknown background.
#' @param parent_error_prior Prior probability that a recorded parent pair is
#'   wrong when evaluated against the controlled candidate pool.
#' @param tau_ref_sib_bf Minimum leave-one-out log Bayes factor for confirming a
#'   reference sibling or suggesting an alternative family.
#' @param tau_ref_sib_gap_bf Minimum log-score gap between the leading reference sibling
#'   hypothesis and its runner-up.
#' @param min_ref_sib_posterior Minimum posterior probability for a decisive
#'   reference-sibling status.
#' @param tau_parent_bf Minimum log-likelihood gain required to flag a recorded
#'   parent pair in favour of a controlled alternative.
#' @param tau_bundle_bf Minimum log Bayes factor required for a coherent
#'   reference bundle to beat its strongest relationship or unrelated
#'   alternative.
#' @param tau_unsampled_bf Minimum log Bayes factor by which a recorded
#'   two-parent configuration must beat its strongest single-side unsampled
#'   candidate (`half_sib_missing_sire` or `half_sib_missing_dam`) before it
#'   can be frozen as `SUPPORTED`; a recorded pair that only wins the relative
#'   posterior is capped at `AMBIGUOUS`. The default `log(10)` is a
#'   development placeholder that still needs calibration against the research
#'   plan (section 10.2.3). Set to `-Inf` to disable the floor and recover the
#'   previous behaviour.
#' @param min_parent_posterior Minimum posterior probability required to freeze
#'   a recorded parent configuration.
#' @param min_effective_markers Minimum effective markers required for a reference sibling
#'   ref_check decision.
#' @param min_ref_sib_peers Minimum number of other reference siblings confirmed
#'   by this check required for a reference-sibling-only family to be
#'   assignment-ready.
#' @param min_parent_support Conservative minimum number of bundle-supported
#'   reference siblings for incomplete-parent configurations. A complete `2P+1O` trio is
#'   evaluated jointly and does not require a second offspring.
#' @param allow_unverified_parents Logical. If `FALSE` (the default), a parent
#'   record with too little independent offspring evidence is reported but is
#'   not frozen for strict assignment. Set to `TRUE` only when those records
#'   have been validated outside sibswift.
#' @param max_parent_pairs Maximum number of role-compatible parent pairs to
#'   evaluate per family. A truncated comparison cannot return `SUPPORTED`.
#' @param max_bundle_states Maximum number of whole-individual reference-sibling-validity
#'   states to enumerate for one family. Families exceeding the limit are
#'   reported as information-limited rather than approximated silently: they are
#'   flagged in the `state_space_exceeded` column of `$bundles` and `$parents`,
#'   and the reference check warns so the downgrade is not read as weak evidence.
#' @param max_iter Maximum leave-one-out responsibility iterations.
#' @param tol Convergence tolerance for reference-sibling responsibilities.
#' @param candidate_parents Optional `sibswift_candidate_parents` catalog (from
#'   [read_candidate_parents()] or [.build_candidate_parents()]) with
#'   genotyped, role-compatible candidate parents. When supplied, the parent
#'   candidate pool for the parent-record ref_check is the union of the registered
#'   parents and the catalog individuals of each role; catalog individuals that
#'   conflict with registered roles or genotypes abort. The catalog is archived
#'   in the returned object's source record, which is what allows the reference check to
#'   be reused together with that same catalog in [sibswift_assign()]. `NULL` (the
#'   default) restricts the pool to registered records, and such a reference check
#'   cannot later be paired with a catalog.
#' @param apply_permutation Logical. If `TRUE`, an unambiguous cross-family
#'   reference-sibling-label permutation is applied to a copy of the reference-sibling records: the
#'   swap must involve exactly two families, cover every reference sibling of both
#'   families with a complete bidirectional mapping, and must not close a
#'   component-ambiguity loop with a parent-record alternative. The ref_check is
#'   then rerun with the permuted labels and the returned object carries
#'   `permutation_applied = TRUE`, the `permutation_map` with its evidence
#'   columns, and the unmodified pre-permutation `ref_sibs_original`. The
#'   default `FALSE` only reports the suggested repair and never rewrites
#'   labels. The recompute the permutation runs is always serial, whatever
#'   `n_cores` this call used.
#' @param n_cores Number of lanes to compute in. `1L` (the default) runs the
#'   same serial path the function has always run. The value is resolved at this
#'   entry and recorded as `params$n_cores` beside `params$n_cores_requested`.
#'   As in [sibswift_assign()], a platform that can fork carries the work in forked
#'   workers and one that cannot carries it in a socket cluster; only when
#'   neither backend can start does the call continue serially, with one
#'   warning. An assignment call that computed this ref_check
#'   inside itself summarizes both stages in its own record, reporting the
#'   wider of the two. The parameter enters no threshold, status
#'   or ordering: the reference check tables, Bayes factors, evidence counts,
#'   responsibilities, iteration counts, damping and convergence trace are the
#'   same at every value. Nested parallelism is refused: called with
#'   `n_cores > 1L` from inside an sibswift worker, the call aborts. Outer
#'   parallelism is not detected and not claimed to be -- do not stack this on
#'   another parallel framework, a multi-threaded BLAS or a batch scheduler;
#'   see [sibswift_assign()] for the full note.
#' @return An object of class `sibswift_reference_check`. It contains reference-sibling,
#'   parent, reference-bundle, and family ref_check tables; frozen
#'   `checked_ref_sibs` and `checked_parents`; cross-family component-ambiguity
#'   diagnostics; parent-conditioned reference-sibling results and alternative-parent
#'   source families; reference-sibling score matrices; background metadata; convergence
#'   diagnostics; `error_rate_mode`, the shape of `error_rate` as this call
#'   received it (`"scalar"` or `"marker_vector"`), captured before a scalar is
#'   expanded to one value per marker;
#'   reference-sibling-only relationship status, split-partition diagnostics,
#'   and bounded-enumeration metadata; and the versioned source record required
#'   for reuse by [sibswift_assign()]. That record (`contract`, version
#'   `"sibswift-reference-contract-v2"`) keeps the ordered marker axis, the frozen
#'   reference genotypes, the registered parent and reference-sibling maps (original and,
#'   under permutation, effective), background/frequency provenance, the error
#'   rate and its input shape, every ref_check condition, the frozen conclusions,
#'   and — when this call was given `candidate_parents` — the full catalog
#'   (IDs, roles, order, class, columns and genotype attributes). An ref_check
#'   built with a catalog can be handed back to [sibswift_assign()] together with
#'   that same catalog; the record is checked against the call's materials
#'   before scoring, and any mismatch aborts naming the item. An ref_check built
#'   without one cannot be paired with a catalog afterwards. When an
#'   reference-sibling-label permutation has been applied, the
#'   object additionally carries `permutation_applied`, `permutation_map`, and
#'   `ref_sibs_original` (all `NULL`/`FALSE` otherwise). The
#'   `provisional_parent_pairs` table reports, for every `0P+kO` family, the
#'   best shared parent pair found over the role-compatible candidate pool
#'   (typed sire x dam grid plus single-side and double-unsampled candidates)
#'   with `status = "PROVISIONAL_PARENT_PAIR"`, the best-vs-second log Bayes
#'   factor, its `log(n_examined)` multiplicity penalty, the corrected
#'   difference, the Mendelian conflict rate, `n_examined`, and
#'   `candidate_truncated`; `0P+1O` families are not searched (a single
#'   offspring cannot separate a true parent from a close relative) and are
#'   marked `"INSUFFICIENT_INFORMATION"`. The table is a read-only diagnostic:
#'   it never rewrites parent records, never changes family status, and never
#'   enters the shared-parent structure. The `families` table carries one row per
#'   registered family with its composition, ref_check status, label evidence
#'   scope, `assignment_ready` verdict, and the design §3.3.1 qualification
#'   tier: `qualification_tier` (`FORMAL`, `RESEARCH_CANDIDATE`,
#'   `PARENT_OFFSPRING_EVIDENCE`, `EXCLUDED`) with `exclusion_reason` and
#'   `exclusion_basis` filled for an excluded family. The tier is read off the
#'   reference composition, so a zero-reference-sibling `2P+0O` or `1P+0O` family is a
#'   research candidate here even when this ref_check cleared it for assignment:
#'   the tier records what the genotype evidence says, not what the run was
#'   allowed to do. `assignment_ready` is that separate verdict, and it holds
#'   two conditions at once: the reference authorised the record (its own
#'   verdict, or the caller's explicit external trust under
#'   `allow_unverified_parents = TRUE`) *and* the record can structurally carry
#'   a label. A `1P+0O` family fails the second condition whatever the
#'   authorisation: with one parent and no offspring evidence of its own, its
#'   full-sib model and the corresponding half-sib model are the same by
#'   construction (design §4.6 / §4.9). It is scored and diagnosed and keeps
#'   competing for the family ranking, but no reference verdict lets it write a
#'   `family_id`; when the assignment path scores it, the non-assignment reason
#'   is `single_parent_without_offspring_evidence` (a strict run with no eligible
#'   reference instead reports `no_eligible_reference`). Supply the missing
#'   parent or at least one reference sibling to make the record bindable.
#'   `external_authorised` records the first condition on its own,
#'   so a record the structural condition then held back still shows that the
#'   reference was willing to clear it, and on which basis.
#'
#'   Read the reference status fields by their decision role. `status =
#'   "NOT_CHECKED"` means the family was not examined under this run's strategy;
#'   it is not a failed check. `EXCLUDED` is the qualification tier for a family
#'   not used under this run's rules; it is not proof of non-parentage or
#'   unrelatedness. `assignment_ready` is structural eligibility to carry a
#'   label, not genetic validation or a probability. `external_authorised`
#'   records caller-selected external trust under
#'   `allow_unverified_parents = TRUE`, not approval by an external authority
#'   and not an independent genetic result. `parent-only` is ambiguous between
#'   `2P+0O` and `1P+0O`; read `reference_composition` (P = genotyped parent,
#'   O = genotyped offspring reference sibling).
#' @family assignment
#' @examples
#' sim <- simulate_sibswift_data(n_families = 3, n_snps = 100, seed = 1)
#' ref_check <- sibswift_check_references(
#'   sim$genotype,
#'   parents = sim$parents,
#'   ref_sibs = sim$ref_sibs,
#'   min_effective_markers = 10
#' )
#' ref_check$families[, c("family_id", "status", "assignment_ready")]
#' @export
sibswift_check_references <- function(genotype, parents = NULL, ref_sibs = NULL,
                                  error_rate = 0.001, population_af = NULL,
                                  ref_sib_contamination = 0.01,
                                  ref_sib_mislabel_prior = 0.05,
                                  parent_error_prior = 0.01,
                                  tau_ref_sib_bf = log(100),
                                  tau_ref_sib_gap_bf = log(10),
                                  min_ref_sib_posterior = 0.95,
                                  tau_parent_bf = log(100),
                                  tau_bundle_bf = log(100),
                                  tau_unsampled_bf = log(10),
                                  min_parent_posterior = 0.95,
                                  min_effective_markers = 20L,
                                  min_ref_sib_peers = 2L,
                                  min_parent_support = 2L,
                                  allow_unverified_parents = FALSE,
                                  max_parent_pairs = 10000L,
                                  max_bundle_states = 4096L,
                                  max_iter = 50L,
                                  tol = 1e-4,
                                  candidate_parents = NULL,
                                  apply_permutation = FALSE,
                                  n_cores = 1L) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_count(n_cores, positive = TRUE)
  checkmate::assert_number(ref_sib_contamination, lower = 0, upper = 1)
  checkmate::assert_number(ref_sib_mislabel_prior, lower = 0, upper = 1)
  checkmate::assert_number(parent_error_prior, lower = 0, upper = 1)
  checkmate::assert_number(tau_ref_sib_bf, finite = FALSE)
  checkmate::assert_number(tau_ref_sib_gap_bf, finite = FALSE)
  checkmate::assert_number(min_ref_sib_posterior, lower = 0, upper = 1)
  checkmate::assert_number(tau_parent_bf, finite = FALSE)
  checkmate::assert_number(tau_bundle_bf, finite = FALSE)
  checkmate::assert_number(tau_unsampled_bf, finite = FALSE)
  checkmate::assert_number(min_parent_posterior, lower = 0, upper = 1)
  checkmate::assert_count(min_effective_markers)
  checkmate::assert_count(min_ref_sib_peers)
  checkmate::assert_count(min_parent_support)
  checkmate::assert_flag(allow_unverified_parents)
  checkmate::assert_count(max_parent_pairs, positive = TRUE)
  checkmate::assert_count(max_bundle_states, positive = TRUE)
  checkmate::assert_count(max_iter, positive = TRUE)
  checkmate::assert_number(tol, lower = 0, finite = TRUE)
  checkmate::assert_flag(apply_permutation)

  if (ref_sib_mislabel_prior <= 0 || ref_sib_mislabel_prior >= 1) {
    cli::cli_abort("`ref_sib_mislabel_prior` must be strictly between zero and one.")
  }
  if (parent_error_prior <= 0 || parent_error_prior >= 1) {
    cli::cli_abort("`parent_error_prior` must be strictly between zero and one.")
  }
  if (!is.null(candidate_parents)) {
    .validate_candidate_parents(
      candidate_parents,
      n_markers = ncol(genotype),
      marker_ids = colnames(genotype)
    )
    candidate_ids <- as.character(candidate_parents$parent_id)
    missing_rows <- setdiff(candidate_ids, rownames(genotype))
    if (length(missing_rows) > 0L) {
      cli::cli_abort(c(
        "`candidate_parents` must all have a genotype row in `genotype`.",
        "x" = "Missing: {.val {utils::head(missing_rows, 5L)}}"
      ))
    }
    candidate_geno <- attr(candidate_parents, "geno")
    mismatched <- candidate_ids[vapply(candidate_ids, function(parent_id) {
      !.same_numeric(candidate_geno[parent_id, ], genotype[parent_id, ])
    }, logical(1))]
    if (length(mismatched) > 0L) {
      cli::cli_abort(c(
        "`candidate_parents` genotypes do not match the genotype matrix.",
        "x" = "Mismatched: {.val {utils::head(mismatched, 5L)}}"
      ))
    }
  }
  n_cores_requested <- as.integer(n_cores)
  .parallel_guard(n_cores_requested, "sibswift_check_references()")
  n_cores <- .resolve_cores(n_cores_requested)
  .parallel_hint_cores(n_cores)

  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  .validate_ref_sib_families(parent_entries, ref_sib_table)
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  if (length(family_ids) == 0L) {
    cli::cli_abort("At least one parent family or reference-sibling family is required for reference checking.")
  }

  # Width bound of the dispatch axis: the reference check's sections split along the
  # family and reference-sibling axes, and this takes the larger of the two. The first
  # dispatch builds the cluster from it and uses it through to the end
  # (`axis_bound` of `.parallel_scope_begin()`).
  saved_workers <- .parallel_scope_begin(
    n_cores,
    axis_bound = max(length(family_ids), nrow(ref_sib_table))
  )
  on.exit(.parallel_scope_end(saved_workers), add = TRUE)
  # Outer-parallel reminder: this entry point is itself a top-level call, so
  # callers who invoke only the reference check would never receive it if it were sent
  # only from `sibswift_assign()` (design §10.5.5 item 6). When both are reached in
  # the same call, send it once; the scope is "the same call".
  .parallel_outer_hint(n_cores)
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  ref_sib_object <- if (nrow(ref_sib_table) > 0L) {
    .prepare_ref_sibs(ref_sibs, genotype)
  } else {
    .empty_ref_sib_object(genotype)
  }
  .validate_reference_roles(parent_entries, ref_sib_object)

  # Record the caller's input shape before normalization expands a scalar to one
  # value per marker. The diagnostic reads this field on the assignment side;
  # checks created before it existed can only offer the expanded vector.
  error_rate_mode <- .error_rate_shape(error_rate)

  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  background <- .reference_background(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    population_af = population_af,
    allow_unverified_parents = allow_unverified_parents
  )

  cli::cli_alert_info("Checking complete reference bundles before reference-sibling LOO...")
  parent_check <- .check_parent_records(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    ref_sib_check = NULL,
    population_af = background$population_af,
    error_rate = error_rate,
    parent_error_prior = parent_error_prior,
    tau_parent_bf = tau_parent_bf,
    tau_bundle_bf = tau_bundle_bf,
    tau_unsampled_bf = tau_unsampled_bf,
    min_parent_posterior = min_parent_posterior,
    min_effective_markers = min_effective_markers,
    min_parent_support = min_parent_support,
    max_parent_pairs = max_parent_pairs,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    mode_aware_support = TRUE,
    candidate_parents = candidate_parents,
    n_cores = n_cores
  )

  sibling_check <- .check_sibling_bundles(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    tau_bundle_bf = tau_bundle_bf,
    min_parent_posterior = min_parent_posterior,
    min_effective_markers = min_effective_markers,
    min_ref_sib_peers = min_ref_sib_peers,
    max_bundle_states = max_bundle_states,
    n_cores = n_cores
  )
  bundle_check <- .compose_bundle_check(
    parent_check = parent_check,
    sibling_check = sibling_check,
    family_ids = family_ids
  )

  # One static-block cache for this call, spanning both reference-sibling ref_check passes
  # (design 10.5.8.2). It is local, never written to disk, and dies with the
  # call.
  ref_sib_static_cache <- .static_cache_new()

  cli::cli_alert_info("Localizing reference-sibling records with conditional leave-one-out models...")
  ref_sib_check <- .run_ref_sib_check(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    tau_ref_sib_bf = tau_ref_sib_bf,
    tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
    min_ref_sib_posterior = min_ref_sib_posterior,
    min_effective_markers = min_effective_markers,
    max_iter = max_iter,
    tol = tol,
    n_cores = n_cores,
    static_cache = ref_sib_static_cache
  )
  conditioned_ref_sib_check <- ref_sib_check$table

  unverified_parent_families <- parent_check$family_id[
    parent_check$status %in% c(
      "POSSIBLE_ERROR",
      "RELATIONSHIP_CONFLICT",
      "CONTRADICTED",
      "AMBIGUOUS",
      "INSUFFICIENT_INFORMATION"
    )
  ]
  if (length(unverified_parent_families) > 0L && nrow(ref_sib_object) > 0L) {
    ref_sib_parent_entries <- .apply_record_actions(
      parent_entries,
      .parent_record_actions(
        parent_check,
        allow_unverified_parents = FALSE
      ),
      provisional = "clear"
    )
    ref_sib_check <- .run_ref_sib_check(
      genotype = genotype,
      parent_entries = ref_sib_parent_entries,
      ref_sibs = ref_sib_object,
      family_ids = family_ids,
      population_af = background$population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      tau_ref_sib_bf = tau_ref_sib_bf,
      tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
      min_ref_sib_posterior = min_ref_sib_posterior,
      min_effective_markers = min_effective_markers,
      max_iter = max_iter,
      tol = tol,
      n_cores = n_cores,
      static_cache = ref_sib_static_cache
    )
  }
  ref_sib_check$table <- .add_conditioned_ref_sib(
    ref_sib_check = ref_sib_check$table,
    parent_conditioned = conditioned_ref_sib_check
  )
  parent_check <- .add_parent_loo_support(
    parent_check = parent_check,
    ref_sibs = ref_sib_object,
    ref_sib_check = ref_sib_check$table
  )
  component_ambiguity <- .component_ambiguity(
    conditioned_ref_sib_check = conditioned_ref_sib_check,
    parent_check = parent_check,
    family_ids = family_ids
  )

  record_actions <- .parent_record_actions(
    parent_check = parent_check,
    allow_unverified_parents = allow_unverified_parents
  )
  parent_check$isolated_sire <- record_actions$isolated_sire
  parent_check$isolated_dam <- record_actions$isolated_dam

  frozen <- .freeze_reference_check(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    ref_sib_check = ref_sib_check$table,
    parent_check = parent_check,
    bundle_check = bundle_check,
    component_ambiguity = component_ambiguity,
    family_ids = family_ids,
    min_ref_sib_peers = min_ref_sib_peers,
    allow_unverified_parents = allow_unverified_parents,
    record_actions = record_actions
  )

  provisional_parent_pairs <- .search_0p_parents(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_parent_pairs = max_parent_pairs,
    max_bundle_states = max_bundle_states,
    candidate_parents = candidate_parents,
    n_cores = n_cores
  )

  public_ref_sib_check <- ref_sib_check$table
  public_ref_sib_check$best_alternative_type <- NULL
  out <- list(
    ref_sibs = public_ref_sib_check,
    parents = parent_check,
    bundles = bundle_check,
    provisional_parent_pairs = provisional_parent_pairs,
    component_ambiguity = component_ambiguity,
    families = frozen$families,
    checked_ref_sibs = frozen$ref_sibs,
    checked_parents = frozen$parents,
    permutation_applied = FALSE,
    permutation_map = NULL,
    ref_sibs_original = NULL,
    ref_sib_log_bf_matrix = ref_sib_check$log_bf_matrix,
    ref_sib_effective_marker_count = ref_sib_check$effective_marker_count,
    background_metadata = list(
      frequency_source = background$frequency_source,
      sample_ids = background$sample_ids,
      marker_ids = colnames(genotype)
    ),
    population_af = background$population_af,
    error_rate = error_rate,
    error_rate_mode = error_rate_mode,
    convergence = ref_sib_check$convergence,
    # The versioned source record (design section 3.4) replaces the earlier
    # field-by-field contract. It is filled in below, once `params` exists: the
    # record freezes the reference check conditions it ran under, so it cannot be built
    # from a list that already contains it.
    contract = NULL,
    params = list(
      model = "reference_bundle_check_v3",
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      parent_error_prior = parent_error_prior,
      tau_ref_sib_bf = tau_ref_sib_bf,
      tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
      min_ref_sib_posterior = min_ref_sib_posterior,
      tau_parent_bf = tau_parent_bf,
      tau_bundle_bf = tau_bundle_bf,
      tau_unsampled_bf = tau_unsampled_bf,
      min_parent_posterior = min_parent_posterior,
      min_effective_markers = min_effective_markers,
      min_ref_sib_peers = min_ref_sib_peers,
      min_parent_support = min_parent_support,
      allow_unverified_parents = allow_unverified_parents,
      max_parent_pairs = max_parent_pairs,
      max_bundle_states = max_bundle_states,
      max_iter = max_iter,
      tol = tol,
      candidate_parents_used = !is.null(candidate_parents),
      apply_permutation = apply_permutation,
      # This reference check's own run record: the widest dispatch this call actually made
      # (`1L` when it ran serially) beside the caller's request. An assignment
      # call that computed this ref_check inside itself summarizes both stages in
      # its own record (design 10.5.5, item 1).
      n_cores = .parallel_workers_used(),
      n_cores_requested = n_cores_requested
    )
  )
  class(out) <- "sibswift_reference_check"
  out$contract <- .reference_contract_v2(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    family_ids = family_ids,
    candidate_parents = candidate_parents,
    background = background,
    population_af = out$population_af,
    error_rate = out$error_rate,
    error_rate_mode = out$error_rate_mode,
    params = out$params,
    conclusions = .check_conclusions(out)
  )
  if (apply_permutation) {
    permutation_map <- .ref_sib_permutation_plan(
      component_ambiguity = component_ambiguity,
      conditioned_ref_sib_check = conditioned_ref_sib_check
    )
    if (!is.null(permutation_map)) {
      permuted_ref_sibs <- ref_sib_table
      permuted_index <- match(
        permutation_map$individual_id,
        permuted_ref_sibs$individual_id
      )
      permuted_ref_sibs$family_id[permuted_index] <- permutation_map$to_family
      applied <- sibswift_check_references(
        genotype = genotype,
        parents = parents,
        ref_sibs = permuted_ref_sibs,
        error_rate = error_rate,
        population_af = population_af,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = ref_sib_mislabel_prior,
        parent_error_prior = parent_error_prior,
        tau_ref_sib_bf = tau_ref_sib_bf,
        tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
        min_ref_sib_posterior = min_ref_sib_posterior,
        tau_parent_bf = tau_parent_bf,
        tau_bundle_bf = tau_bundle_bf,
        tau_unsampled_bf = tau_unsampled_bf,
        min_parent_posterior = min_parent_posterior,
        min_effective_markers = min_effective_markers,
        min_ref_sib_peers = min_ref_sib_peers,
        min_parent_support = min_parent_support,
        allow_unverified_parents = allow_unverified_parents,
        max_parent_pairs = max_parent_pairs,
        max_bundle_states = max_bundle_states,
        max_iter = max_iter,
        tol = tol,
        candidate_parents = candidate_parents,
        apply_permutation = FALSE,
        # The permutation recompute is part of the global handling this stage
        # keeps in the master process, and it never takes the outer `n_cores`
        # (design 10.5.5, item 1). It is pinned at `1L` explicitly rather than
        # by leaving the argument out.
        n_cores = 1L
      )
      applied$permutation_applied <- TRUE
      applied$permutation_map <- permutation_map
      applied$ref_sibs_original <- ref_sib_object
      # The recompute received the already expanded vector, so its own shape
      # record cannot speak for this call. Keep the shape this call recorded.
      applied$error_rate_mode <- out$error_rate_mode
      applied$params$apply_permutation <- TRUE
      # The object returned is this call's ref_check, so its run record is this
      # call's, not the pinned recompute's.
      applied$params$n_cores <- out$params$n_cores
      applied$params$n_cores_requested <- out$params$n_cores_requested
      # Rebuild the source record for the object actually returned. The
      # original reference-sibling map stays the caller's; the effective map carries the
      # permuted family labels the reference check ran with. Permutation can change which
      # reference records count as bindable, so the record quotes this object's
      # own frequencies rather than the outer call's.
      effective_map <- .ref_sib_contract_map(ref_sib_object)
      effective_index <- match(
        permutation_map$individual_id,
        effective_map$individual_id
      )
      effective_map$family_id[effective_index] <- permutation_map$to_family
      applied$contract <- .reference_contract_v2(
        genotype = genotype,
        parent_entries = parent_entries,
        ref_sibs = ref_sib_object,
        family_ids = family_ids,
        candidate_parents = candidate_parents,
        background = list(
          frequency_source = applied$background_metadata$frequency_source,
          sample_ids = applied$background_metadata$sample_ids
        ),
        population_af = applied$population_af,
        error_rate = applied$error_rate,
        error_rate_mode = applied$error_rate_mode,
        params = applied$params,
        conclusions = .check_conclusions(applied),
        ref_sib_effective_map = effective_map,
        permutation_applied = TRUE,
        permutation_map = permutation_map
      )
      return(applied)
    }
  }
  .warn_state_space_cap(out, max_bundle_states)
  out
}

# A record capped by `max_bundle_states` is downgraded to
# INSUFFICIENT_INFORMATION for a computational reason, not an evidential one.
# The ref_check tables carry `state_space_exceeded`, but callers reading only
# `status` cannot tell the two apart, so the warning must distinguish them.
.warn_state_space_cap <- function(ref_check, max_bundle_states) {
  capped <- lapply(c("parents", "bundles"), function(component) {
    table <- ref_check[[component]]
    if (is.null(table) || !"state_space_exceeded" %in% names(table)) {
      return(character(0))
    }
    flag <- table$state_space_exceeded
    table$family_id[!is.na(flag) & flag]
  })
  capped <- sort(unique(unlist(capped, use.names = FALSE)))
  if (length(capped) == 0L) {
    return(invisible(FALSE))
  }
  cli::cli_warn(c(
    paste(
      "{length(capped)} famil{?y/ies} hit the {.arg max_bundle_states} cap",
      "and {cli::qty(length(capped))}{?was/were} recorded as",
      "INSUFFICIENT_INFORMATION for lack of computation, not lack of evidence."
    ),
    "i" = "Affected: {.val {capped}}.",
    "i" = paste(
      "Raise {.arg max_bundle_states} (currently {max_bundle_states}) to score",
      "them, and read the {.code state_space_exceeded} column of",
      "{.code $bundles} and {.code $parents} to keep the two causes apart."
    )
  ))
  invisible(TRUE)
}

#' Print an sibswift reference check
#'
#' @param x An `sibswift_reference_check` object.
#' @param ... Additional arguments, currently ignored.
#' @return `x`, invisibly.
#' @family assignment
#' @export
print.sibswift_reference_check <- function(x, ...) {
  cli::cli_h1(paste(.brand(), "Reference Check"))
  cli::cli_text("Families: {nrow(x$families)}")
  cli::cli_text("Structurally assignment-ready (not genetic validation): {sum(x$families$assignment_ready)}")
  if (nrow(x$ref_sibs) > 0L) {
    cli::cli_text("Reference siblings: {nrow(x$ref_sibs)}")
    print(table(x$ref_sibs$status))
  }
  if (nrow(x$parents) > 0L) {
    cli::cli_text("Parent records: {nrow(x$parents)}")
    print(table(x$parents$status))
  }
  capped <- sum(x$bundles$state_space_exceeded, na.rm = TRUE)
  if (capped > 0L) {
    cli::cli_text(
      "State-space capped: {capped} (not scored; raise max_bundle_states)"
    )
  }
  invisible(x)
}

.complete_parent_entries <- function(parent_entries, family_ids) {
  out <- stats::setNames(vector("list", length(family_ids)), family_ids)
  for (family_id in family_ids) {
    parent <- parent_entries[[family_id]]
    out[[family_id]] <- if (is.null(parent)) {
      list(
        family_id = family_id,
        sire_id = NA_character_,
        dam_id = NA_character_,
        sire_geno = NULL,
        dam_geno = NULL
      )
    } else {
      parent
    }
  }
  out
}

.validate_ref_sib_families <- function(parent_entries, ref_sib_table) {
  if (length(parent_entries) == 0L || nrow(ref_sib_table) == 0L) {
    return(invisible(TRUE))
  }
  unknown <- setdiff(unique(ref_sib_table$family_id), names(parent_entries))
  if (length(unknown) > 0L) {
    cli::cli_abort(c(
      "Reference sibling family IDs must exist in the declared candidate family set.",
      "x" = sprintf("Unknown reference-sibling families: %s", paste(unknown, collapse = ", "))
    ))
  }
  invisible(TRUE)
}

.empty_ref_sib_object <- function(genotype) {
  table <- data.frame(
    individual_id = character(0),
    family_id = character(0),
    weight = numeric(0),
    stringsAsFactors = FALSE
  )
  structure(
    table,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = genotype[FALSE, , drop = FALSE]
  )
}

.validate_reference_roles <- function(parent_entries, ref_sibs) {
  overlap <- intersect(.parent_ids(parent_entries), ref_sibs$individual_id)
  if (length(overlap) > 0L) {
    cli::cli_abort(c(
      "Reference individuals cannot be both registered parents and offspring reference siblings.",
      "x" = sprintf("Overlapping IDs: %s", paste(utils::head(overlap, 5L), collapse = ", "))
    ))
  }
  invisible(TRUE)
}

.parent_ids <- function(parent_entries) {
  ids <- unique(unlist(lapply(parent_entries, function(parent) {
    c(parent$sire_id, parent$dam_id)
  }), use.names = FALSE))
  ids[!is.na(ids) & ids != ""]
}

.parent_map <- function(parent_entries) {
  data.frame(
    family_id = names(parent_entries),
    sire_id = vapply(parent_entries, function(parent) parent$sire_id, character(1)),
    dam_id = vapply(parent_entries, function(parent) parent$dam_id, character(1)),
    stringsAsFactors = FALSE
  )
}

.reference_contract <- function(genotype, parent_entries, ref_sibs,
                                     family_ids = NULL,
                                     candidate_parent_ids = character(0)) {
  if (is.null(family_ids)) {
    family_ids <- sort(union(names(parent_entries), unique(ref_sibs$family_id)))
  }
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  parent_ids <- .parent_ids(parent_entries)
  reference_ids <- union(parent_ids, ref_sibs$individual_id)
  list(
    marker_ids = colnames(genotype),
    family_ids = family_ids,
    parent_ids = parent_ids,
    ref_sib_ids = ref_sibs$individual_id,
    parent_map = .parent_map(parent_entries),
    ref_sib_map = as.data.frame(
      ref_sibs[, c("individual_id", "family_id", "weight"), drop = FALSE],
      stringsAsFactors = FALSE
    ),
    reference_genotype = genotype[reference_ids, , drop = FALSE],
    # Frozen contract (2026-09-24): record the candidate parent IDs that
    # actually took part in the reference check, so that
    # `sibswift_assign(test_ids, reference_check = ...)` can run an intersection
    # guard before scoring.
    candidate_parent_ids = sort(as.character(candidate_parent_ids))
  )
}

.reference_background <- function(genotype, parent_entries, ref_sibs,
                                       population_af,
                                       allow_unverified_parents = FALSE) {
  if (!is.null(population_af)) {
    return(list(
      population_af = .population_af(genotype, population_af),
      frequency_source = "user_supplied",
      sample_ids = character(0)
    ))
  }

  reference_ids <- union(.parent_ids(parent_entries), ref_sibs$individual_id)
  reference_ids <- intersect(reference_ids, rownames(genotype))
  sample_ids <- intersect(
    .frequency_sample_ids(
      parent_entries,
      ref_sibs,
      allow_unverified_parents = allow_unverified_parents
    ),
    rownames(genotype)
  )
  # A reference made only of the zero-reference-sibling layer has nothing formally
  # bindable to estimate from. Those records are still scored, so a frequency
  # is still needed; fall back to the whole reference set rather than refusing
  # to run. Design section 2.5's empty-reference shape (a reference that can
  # bind nothing) reaches this through here.
  if (length(sample_ids) == 0L) {
    sample_ids <- reference_ids
  }
  if (length(sample_ids) == 0L) {
    cli::cli_abort("`population_af` is required when no genotyped reference records are available.")
  }
  list(
    population_af = .population_af(genotype[sample_ids, , drop = FALSE]),
    frequency_source = "reference_records_unvalidated",
    sample_ids = sample_ids
  )
}

# The reference records the default allele frequency is estimated from (design
# 3.3.1; adjudication of 2026-10-08, Q2). The frequency is one number used by
# every hypothesis, and the zero-reference-sibling research layer is scored against it --
# but that layer does not help estimate it. Adding such a candidate therefore
# cannot move the frequencies the formally bindable families are scored with;
# it can still move the gaps and the refusals, because it joins their
# alternative sets. A `2P+0O` record on the external-trust channel counts as
# formally bindable in this run, so its parents stay in the sample, exactly as
# they did before the layer existed. A `1P+0O` record is never bindable and
# never contributes. A caller-supplied `population_af` bypasses this entirely:
# those frequencies are used as given.
.frequency_sample_ids <- function(parent_entries, ref_sibs,
                                       allow_unverified_parents = FALSE) {
  family_ids <- sort(union(names(parent_entries), unique(ref_sibs$family_id)))
  if (length(family_ids) == 0L) {
    return(character(0))
  }
  parent_n <- vapply(family_ids, function(family_id) {
    .known_parent_count(parent_entries[[family_id]])
  }, integer(1))
  ref_sib_n <- tabulate(
    match(ref_sibs$family_id, family_ids),
    nbins = length(family_ids)
  )
  composition <- paste0(parent_n, "P+", ref_sib_n, "O")
  research_layer <- composition %in% c("2P+0O", "1P+0O") &
    !(allow_unverified_parents & composition == "2P+0O")
  kept_ids <- family_ids[!research_layer]
  kept_parents <- unique(unlist(lapply(
    parent_entries[kept_ids],
    function(parent) c(parent$sire_id, parent$dam_id)
  ), use.names = FALSE))
  kept_parents <- kept_parents[!is.na(kept_parents) & kept_parents != ""]
  union(kept_parents, ref_sibs$individual_id[ref_sibs$family_id %in% kept_ids])
}

# Design 10.5.8.1: reuse the converged round's scores only when the
# responsibility vector after the last update is bitwise identical to the one
# that produced them. `identical()`'s defaults treat `0` and `-0` as equal;
# `num.eq = FALSE` and `single.NA = FALSE` close that gap. A loop that never
# ran (`scored_responsibility = NULL`) or ended without convergence always
# takes the rebuild path.
.reuse_final_scores <- function(converged, responsibility,
                                     scored_responsibility) {
  isTRUE(converged) &&
    !is.null(scored_responsibility) &&
    identical(
      responsibility,
      scored_responsibility,
      num.eq = FALSE,
      single.NA = FALSE
    )
}

# The iteration loop stays here, in the master: the responsibility update, the
# global `max_change`, the stall count, the damping and the stopping rule (design
# 10.5.2b, 10.5.2c). Only the scoring of one round -- `.ref_sib_loo_scores()`
# -- splits by reference sibling, and each round's pieces are merged back before any of the
# above sees them.
.run_ref_sib_check <- function(genotype, parent_entries, ref_sibs,
                                   family_ids, population_af, error_rate,
                                   ref_sib_contamination,
                                   ref_sib_mislabel_prior, tau_ref_sib_bf,
                                   tau_ref_sib_gap_bf, min_ref_sib_posterior,
                                   min_effective_markers, max_iter, tol,
                                   n_cores = 1L, static_cache = NULL) {
  if (nrow(ref_sibs) == 0L) {
    return(list(
      table = .empty_ref_sib_check(),
      log_bf_matrix = matrix(
        numeric(0),
        nrow = 0L,
        ncol = length(family_ids),
        dimnames = list(character(0), family_ids)
      ),
      effective_marker_count = matrix(
        integer(0),
        nrow = 0L,
        ncol = length(family_ids),
        dimnames = list(character(0), family_ids)
      ),
      convergence = list(
        converged = TRUE,
        iterations = 0L,
        max_change = 0,
        max_change_trace = numeric(0),
        adaptive_damping_used = FALSE,
        damping = 0
      )
    ))
  }

  # Design 10.5.8.3: the previous build's state for the loop below and for the
  # post-loop call. It is created here, inside one ref_check call, and never leaves
  # it; the second ref_check pass of `sibswift_check_references()` gets its own.
  check_state <- new.env(parent = emptyenv())
  responsibility <- rep(1, nrow(ref_sibs))
  names(responsibility) <- ref_sibs$individual_id
  converged <- FALSE
  scored_responsibility <- NULL
  max_change <- Inf
  iterations <- 0L
  max_change_trace <- numeric(max_iter)
  previous_change <- Inf
  stalled_iterations <- 0L
  damping <- 0

  for (iteration in seq_len(max_iter)) {
    scored_responsibility <- responsibility
    scores <- .ref_sib_loo_scores(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache,
      state = check_state
    )
    classified <- .classify_ref_sib_scores(
      ref_sibs = ref_sibs,
      log_bf_matrix = scores$log_bf_matrix,
      effective_marker_count = scores$effective_marker_count,
      peer_count = scores$peer_count,
      parent_count = scores$parent_count,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      tau_ref_sib_bf = tau_ref_sib_bf,
      tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
      min_ref_sib_posterior = min_ref_sib_posterior,
      min_effective_markers = min_effective_markers
    )
    proposed <- classified$recorded_family_posterior
    names(proposed) <- ref_sibs$individual_id
    proposed[!is.finite(proposed)] <- 0
    max_change <- max(abs(proposed - responsibility))
    if (damping == 0 && is.finite(previous_change)) {
      stalled_iterations <- if (max_change >= 0.99 * previous_change) {
        stalled_iterations + 1L
      } else {
        0L
      }
      if (stalled_iterations >= 2L) {
        damping <- 0.5
      }
    }
    previous_change <- max_change
    updated <- damping * responsibility + (1 - damping) * proposed
    max_change_trace[[iteration]] <- max_change
    responsibility <- updated
    iterations <- iteration
    if (max_change <= tol) {
      converged <- TRUE
      break
    }
  }

  # Design 10.5.8.1: after convergence, the scores of the last loop iteration
  # are the scores of the final responsibility vector whenever that vector did
  # not move bitwise. Reuse only under that exact condition; anything else
  # (non-convergence, a loop that never ran, any bitwise difference) takes the
  # original rebuild path. The fixed-scoring-context requirement of the design
  # holds inside this single function call.
  if (!.reuse_final_scores(
    converged = converged,
    responsibility = responsibility,
    scored_responsibility = scored_responsibility
  )) {
    scores <- .ref_sib_loo_scores(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache,
      state = check_state
    )
  }
  classified <- .classify_ref_sib_scores(
    ref_sibs = ref_sibs,
    log_bf_matrix = scores$log_bf_matrix,
    effective_marker_count = scores$effective_marker_count,
    peer_count = scores$peer_count,
    parent_count = scores$parent_count,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    tau_ref_sib_bf = tau_ref_sib_bf,
    tau_ref_sib_gap_bf = tau_ref_sib_gap_bf,
    min_ref_sib_posterior = min_ref_sib_posterior,
    min_effective_markers = min_effective_markers
  )
  classified$responsibility <- classified$recorded_family_posterior
  classified$loo_converged <- converged
  if (!converged) {
    classified$status[] <- "NON_CONVERGED"
    classified$suggested_family[] <- NA_character_
  }

  list(
    table = classified,
    log_bf_matrix = scores$log_bf_matrix,
    effective_marker_count = scores$effective_marker_count,
    convergence = list(
      converged = converged,
      iterations = iterations,
      max_change = max_change,
      max_change_trace = max_change_trace[seq_len(iterations)],
      adaptive_damping_used = damping > 0,
      damping = damping
    )
  )
}

# The reference-sibling-axis split of the reference-sibling ref_check (design 10.5.2b, implementation
# order step two). Everything family-shaped -- the weighted reference-sibling table, the
# family models and the leave-one-out cache -- is assembled here, in the master,
# once for the round; a task then holds one reference sibling and reads that context as
# given. Every task of a round must see the same complete responsibility vector,
# the same family models and the same cache, and it does: they are built before
# the dispatch and nothing writes to them afterwards. The responsibility update,
# the global `max_change`, the stall count, the damping and the stopping rule
# stay in `.run_ref_sib_check()`, and they run only after this round's
# pieces have been merged back (design 10.5.2b, 10.5.2c).
#
# Design 10.5.8.3 adds a second decision before any of that: when `state` holds
# the previous build of the same ref_check call and every frozen input still
# matches, only the affected families' rows are rebuilt. The decision is made
# here, in the master, before any dispatch; the state never enters a worker.
.ref_sib_loo_scores <- function(genotype, parent_entries, ref_sibs,
                                    family_ids, responsibility, population_af,
                                    error_rate, ref_sib_contamination,
                                    n_cores = 1L, static_cache = NULL,
                                    state = NULL) {
  n_family <- length(family_ids)
  weighted_ref_sibs <- ref_sibs
  weighted_ref_sibs$weight <- ref_sibs$weight * responsibility[ref_sibs$individual_id]
  weighted_ref_sibs$weight[
    !is.finite(weighted_ref_sibs$weight) |
      weighted_ref_sibs$weight <= .Machine$double.eps
  ] <- 0
  attr(weighted_ref_sibs, "geno") <- attr(ref_sibs, "geno")

  domain <- .check_domain_value(
    genotype = genotype,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
  plan <- .check_partial_plan(
    previous = if (is.null(state)) NULL else state$previous,
    domain = domain,
    weighted_ref_sibs = weighted_ref_sibs,
    parent_entries = parent_entries,
    family_ids = family_ids,
    marker_ids = colnames(genotype)
  )

  # Full path: no usable previous state, a frozen input moved, or every family
  # affected. This is the expression the function has always run.
  if (is.null(plan) || length(plan$affected) == n_family) {
    built <- .ref_sib_loo_full(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache
    )
    .check_state_store(
      state = state,
      domain = domain,
      weighted_ref_sibs = weighted_ref_sibs,
      parent_entries = parent_entries,
      family_ids = family_ids,
      model = built$model,
      cache = built$cache,
      scores = built$scores,
      mode = "full",
      affected = if (is.null(plan)) character(0) else plan$affected
    )
    return(built$scores)
  }

  previous <- state$previous

  # Reuse path (design 10.5.8.3): no family moved, so every score column stays.
  # The two per-reference-sibling counts are still recomputed -- `peer_count` reads the
  # current responsibility vector directly.
  if (length(plan$affected) == 0L) {
    scores <- list(
      log_bf_matrix = previous$log_bf_matrix,
      effective_marker_count = previous$effective_marker_count,
      peer_count = .check_peer_count(ref_sibs, responsibility),
      parent_count = .check_parent_count(
        ref_sibs, previous$cache, family_ids
      )
    )
    .check_state_store(
      state = state,
      domain = domain,
      weighted_ref_sibs = weighted_ref_sibs,
      parent_entries = parent_entries,
      family_ids = family_ids,
      model = previous$model,
      cache = previous$cache,
      scores = scores,
      mode = "none",
      affected = plan$affected
    )
    return(scores)
  }

  # Partial path: rebuild the affected families; keep every other family's
  # model rows, cache rows and score columns bitwise as they were.
  affected <- plan$affected
  index <- match(affected, family_ids)
  sub_model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = weighted_ref_sibs,
    family_ids = affected,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = TRUE,
    static_cache = static_cache,
    static_family_axis = family_ids,
    static_family_index = index
  )
  model <- .check_splice_model(
    previous_model = previous$model,
    sub_model = sub_model,
    affected = affected,
    family_ids = family_ids
  )
  if (is.null(model)) {
    # The subset build did not have the shape the splice verifies. Rebuild in
    # full rather than read a shape that could not be checked.
    built <- .ref_sib_loo_full(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      n_cores = n_cores,
      static_cache = static_cache
    )
    .check_state_store(
      state = state,
      domain = domain,
      weighted_ref_sibs = weighted_ref_sibs,
      parent_entries = parent_entries,
      family_ids = family_ids,
      model = built$model,
      cache = built$cache,
      scores = built$scores,
      mode = "full",
      affected = affected
    )
    return(built$scores)
  }
  cache <- .check_splice_cache(
    previous_cache = previous$cache,
    evidence = plan$evidence,
    affected = affected,
    family_ids = family_ids
  )
  scores <- .ref_sib_loo_partial(
    genotype = genotype,
    previous = previous,
    sub_model = sub_model,
    affected = affected,
    index = index,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    responsibility = responsibility,
    weighted_ref_sibs = weighted_ref_sibs,
    cache = cache
  )
  .check_state_store(
    state = state,
    domain = domain,
    weighted_ref_sibs = weighted_ref_sibs,
    parent_entries = parent_entries,
    family_ids = family_ids,
    model = model,
    cache = cache,
    scores = scores,
    mode = "partial",
    affected = affected
  )
  scores
}

# The full build, unchanged from the expression the function has always run.
# It returns the score matrices together with the family model and the
# leave-one-out cache, because the partial path keeps both for the next build.
.ref_sib_loo_full <- function(genotype, parent_entries, ref_sibs,
                                  family_ids, responsibility, weighted_ref_sibs,
                                  population_af, error_rate,
                                  ref_sib_contamination, n_cores,
                                  static_cache) {
  model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = weighted_ref_sibs,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = TRUE,
    static_cache = static_cache
  )
  cache <- .ref_sib_loo_cache(
    parent_entries = parent_entries,
    ref_sibs = weighted_ref_sibs,
    family_ids = family_ids,
    background_obs = model$background_obs,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    # The build just validated this table's key and shape; the leave-one-out
    # cache reads the same object instead of computing a second copy.
    ref_sib_log_probability = if (is.null(static_cache)) {
      NULL
    } else {
      static_cache$ref_sib_log_probability
    }
  )
  list(
    scores = .ref_sib_loo_score_model(
      genotype = genotype,
      ref_sibs = ref_sibs,
      family_ids = family_ids,
      responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs,
      model = model,
      cache = cache,
      n_cores = n_cores
    ),
    model = model,
    cache = cache
  )
}

# Score one round's reference siblings against a model whose family axis is the round's
# complete `family_ids`. The parallel split and the serial expression are the
# ones this function has always had (design 10.5.2b); only the two callers
# around it moved.
.ref_sib_loo_score_model <- function(genotype, ref_sibs, family_ids,
                                         responsibility, weighted_ref_sibs,
                                         model, cache, n_cores) {
  n_ref_sib <- nrow(ref_sibs)
  # A family no reference can speak for at all: every cell of its column is
  # undecidable, whichever reference sibling asks. Decided once per round, in the master,
  # and read-only from here on.
  unsupported <- cache$parent_count == 0L & cache$positive_ref_sib_count == 0L
  ref_sib_geno <- attr(ref_sibs, "geno")

  if (n_cores > 1L && n_ref_sib > 1L) {
    pieces <- .parallel_map(
      seq_len(n_ref_sib),
      .ref_sib_loo_dispatch(
        genotype = genotype,
        ref_sibs = ref_sibs,
        family_ids = family_ids,
        responsibility = responsibility,
        weighted_ref_sibs = weighted_ref_sibs,
        unsupported = unsupported,
        model = model,
        cache = cache,
        ref_sib_geno = ref_sib_geno
      ),
      n_cores
    )
    return(.merge_ref_sib_loo(pieces, ref_sibs, family_ids))
  }

  # One lane, or one reference sibling: the expression this function has always run.
  scored <- .score_tests(
    test_genotype = genotype[ref_sibs$individual_id, , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative
  )
  log_bf <- scored$log_bf
  effective <- scored$effective
  peer_count <- integer(n_ref_sib)
  parent_count <- integer(n_ref_sib)
  log_bf[, unsupported] <- NA_real_
  effective[, unsupported] <- 0L

  for (ii in seq_len(n_ref_sib)) {
    cell <- .ref_sib_loo_cell(
      ii = ii, ref_sibs = ref_sibs, family_ids = family_ids,
      responsibility = responsibility, weighted_ref_sibs = weighted_ref_sibs,
      model = model, cache = cache, ref_sib_geno = ref_sib_geno
    )
    log_bf[ii, cell$family_index] <- cell$log_bf
    effective[ii, cell$family_index] <- cell$effective
    peer_count[[ii]] <- cell$peer_count
    parent_count[[ii]] <- cell$parent_count
  }

  list(
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = peer_count,
    parent_count = parent_count
  )
}

# Score only the affected families' columns (design 10.5.8.3, retention table).
# The score kernel is the same one-row-per-reference-sibling call over the subset model;
# every other column is copied from the previous build bitwise. Own-family
# leave-one-out cells are rewritten only for reference siblings whose recorded family is
# in `affected`. The unsupported mask is applied after scoring, so a family
# returning from unsupported to supported is scored afresh, never unmasked.
.ref_sib_loo_partial <- function(genotype, previous, sub_model,
                                     affected, index, ref_sibs,
                                     family_ids, responsibility,
                                     weighted_ref_sibs, cache) {
  scored <- .score_tests(
    test_genotype = genotype[ref_sibs$individual_id, , drop = FALSE],
    predictive_obs = sub_model$predictive_obs,
    paternal_half_sib_obs = sub_model$paternal_half_sib_obs,
    maternal_half_sib_obs = sub_model$maternal_half_sib_obs,
    background_obs = sub_model$background_obs,
    informative = sub_model$informative,
    relationship_informative = sub_model$relationship_informative
  )
  log_bf <- previous$log_bf_matrix
  effective <- previous$effective_marker_count
  log_bf[, index] <- scored$log_bf
  effective[, index] <- scored$effective
  unsupported <- cache$parent_count == 0L & cache$positive_ref_sib_count == 0L
  masked <- index[unsupported[index]]
  if (length(masked) > 0L) {
    log_bf[, masked] <- NA_real_
    effective[, masked] <- 0L
  }

  sub_cache <- .check_sub_cache(cache, index)
  ref_sib_geno <- attr(ref_sibs, "geno")
  for (ii in which(ref_sibs$family_id %in% affected)) {
    cell <- .ref_sib_loo_cell(
      ii = ii, ref_sibs = ref_sibs, family_ids = affected,
      responsibility = responsibility, weighted_ref_sibs = weighted_ref_sibs,
      model = sub_model, cache = sub_cache, ref_sib_geno = ref_sib_geno
    )
    log_bf[ii, index[[cell$family_index]]] <- cell$log_bf
    effective[ii, index[[cell$family_index]]] <- cell$effective
  }

  list(
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = .check_peer_count(ref_sibs, responsibility),
    parent_count = .check_parent_count(ref_sibs, cache, family_ids)
  )
}

# The closure handed to the dispatch (design 10.5.8.2, 10.5.8.6). Its
# environment holds only this round's model, leave-one-out cache and dispatch
# parameters -- the objects a task reads. The static block cache lives in the
# master's `.ref_sib_loo_scores()` frame and is deliberately absent: a PSOCK
# worker would otherwise serialize and receive the whole base block on every
# dispatch. The environment's parent is the package namespace, so the closure
# still resolves the scoring functions there.
.ref_sib_loo_dispatch <- function(genotype, ref_sibs, family_ids,
                                      responsibility, weighted_ref_sibs,
                                      unsupported, model, cache, ref_sib_geno) {
  context <- new.env(parent = environment(.ref_sib_loo_piece))
  context$genotype <- genotype
  context$ref_sibs <- ref_sibs
  context$family_ids <- family_ids
  context$responsibility <- responsibility
  context$weighted_ref_sibs <- weighted_ref_sibs
  context$unsupported <- unsupported
  context$model <- model
  context$cache <- cache
  context$ref_sib_geno <- ref_sib_geno
  fun <- function(ii) {
    .ref_sib_loo_piece(
      ii = ii, genotype = genotype, ref_sibs = ref_sibs,
      family_ids = family_ids, responsibility = responsibility,
      weighted_ref_sibs = weighted_ref_sibs, unsupported = unsupported,
      model = model, cache = cache, ref_sib_geno = ref_sib_geno
    )
  }
  environment(fun) <- context
  fun
}

# One reference sibling's task in the parallel path: its own row of the score matrix, plus
# the shared per-reference-sibling bookkeeping below. The row comes from the same
# `.score_tests()` the serial path calls once on all reference siblings -- the same
# function on one row instead of all rows -- so any discrepancy can only come
# from the dispatch itself, which is what the regression tests pin down. The
# call is left without a lane count on purpose: this code already runs inside a
# worker, and a second dispatch from here is refused (design 10.5.5, item 6).
.ref_sib_loo_piece <- function(ii, genotype, ref_sibs, family_ids,
                                   responsibility, weighted_ref_sibs, unsupported,
                                   model, cache, ref_sib_geno) {
  scored <- .score_tests(
    test_genotype = genotype[ref_sibs$individual_id[ii], , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative
  )
  row_log_bf <- scored$log_bf[1L, ]
  row_effective <- scored$effective[1L, ]
  row_log_bf[unsupported] <- NA_real_
  row_effective[unsupported] <- 0L
  cell <- .ref_sib_loo_cell(ii, ref_sibs, family_ids, responsibility,
                                weighted_ref_sibs, model, cache, ref_sib_geno)
  row_log_bf[[cell$family_index]] <- cell$log_bf
  row_effective[[cell$family_index]] <- cell$effective
  list(
    individual_id = ref_sibs$individual_id[[ii]],
    log_bf = row_log_bf,
    effective = row_effective,
    peer_count = cell$peer_count,
    parent_count = cell$parent_count
  )
}

# The per-reference-sibling bookkeeping both paths share: the two counts that travel beside
# the score row, and the leave-one-out cell of the reference sibling's own recorded family.
# `peer_count` counts the other reference siblings of the same family whose responsibility
# still stands at 0.5 or above, read off this round's complete vector exactly as
# the master built it before the dispatch.
.ref_sib_loo_cell <- function(ii, ref_sibs, family_ids, responsibility,
                                  weighted_ref_sibs, model, cache, ref_sib_geno) {
  family_id <- ref_sibs$family_id[[ii]]
  family_index <- match(family_id, family_ids)
  reduced_index <- seq_len(nrow(ref_sibs)) != ii
  peer_count <- sum(
    ref_sibs$family_id[reduced_index] == family_id &
      responsibility[ref_sibs$individual_id[reduced_index]] >= 0.5
  )
  parent_count <- cache$parent_count[[family_index]]
  ref_sib_is_positive <- weighted_ref_sibs$weight[[ii]] > .Machine$double.eps
  loo_ref_sib_count <- cache$positive_ref_sib_count[[family_index]] - ref_sib_is_positive
  if (parent_count == 0L && loo_ref_sib_count == 0L) {
    return(list(
      family_index = family_index,
      peer_count = peer_count,
      parent_count = parent_count,
      log_bf = NA_real_,
      effective = 0L
    ))
  }
  own_score <- .ref_sib_own_loo_score(
    observed = ref_sib_geno[ii, ],
    ref_sib_weight = weighted_ref_sibs$weight[[ii]],
    family_index = family_index,
    full_log_state = model$family_log_state,
    background_obs = model$background_obs,
    cache = cache
  )
  list(
    family_index = family_index,
    peer_count = peer_count,
    parent_count = parent_count,
    log_bf = own_score$log_bf,
    effective = own_score$effective
  )
}

# The per-round merge: pieces go back by position, and the reference-sibling and family
# axes are checked before anything is written (design 10.5.2c: merge first, then
# update responsibility, with the axes aligned). A piece that is missing, names
# another reference sibling, or carries a score row that is not this round's families in
# this round's order aborts the call -- a misplaced row would quietly score the
# wrong individual, which is exactly the kind of change this feature promises
# not to make.
.merge_ref_sib_loo <- function(pieces, ref_sibs, family_ids) {
  n_ref_sib <- nrow(ref_sibs)
  n_family <- length(family_ids)
  individual_ids <- ref_sibs$individual_id
  log_bf <- matrix(
    0, n_ref_sib, n_family,
    dimnames = list(individual_ids, family_ids)
  )
  effective <- matrix(
    0L, n_ref_sib, n_family,
    dimnames = list(individual_ids, family_ids)
  )
  peer_count <- integer(n_ref_sib)
  parent_count <- integer(n_ref_sib)
  for (ii in seq_len(n_ref_sib)) {
    piece <- pieces[[ii]]
    if (is.null(piece) ||
      !identical(piece$individual_id, individual_ids[[ii]])) {
      cli::cli_abort(c(
        "The reference-sibling-axis merge lost track at reference sibling {ii} of {n_ref_sib}.",
        "x" = paste(
          "Pieces are merged by position; a missing or misplaced piece would",
          "score the wrong individual."
        ),
        "i" = "The call aborts rather than returning mislabelled scores."
      ))
    }
    if (!identical(names(piece$log_bf), family_ids) ||
      !identical(names(piece$effective), family_ids)) {
      cli::cli_abort(c(
        "The piece for reference sibling {.val {individual_ids[[ii]]}} does not carry this round's families.",
        "x" = paste(
          "Its score row must hold one value per family, in the round's family",
          "order."
        ),
        "i" = "The call aborts rather than returning mislabelled scores."
      ))
    }
    # Check the payload's type and shape item by item (design §10.5.5 item 2);
    # see the helper below.
    .check_ref_sib_piece(piece, individual_ids[[ii]])
    log_bf[ii, ] <- piece$log_bf
    effective[ii, ] <- piece$effective
    peer_count[[ii]] <- piece$peer_count
    parent_count[[ii]] <- piece$parent_count
  }
  list(
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = peer_count,
    parent_count = parent_count
  )
}

# Type and shape checks for one reference-sibling payload slice (design §10.5.5 item 2):
# when the column names line up but the types do not, assignment happens
# quietly — a double gets truncated to integer (`effective` is an integer
# matrix), or an entire row is replaced by something else — and no result would
# reveal that this slice differs from the others. The same applies to the two
# evidence counts: each must be a single non-NA integer scalar, and unknown
# values (NA) are stopped here too.
.check_ref_sib_piece <- function(piece, individual_id) {
  shape_ok <- is.double(piece$log_bf) && is.integer(piece$effective) &&
    is.integer(piece$peer_count) && length(piece$peer_count) == 1L &&
    is.integer(piece$parent_count) && length(piece$parent_count) == 1L
  if (!shape_ok) {
    cli::cli_abort(c(
      paste(
        "The piece for reference sibling {.val {individual_id}} does not carry this",
        "round's scores in the shape they are built in."
      ),
      "x" = paste(
        "A score row is a double vector per family, a marker count is an",
        "integer vector per family, and the two evidence counts are one",
        "non-NA integer each."
      ),
      "i" = "The call aborts rather than writing a row the scores would silently absorb."
    ))
  }
  if (is.na(piece$peer_count) || is.na(piece$parent_count)) {
    cli::cli_abort(c(
      "The piece for reference sibling {.val {individual_id}} carries an unknown evidence count.",
      "x" = "Both counts are read off this round's inputs and are always known.",
      "i" = "The call aborts rather than writing an unknown into this round's record."
    ))
  }
  invisible(NULL)
}

# Validate a table handed in from the build before the leave-one-out cache reads
# it. The build checks its own table, and this boundary checks it again so a
# caller cannot pass a partly usable table into the scoring path.
.check_ref_sib_table <- function(ref_sib_log_probability, n_marker) {
  if (!is.double(ref_sib_log_probability) ||
      !is.array(ref_sib_log_probability) ||
      !identical(dim(ref_sib_log_probability), c(n_marker, 3L, 3L, 3L)) ||
      anyNA(ref_sib_log_probability)) {
    cli::cli_abort(c(
      "The reference-sibling table handed to the leave-one-out cache is malformed.",
      "x" = "Expected {n_marker} x 3 x 3 x 3 doubles with no missing values.",
      "i" = "The ref_check aborts rather than use a table that is only partly usable."
    ))
  }
  invisible(NULL)
}

.ref_sib_loo_cache <- function(parent_entries, ref_sibs, family_ids,
                                   background_obs, error_rate,
                                   ref_sib_contamination,
                                   ref_sib_log_probability = NULL) {
  n_marker <- nrow(background_obs)
  transmission <- .transmission_array()
  emission <- array(NA_real_, dim = c(n_marker, 3L, 3L))
  if (is.null(ref_sib_log_probability)) {
    ref_sib_log_probability <- array(NA_real_, dim = c(n_marker, 3L, 3L, 3L))
    for (marker in seq_len(n_marker)) {
      marker_emission <- .genotype_emission(error_rate[[marker]])
      emission[marker, , ] <- marker_emission
      for (observed in 0:2) {
        family_probability <- .offspring_obs_prob(
          transmission,
          marker_emission,
          observed
        )
        robust_probability <-
          (1 - ref_sib_contamination) * family_probability +
          ref_sib_contamination * background_obs[marker, observed + 1L]
        ref_sib_log_probability[marker, observed + 1L, , ] <- log(robust_probability)
      }
    }
  } else {
    .check_ref_sib_table(ref_sib_log_probability, n_marker)
    for (marker in seq_len(n_marker)) {
      marker_emission <- .genotype_emission(error_rate[[marker]])
      emission[marker, , ] <- marker_emission
    }
  }

  # One implementation for the full and the partial paths (design 10.5.8.3):
  # the counts and evidence blocks are read off the same inputs here and in
  # `.ref_sib_loo_evidence()`.
  evidence <- .ref_sib_loo_evidence(
    parent_entries = parent_entries,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    marker_ids = rownames(background_obs)
  )

  list(
    transmission = transmission,
    emission = emission,
    ref_sib_log_probability = ref_sib_log_probability,
    parent_evidence = evidence$parent_evidence,
    ref_sib_evidence_count = evidence$ref_sib_evidence_count,
    parent_count = evidence$parent_count,
    positive_ref_sib_count = evidence$positive_ref_sib_count
  )
}

.ref_sib_own_loo_score <- function(observed, ref_sib_weight, family_index,
                                       full_log_state, background_obs, cache) {
  n_marker <- length(observed)
  log_state <- full_log_state[family_index, , , , drop = FALSE]
  dim(log_state) <- c(n_marker, 3L, 3L)
  observed_marker <- which(!is.na(observed))
  if (ref_sib_weight > .Machine$double.eps && length(observed_marker) > 0L) {
    for (marker in observed_marker) {
      log_state[marker, , ] <- log_state[marker, , ] -
        ref_sib_weight * cache$ref_sib_log_probability[marker, observed[[marker]] + 1L, , ]
    }
  }

  removed_evidence <- integer(n_marker)
  if (ref_sib_weight > .Machine$double.eps) {
    removed_evidence[observed_marker] <- 1L
  }
  has_evidence <- cache$parent_evidence[family_index, ] |
    cache$ref_sib_evidence_count[family_index, ] - removed_evidence > 0L
  predictive <- matrix(NA_real_, n_marker, 3L)
  for (marker in seq_len(n_marker)) {
    state_probability <- .normalize_log_state(
      log_state[marker, , ],
      family_id = dimnames(full_log_state)[[1L]][[family_index]],
      marker_id = rownames(background_obs)[[marker]]
    )
    child_probability <- vapply(seq_len(3L), function(genotype) {
      sum(state_probability * cache$transmission[, , genotype])
    }, numeric(1))
    predictive[marker, ] <- as.numeric(child_probability %*% cache$emission[marker, , ])
  }
  informative <- has_evidence & rowSums(
    abs(predictive - background_obs) > 64 * .Machine$double.eps
  ) > 0L
  evidence_marker <- observed_marker[informative[observed_marker]]
  if (length(evidence_marker) == 0L) {
    return(list(log_bf = 0, effective = 0L))
  }
  observed_index <- cbind(evidence_marker, observed[evidence_marker] + 1L)
  list(
    log_bf = sum(
      log(predictive[observed_index]) - log(background_obs[observed_index])
    ),
    effective = length(evidence_marker)
  )
}

.classify_ref_sib_scores <- function(ref_sibs, log_bf_matrix,
                                         effective_marker_count, peer_count,
                                         parent_count, ref_sib_mislabel_prior,
                                         tau_ref_sib_bf, tau_ref_sib_gap_bf,
                                         min_ref_sib_posterior,
                                         min_effective_markers) {
  out <- data.frame(
    individual_id = ref_sibs$individual_id,
    recorded_family = ref_sibs$family_id,
    original_weight = ref_sibs$weight,
    status = NA_character_,
    recorded_family_log_bf = NA_real_,
    recorded_family_posterior = NA_real_,
    best_hypothesis = NA_character_,
    best_log_bf = NA_real_,
    best_posterior = NA_real_,
    best_alternative = NA_character_,
    best_alternative_type = NA_character_,
    best_alternative_log_bf = NA_real_,
    own_vs_alternative_gap_log_bf = NA_real_,
    unknown_posterior = NA_real_,
    suggested_family = NA_character_,
    effective_marker_count = integer(nrow(ref_sibs)),
    best_effective_marker_count = integer(nrow(ref_sibs)),
    peer_ref_sib_count = peer_count,
    known_parent_count = parent_count,
    responsibility = NA_real_,
    loo_converged = NA,
    stringsAsFactors = FALSE
  )
  family_ids <- colnames(log_bf_matrix)
  n_alternative <- length(family_ids)
  background_index <- n_alternative + 1L

  for (ii in seq_len(nrow(ref_sibs))) {
    recorded_family <- ref_sibs$family_id[[ii]]
    recorded_index <- match(recorded_family, family_ids)
    family_bf <- stats::setNames(
      as.numeric(log_bf_matrix[ii, , drop = TRUE]),
      family_ids
    )
    own_bf <- family_bf[[recorded_index]]
    own_effective <- effective_marker_count[ii, recorded_index]
    out$recorded_family_log_bf[[ii]] <- own_bf
    out$effective_marker_count[[ii]] <- own_effective

    log_prior <- rep(
      log(ref_sib_mislabel_prior / n_alternative),
      background_index
    )
    names(log_prior) <- c(family_ids, "UNKNOWN")
    log_prior[[recorded_index]] <- log1p(-ref_sib_mislabel_prior)
    hypothesis_bf <- c(family_bf, UNKNOWN = 0)
    hypothesis_bf[is.na(hypothesis_bf)] <- -Inf
    log_weight <- hypothesis_bf + log_prior
    posterior <- .normalize_log_weights(log_weight)
    order_index <- .rank_hypotheses(log_weight)
    best_index <- order_index[[1L]]
    best <- names(log_weight)[[best_index]]
    best_is_background <- best_index == background_index
    alternatives <- setdiff(seq_along(log_weight), recorded_index)
    alternative_index <- .rank_hypotheses(log_weight[alternatives])
    best_alternative_index <- alternatives[alternative_index[[1L]]]
    best_alternative <- names(log_weight)[[best_alternative_index]]

    out$recorded_family_posterior[[ii]] <- posterior[[recorded_index]]
    out$best_hypothesis[[ii]] <- best
    out$best_log_bf[[ii]] <- hypothesis_bf[[best_index]]
    out$best_posterior[[ii]] <- posterior[[best_index]]
    best_effective <- if (best_is_background) {
      own_effective
    } else {
      effective_marker_count[ii, best_index]
    }
    out$best_effective_marker_count[[ii]] <- best_effective
    out$best_alternative[[ii]] <- best_alternative
    out$best_alternative_type[[ii]] <- if (
      best_alternative_index == background_index
    ) {
      "background"
    } else {
      "family"
    }
    out$best_alternative_log_bf[[ii]] <- hypothesis_bf[[best_alternative_index]]
    out$own_vs_alternative_gap_log_bf[[ii]] <-
      log_weight[[recorded_index]] - log_weight[[best_alternative_index]]
    out$unknown_posterior[[ii]] <- posterior[[background_index]]

    own_supported <- is.finite(own_bf) && own_effective >= min_effective_markers
    own_decisive <- own_supported &&
      own_bf >= tau_ref_sib_bf &&
      out$own_vs_alternative_gap_log_bf[[ii]] >= tau_ref_sib_gap_bf &&
      posterior[[recorded_index]] >= min_ref_sib_posterior
    alternative_gap <- if (length(order_index) >= 2L) {
      log_weight[[order_index[[1L]]]] - log_weight[[order_index[[2L]]]]
    } else {
      Inf
    }
    alternative_decisive <- best_index != recorded_index &&
      posterior[[best_index]] >= min_ref_sib_posterior &&
      alternative_gap >= tau_ref_sib_gap_bf
    known_alternative_decisive <- alternative_decisive &&
      !best_is_background &&
      best_effective >= min_effective_markers &&
      hypothesis_bf[[best_index]] >= tau_ref_sib_bf

    decision <- .ref_sib_decision(
      own_supported = own_supported,
      own_decisive = own_decisive,
      known_alternative_decisive = known_alternative_decisive,
      unknown_decisive = alternative_decisive && best_is_background,
      best = best
    )
    out$status[[ii]] <- decision$status
    out$suggested_family[[ii]] <- decision$suggested_family
  }

  out
}

.ref_sib_decision <- function(own_supported, own_decisive,
                                  known_alternative_decisive,
                                  unknown_decisive, best) {
  if (own_decisive) {
    return(list(status = "CONFIRMED", suggested_family = NA_character_))
  }
  if (known_alternative_decisive) {
    return(list(status = "MISASSIGNED", suggested_family = best))
  }
  if (own_supported && unknown_decisive) {
    return(list(status = "OUTLIER", suggested_family = NA_character_))
  }
  status <- if (own_supported) "AMBIGUOUS" else "INSUFFICIENT_INFORMATION"
  list(status = status, suggested_family = NA_character_)
}

.normalize_log_weights <- function(log_weight) {
  finite <- is.finite(log_weight)
  out <- stats::setNames(numeric(length(log_weight)), names(log_weight))
  if (!any(finite)) {
    return(out)
  }
  maximum <- max(log_weight[finite])
  weight <- exp(log_weight[finite] - maximum)
  # This normalizer feeds reference-sibling classifications, parent posteriors and
  # responsibility updates. It deliberately keeps the original `sum()`
  # reduction so the assignment-only denominator repair cannot move those
  # ref_check decisions.
  out[finite] <- weight / sum(weight)
  out
}

.rank_hypotheses <- function(log_weight) {
  valid <- !is.na(log_weight)
  index <- which(valid)
  index[order(-log_weight[valid], names(log_weight)[valid], na.last = NA)]
}

.known_parent_count <- function(parent) {
  if (is.null(parent)) {
    return(0L)
  }
  as.integer(.entry_has_parent(parent, "sire")) +
    as.integer(.entry_has_parent(parent, "dam"))
}

.empty_ref_sib_check <- function() {
  data.frame(
    individual_id = character(0),
    recorded_family = character(0),
    original_weight = numeric(0),
    status = character(0),
    recorded_family_log_bf = numeric(0),
    recorded_family_posterior = numeric(0),
    best_hypothesis = character(0),
    best_log_bf = numeric(0),
    best_posterior = numeric(0),
    best_alternative = character(0),
    best_alternative_type = character(0),
    best_alternative_log_bf = numeric(0),
    own_vs_alternative_gap_log_bf = numeric(0),
    unknown_posterior = numeric(0),
    suggested_family = character(0),
    effective_marker_count = integer(0),
    best_effective_marker_count = integer(0),
    peer_ref_sib_count = integer(0),
    known_parent_count = integer(0),
    responsibility = numeric(0),
    loo_converged = logical(0),
    stringsAsFactors = FALSE
  )
}

.bundle_state_spec <- function(genotype, child_ids, child_weight,
                                    population_af, error_rate,
                                    ref_sib_mislabel_prior,
                                    max_bundle_states,
                                    enumerate_states = TRUE) {
  n_child <- length(child_ids)
  if (!enumerate_states) {
    state <- matrix(
      TRUE,
      nrow = 1L,
      ncol = n_child,
      dimnames = list(NULL, child_ids)
    )
    background_loglik <- vapply(child_ids, function(child_id) {
      .background_loglik(
        observed = genotype[child_id, ],
        population_af = population_af,
        error_rate = error_rate
      )
    }, numeric(1))
    weighted_background <- child_weight * background_loglik
    return(list(
      exceeded = FALSE,
      state_count = 1L,
      state = state,
      state_log_prior = 0,
      child_ids = child_ids,
      child_weight = child_weight,
      weighted_background = weighted_background,
      background_loglik = sum(weighted_background)
    ))
  }
  if (n_child > floor(log(max_bundle_states, base = 2))) {
    return(list(
      exceeded = TRUE,
      state_count = 2^n_child,
      child_ids = child_ids,
      child_weight = child_weight
    ))
  }

  n_state <- as.integer(2^n_child)
  state_index <- seq.int(0L, n_state - 1L)
  state <- if (n_child == 0L) {
    matrix(logical(0), nrow = 1L, ncol = 0L)
  } else {
    out <- vapply(seq_len(n_child), function(bit) {
      bitwAnd(state_index, bitwShiftL(1L, bit - 1L)) != 0L
    }, logical(n_state))
    matrix(out,
      nrow = n_state, ncol = n_child,
      dimnames = list(NULL, child_ids)
    )
  }
  background_loglik <- vapply(child_ids, function(child_id) {
    .background_loglik(
      observed = genotype[child_id, ],
      population_af = population_af,
      error_rate = error_rate
    )
  }, numeric(1))
  weighted_background <- child_weight * background_loglik
  state_log_prior <- if (n_child == 0L) {
    0
  } else {
    rowSums(ifelse(
      state,
      log1p(-ref_sib_mislabel_prior),
      log(ref_sib_mislabel_prior)
    ))
  }

  list(
    exceeded = FALSE,
    state_count = n_state,
    state = state,
    state_log_prior = state_log_prior,
    child_ids = child_ids,
    child_weight = child_weight,
    weighted_background = weighted_background,
    background_loglik = sum(weighted_background)
  )
}

.bundle_marginal <- function(spec, likelihood) {
  if (isTRUE(spec$exceeded)) {
    return(list(
      loglik = NA_real_,
      effective = 0L,
      valid_posterior = rep(NA_real_, length(spec$child_ids)),
      state_count = spec$state_count,
      state_space_exceeded = TRUE
    ))
  }

  n_state <- nrow(spec$state)
  state_loglik <- rep(-Inf, n_state)
  state_effective <- integer(n_state)
  for (index in seq_len(n_state)) {
    valid <- which(spec$state[index, ])
    fit <- likelihood(valid)
    invalid <- setdiff(seq_along(spec$child_ids), valid)
    state_loglik[[index]] <- fit$loglik + sum(spec$weighted_background[invalid])
    state_effective[[index]] <- fit$effective
  }

  log_weight <- state_loglik + spec$state_log_prior
  marginal <- .log_sum_exp_values(log_weight)
  posterior <- numeric(length(log_weight))
  finite <- is.finite(log_weight)
  if (any(finite)) {
    posterior[finite] <- exp(log_weight[finite] - marginal)
  }
  valid_posterior <- if (ncol(spec$state) == 0L) {
    numeric(0)
  } else {
    colSums(spec$state * posterior)
  }
  all_valid <- if (ncol(spec$state) == 0L) {
    1L
  } else {
    which(rowSums(spec$state) == ncol(spec$state))[[1L]]
  }

  list(
    loglik = marginal,
    effective = state_effective[[all_valid]],
    valid_posterior = valid_posterior,
    state_count = spec$state_count,
    state_space_exceeded = FALSE
  )
}

.bundle_candidate_loglik <- function(genotype, spec, sire_geno,
                                          dam_geno, population_af,
                                          error_rate,
                                          ref_sib_contamination,
                                          static = NULL) {
  out <- .bundle_marginal(spec, function(valid) {
    .shared_offspring_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[valid],
      child_weight = spec$child_weight[valid],
      sire_geno = sire_geno,
      dam_geno = dam_geno,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
  })
  out$background_loglik <- if (isTRUE(spec$exceeded)) {
    NA_real_
  } else {
    spec$background_loglik
  }
  out$bundle_log_bf <- out$loglik - out$background_loglik
  out
}

# The **family-independent** layer of the candidate cache (W5 profiling
# candidate 1).
#
# The outer loop of `.bundle_candidate_cache()` runs over markers ×
# parent-observation combinations and depends only on `genotype` /
# `population_af` / `error_rate`, **not on `spec` (the family)**; but it lives
# inside the cache function, so every family recomputes it — F families means
# F passes. W5 profiling measured this function at 55.6 % of total
# `sibswift_assign()` time, and most of that is exactly this repeated
# family-independent part.
#
# The extraction moves only **where** the computation happens; it does not
# change the inputs, association order, or call sequence of any floating-point
# operation: `parent_log_state` / `offspring_probability` / `background_obs`
# are computed per marker in advance and then read back. Parent normalizers are
# evaluated only for parent-index states requested by downstream candidates;
# their values are the same doubles as the self-built path, pinned by
# `benchmarks/test_bundle_cache_precompute_equivalence.R`.
#
# `prior` / `emission` (W5 profiling candidate 5) were already computed inside
# the loop but were not returned, so `.shared_parent_loglik()` recomputed
# the same pair per marker on the other half of the call chain. This only
# returns them as well; values still come from the same `.hwe_probs()` /
# `.genotype_emission()` and the same `population_af` / `error_rate`.
#
# Memory cost: n_marker × 16 4×4 state matrices (about 2.3 MB for 1,129
# markers), plus the new `prior` (3 doubles per marker) and `emission` (3×3 per
# marker), about 108 KB for 1,129 markers, negligible in the reference check's total
# footprint.
#
# @return list, for `.bundle_candidate_cache(precompute = )` and
#   `.shared_parent_loglik(precompute = )`.
.bundle_precompute <- function(genotype, population_af, error_rate,
                                    parent_index_usage = NULL) {
  observed_values <- c(0, 1, 2, NA_real_)
  parent_observation <- expand.grid(
    sire = observed_values,
    dam = observed_values,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  n_marker <- ncol(genotype)
  n_parent_observation <- nrow(parent_observation)
  marker_id <- colnames(genotype)
  if (is.null(parent_index_usage)) {
    parent_index_usage <- matrix(
      TRUE,
      nrow = n_marker,
      ncol = n_parent_observation
    )
  }
  stopifnot(identical(
    dim(parent_index_usage),
    c(n_marker, n_parent_observation)
  ))
  # `parent_informative` only looks at whether the parent observation is
  # missing; it is independent of marker and state.
  parent_informative <- !is.na(parent_observation$sire) |
    !is.na(parent_observation$dam)
  transmission <- .transmission_array()

  background_obs <- vector("list", n_marker)
  offspring_probability <- vector("list", n_marker)
  parent_log_state <- vector("list", n_marker)
  prior_by_marker <- vector("list", n_marker)
  emission_by_marker <- vector("list", n_marker)
  parent_normalizer <- matrix(
    NA_real_,
    nrow = n_marker,
    ncol = n_parent_observation
  )

  for (marker in seq_len(n_marker)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    prior_by_marker[[marker]] <- prior
    emission_by_marker[[marker]] <- emission
    background_obs[[marker]] <- as.numeric(prior %*% emission)
    offspring_probability[[marker]] <- lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
    states <- vector("list", n_parent_observation)
    for (parent_index in seq_len(n_parent_observation)) {
      sire_observed <- parent_observation$sire[[parent_index]]
      dam_observed <- parent_observation$dam[[parent_index]]
      state <- outer(log(prior), log(prior), "+")
      if (!is.na(sire_observed)) {
        state <- sweep(
          state,
          1L,
          log(emission[, sire_observed + 1L]),
          "+"
        )
      }
      if (!is.na(dam_observed)) {
        state <- sweep(
          state,
          2L,
          log(emission[, dam_observed + 1L]),
          "+"
        )
      }
      states[[parent_index]] <- state
      if (parent_index_usage[marker, parent_index]) {
        parent_normalizer[marker, parent_index] <- .log_sum_exp(
          state,
          family_id = "BUNDLE_CACHE",
          marker_id = marker_id[[marker]]
        )
      }
    }
    parent_log_state[[marker]] <- states
  }

  list(
    parent_observation = parent_observation,
    parent_informative = parent_informative,
    n_marker = n_marker,
    n_parent_observation = n_parent_observation,
    marker_id = marker_id,
    background_obs = background_obs,
    offspring_probability = offspring_probability,
    prior = prior_by_marker,
    emission = emission_by_marker,
    parent_log_state = parent_log_state,
    parent_normalizer = parent_normalizer,
    # The transmission model is carried out with this precomputation too: the
    # per-marker log tables below are determined jointly by it, `emission`, and
    # `background_obs`, so keeping them in one return value closes the
    # dependency structure by construction.
    transmission = transmission
  )
}

.bundle_precompute_usage <- function(precompute, parent_index_usage) {
  stopifnot(identical(
    dim(parent_index_usage),
    dim(precompute$parent_normalizer)
  ))
  needed <- parent_index_usage & is.na(precompute$parent_normalizer)
  for (marker in which(rowSums(needed) > 0L)) {
    for (parent_index in which(needed[marker, ])) {
      precompute$parent_normalizer[marker, parent_index] <- .log_sum_exp(
        precompute$parent_log_state[[marker]][[parent_index]],
        family_id = "BUNDLE_CACHE",
        marker_id = precompute$marker_id[[marker]]
      )
    }
  }
  precompute
}

.parent_pair_usage <- function(sire_genotypes, dam_genotypes, n_marker,
                                    include_missing = FALSE) {
  usage <- matrix(FALSE, nrow = n_marker, ncol = 16L)
  for (index in seq_along(sire_genotypes)) {
    parent_index <- .parent_index_pair(
      sire_genotypes[[index]],
      dam_genotypes[[index]],
      n_marker
    )
    usage[cbind(seq_len(n_marker), parent_index)] <- TRUE
  }
  if (include_missing) {
    missing_index <- .parent_index_pair(NULL, NULL, n_marker)
    usage[cbind(seq_len(n_marker), missing_index)] <- TRUE
  }
  usage
}

# Wrap one batch's family-independent precomputation as a closure that is
# built once and reused thereafter.
#
# A closure rather than building it directly before the `lapply` keeps the
# evaluation timing identical to the original: the original computed these
# only for families that actually reached `.bundle_candidate_cache()`,
# and a family can **return early** because `known_parent_n == 0`, because
# reference-sibling information is insufficient, or because the state space is too large.
# Building unconditionally at the start of a batch would make those families do
# work they never did — and would also trigger errors early that previously
# never fired.
.precompute_thunk <- function(genotype, population_af, error_rate) {
  cached <- NULL
  function(parent_index_usage = NULL) {
    if (is.null(parent_index_usage)) {
      parent_index_usage <- matrix(FALSE, nrow = ncol(genotype), ncol = 16L)
    }
    if (is.null(cached)) {
      cached <<- .bundle_precompute(
        genotype = genotype,
        population_af = population_af,
        error_rate = error_rate,
        parent_index_usage = parent_index_usage
      )
    } else {
      cached <<- .bundle_precompute_usage(cached, parent_index_usage)
    }
    cached
  }
}

# H4: the per-marker static layer for sibling-bundle checks. It differs from
# `.bundle_precompute()` in two ways: first, it builds **only the parent
# state in which both parent observations are missing** (sibling-bundle checks
# carry no parent genotypes, so no consumer reads the other 15 combinations);
# second, it builds **lazily per marker**, evaluating only when that marker is
# first actually read, and reused for the whole ref_check thereafter.
#
# Memory cost (measured 2026-10-23 with `object.size()`): 4,792 bytes per
# marker entry. Ten fields account for 3,584: prior 80, emission 344,
# background_obs 80, parent 4x4 log state 344, its normalising constant 56,
# offspring observation probability 1,112, offspring log table 1,112, sire
# path log table 320, single-parent log state 80, its normalising constant 56;
# the remaining 1,208 bytes are the list's own slots, names, and attributes.
# About 46.7 MiB for 10,209 markers and 251 MiB for 55,000 markers, **built
# once per process** (summed across processes when parallel). Of these, prior,
# emission, background_obs, and offspring_probability total 1,616 bytes and are
# used only once at construction, then kept so that the original branch with
# "parent observed" can still read them in place; compress those four first.
# More is stored than that: this layer has no 16 parent-observation
# combinations, so it is leaner than that constructor, but it carries two extra
# log tables for the offspring and the sire.
#
# Why not call `.bundle_precompute()` directly: that constructor
# unconditionally builds all 16 parent-observation combinations. The public
# entry's counterexample (0P reference siblings, two markers, frequencies (0, 0.5), error
# rates (0, 0.001)) previously succeeded, and building unused combinations in
# advance raises an error at a zero probability. Building lazily per marker
# also preserves two original paths: "an all-missing marker does not take part"
# and "return early when the state space is too large" — a family that returns
# early never calls the returned accessor at all.
#
# Only family-independent quantities: prior, emission matrix, background
# observation probability, offspring probabilities for the three observation
# dosages and two log tables, the 4x4 log state and its normalising constant
# when parents are all missing, and the one log table computed along the sire
# path under the shared-single-parent model. Offspring grouping, weights,
# state normalisation, and per-group reduction are not here.
#
# The formal parameters are metadata only; no genotype matrix is accepted.
# The accessor's **enclosing environment is this function's evaluation frame**,
# and every binding in that frame is serialised with the accessor; once a
# matrix were bound there, each PSOCK worker would receive an extra serialised
# copy of the whole matrix (R's serialiser does not deduplicate ordinary atomic
# vectors, and the caller's own `one_family` closure already carries one).
# A 1,000 × 55,000 double matrix is about 420 MiB, enough on top of the
# per-marker static layer to exhaust memory in a large ref_check. The caller's
# `one_family` still uses `genotype` directly; only the copy retained in the
# accessor's environment is removed here.
.sibling_static_thunk <- function(n_marker, marker_id, population_af,
                                       error_rate, ref_sib_contamination) {
  # Both closures receive explicit environments below so that no formal promise
  # can retain the reference check frame or its genotype matrix during serialization.
  transmission <- .transmission_array()
  entries <- vector("list", n_marker)
  build <- function(marker) {
    # Evaluation order matches the original loop in
    # `.shared_offspring_loglik()`: prior, emission, background, parent
    # state, normalising constant, and only then offspring observation
    # probabilities and log tables.
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    background_obs <- as.numeric(prior %*% emission)
    parent_log_state <- outer(log(prior), log(prior), "+")
    parent_normalizer <- .log_sum_exp(
      parent_log_state,
      family_id = "BUNDLE",
      marker_id = marker_id[[marker]]
    )
    offspring_probability <- lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
    full_emission_log <- .offspring_emission_log(
      transmission,
      emission,
      background_obs,
      ref_sib_contamination,
      0:2,
      offspring_probability = offspring_probability
    )
    # The shared-single-parent model's two computation paths are not merged:
    # this builds only the sire table that sibling-bundle checks actually
    # consume; the dam path is still evaluated with `crossprod()` at the call
    # site (see `.shared_parent_emit_log()`).
    sire_emission_log <- .shared_parent_emit_log(
      transmission,
      emission,
      prior,
      background_obs,
      ref_sib_contamination,
      "sire",
      0:2,
      offspring_probability = offspring_probability
    )
    shared_parent_log_state <- log(prior)
    list(
      prior = prior,
      emission = emission,
      background_obs = background_obs,
      parent_log_state = parent_log_state,
      parent_normalizer = parent_normalizer,
      offspring_probability = offspring_probability,
      full_emission_log = full_emission_log,
      sire_emission_log = sire_emission_log,
      shared_parent_log_state = shared_parent_log_state,
      shared_parent_normalizer = .log_sum_exp_values(shared_parent_log_state)
    )
  }
  accessor <- function(marker) {
    entry <- entries[[marker]]
    if (is.null(entry)) {
      entry <- build(marker)
      entries[[marker]] <<- entry
    }
    entry
  }
  build <- utils::removeSource(build)
  accessor <- utils::removeSource(accessor)
  environment(build) <- list2env(
    list(
      population_af = population_af,
      error_rate = error_rate,
      marker_id = marker_id,
      ref_sib_contamination = ref_sib_contamination,
      transmission = transmission
    ),
    parent = .pkg_ns()
  )
  environment(accessor) <- list2env(
    list(entries = entries, build = build),
    parent = .pkg_ns()
  )
  # Callers use this attribute to check that "this static layer and the
  # genotype in hand are the same input"; each of the two accessor entry
  # points checks it once. When wrapping this accessor, carry the attribute
  # along, or the entry points reject it as "not the one this constructor
  # produced".
  attr(accessor, "n_marker") <- n_marker
  accessor
}

.bundle_candidate_cache <- function(genotype, spec, population_af,
                                         error_rate, ref_sib_contamination,
                                         precompute = NULL,
                                         parent_index_usage = NULL) {
  n_marker <- ncol(genotype)
  if (is.null(parent_index_usage)) {
    parent_index_usage <- matrix(TRUE, nrow = n_marker, ncol = 16L)
  }
  stopifnot(identical(dim(parent_index_usage), c(n_marker, 16L)))
  child_genotype <- genotype[spec$child_ids, , drop = FALSE]
  n_state <- nrow(spec$state)
  state_valid <- lapply(seq_len(n_state), function(state_index) {
    which(spec$state[state_index, ])
  })
  active_children <- which(colSums(spec$state) > 0L)
  marker_active <- if (length(active_children) == 0L) {
    rep(FALSE, n_marker)
  } else {
    colSums(!is.na(child_genotype[active_children, , drop = FALSE])) > 0L
  }
  parent_index_usage <- parent_index_usage & marker_active
  # `precompute` has three states: NULL = build in place (backward compatible,
  # and the control path for the equivalence regression); list = use directly;
  # function = read on demand (see `.precompute_thunk()`).
  if (is.function(precompute)) {
    precompute <- precompute(parent_index_usage)
  }
  if (is.null(precompute)) {
    precompute <- .bundle_precompute(
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate,
      parent_index_usage = parent_index_usage
    )
  }
  precompute <- .bundle_precompute_usage(precompute, parent_index_usage)
  parent_informative <- precompute$parent_informative
  contribution <- array(
    0,
    dim = c(n_marker, precompute$n_parent_observation, n_state)
  )
  effective <- array(FALSE, dim = dim(contribution))

  for (marker in seq_len(n_marker)) {
    background_obs <- precompute$background_obs[[marker]]
    offspring_probability <- precompute$offspring_probability[[marker]]
    marker_id <- precompute$marker_id[[marker]]
    marker_states <- precompute$parent_log_state[[marker]]
    marker_observed_child <- lapply(state_valid, function(valid) {
      valid[!is.na(child_genotype[valid, marker])]
    })
    # `log((1 - c) * family_probability + c * background_probability)` depends
    # only on (marker, offspring observation dosage): not on parent_index,
    # state_index, or offspring identity, yet the original recomputed it in the
    # innermost of the marker × 16 parent observations × state × offspring
    # four-level loop. This computes the dosages that actually occur for the
    # marker first (only those used), and the inner loop reads them by original
    # position; weight multiplication and per-offspring accumulation stay in
    # place and in order, so `contribution` / `effective` are bitwise
    # unchanged.
    #
    # The `offspring_probability` passed in, together with `emission` /
    # `background_obs` / `transmission`, all come from the same `precompute`
    # (same ordered marker axis, same `population_af`, same `error_rate`), and
    # `ref_sib_contamination` comes from this call — the five dependencies
    # close by construction, so no stale table is carried across calls.
    observed_dosages <- child_genotype[, marker]
    observed_dosages <- observed_dosages[!is.na(observed_dosages)]
    # The table is built from the non-missing dosages that actually occur for
    # the marker, with no further selection: every value in `observed_child`
    # comes from the same column, so every value the inner loop can index is
    # already in the table; an illegal value (such as 3) goes out of bounds at
    # `offspring_probability[[observed + 1L]]` while the table is built — the
    # same failure point, the same condition class, and the same message as the
    # line before the change.
    emission_log <- .offspring_emission_log(
      precompute$transmission,
      precompute$emission[[marker]],
      background_obs,
      ref_sib_contamination,
      observed_dosages,
      offspring_probability = offspring_probability
    )
    # `child_weight[[child]] * emission_log[[observed + 1L]]` depends only on
    # (marker, child), not on parent_index or state_index; the original
    # recomputed it in the innermost of the marker × parent observation ×
    # state × offspring four-level loop. This computes each offspring's product
    # per marker first and the inner loop reads it by original position; both
    # operands of the addition and their order are unchanged, so
    # `contribution` / `effective` are bitwise unchanged.
    weighted_emission <- lapply(seq_len(nrow(child_genotype)), function(child) {
      observed <- child_genotype[child, marker]
      if (is.na(observed)) {
        return(NULL)
      }
      spec$child_weight[[child]] * emission_log[[observed + 1L]]
    })
    for (parent_index in which(parent_index_usage[marker, ])) {
      parent_log_state <- marker_states[[parent_index]]
      parent_normalizer <- precompute$parent_normalizer[marker, parent_index]
      parent_informative_this <- parent_informative[[parent_index]]
      for (state_index in seq_len(n_state)) {
        observed_child <- marker_observed_child[[state_index]]
        if (length(observed_child) == 0L) {
          next
        }
        joint_log_state <- parent_log_state
        for (child in observed_child) {
          joint_log_state <- joint_log_state + weighted_emission[[child]]
        }
        joint_normalizer <- .log_sum_exp(
          joint_log_state,
          family_id = "BUNDLE_CACHE",
          marker_id = marker_id
        )
        contribution[marker, parent_index, state_index] <-
          joint_normalizer - parent_normalizer
        effective[marker, parent_index, state_index] <-
          parent_informative_this || length(observed_child) >= 2L
      }
    }
  }
  list(contribution = contribution, effective = effective)
}

# `ifelse()` scans `test` and `!test` separately and evaluates all of `yes`
# and `no`, which is the largest pure overhead on this hot path when the marker
# count is large. Rewritten as "encode the whole vector, then overwrite the
# missing positions"; the integer result is bitwise identical:
# `as.integer(NA_real_) + 1L` yields NA, which `4L` then overwrites, and the
# type is still integer. The only difference is `length(x) == 0`: `ifelse`
# returns `logical(0)`, this returns `integer(0)`. That difference stays in a
# local variable and never escapes —
# `parent_index <- sire_code + 4L * (dam_code - 1L)` is `integer(0)` either
# way, so `gather_index` and everything downstream are identical. This is
# measured, not inferred: calling this function directly on a constructed
# 0-marker cache gives `identical()` TRUE.
#
# The encoding depends only on the parent individual's genotype vector, not on
# whom it is paired with or which candidate is scored. Within a family, the
# same pool individual appears repeatedly across hundreds to thousands of
# candidate pairs, so `.score_parent_candidates()` encodes each individual
# once (`.parent_candidate_codes()`), and each scoring pass only does the
# final combination.
.encode_parent_code <- function(genotype, n_marker) {
  observed <- if (is.null(genotype)) rep(NA_real_, n_marker) else genotype
  code <- as.integer(observed) + 1L
  code[is.na(observed)] <- 4L
  code
}

# Replace the parent IDs on both sides of each candidate-table row with lists
# of encoded genotype vectors. `unique()` preserves order and `match()` treats
# NA as an ordinary value in matching; neither consumes random numbers. The
# encoding corresponds item by item to the criterion
# `.parent_candidates()` used to take genotypes (`.has_id()`).
.parent_candidate_codes <- function(ids, pool, n_marker) {
  unique_ids <- unique(ids)
  codes <- lapply(unique_ids, function(parent_id) {
    .encode_parent_code(
      if (.has_id(parent_id)) pool[[parent_id]] else NULL,
      n_marker
    )
  })
  codes[match(ids, unique_ids)]
}

# Combine the two parent-side encodings into one index vector. The expression
# is word for word the line inside `.candidate_from_cache()`; the batch
# reduction rebuilds indices block by block through this copy rather than
# writing it again elsewhere.
.parent_index_pair <- function(sire_geno, dam_geno, n_marker) {
  .encode_parent_code(sire_geno, n_marker) +
    4L * (.encode_parent_code(dam_geno, n_marker) - 1L)
}

# Whether the two rows of this candidate passed in by the batch reduction can
# be used directly: a numeric vector whose length equals the state count. Only
# shape is checked, not values — NA in the reduced result is a legitimate
# result (that state has a missing marker) and must not be treated as
# "unusable" and recomputed into readings from the other path.
.cand_reduced_ok <- function(reduced, n_state) {
  is.list(reduced) &&
    is.numeric(reduced$loglik) && length(reduced$loglik) == n_state &&
    is.numeric(reduced$effective) && length(reduced$effective) == n_state
}

.candidate_from_cache <- function(cache, spec, sire_geno, dam_geno,
                                       state_background = NULL,
                                       trusted = FALSE,
                                       parent_index = NULL,
                                       support = TRUE,
                                       reduced = NULL) {
  n_marker <- dim(cache$contribution)[[1L]]
  if (is.null(parent_index)) {
    parent_index <- .parent_index_pair(sire_geno, dam_geno, n_marker)
  }
  n_state <- nrow(spec$state)
  if (is.null(state_background)) {
    state_background <- vapply(seq_len(n_state), function(state_index) {
      sum(spec$weighted_background[!spec$state[state_index, ]])
    }, numeric(1))
  }
  # The two reduced rows are dispatched by `.cand_kernel_reduce()`: when
  # eligibility passes it uses the compiled kernel, otherwise it runs the
  # pure-R index construction and `colSums` exactly as before the change. The
  # raw `loglik` bytes are the same on both paths; `effective` is guaranteed at
  # the exit by the `as.integer()` on the next line, and the intermediate
  # double's quiet bit differs on NA columns (approved report §9:
  # `a20700000000f87f` versus `a20700000000f07f`), which is not normalised.
  # Background addition and post-processing stay in R and do not move into the
  # accumulator.
  #
  # `reduced` holds the two rows already computed for this candidate by the
  # batch reduction. They are used only when shape and state count both match;
  # otherwise the original dispatch recomputes them, so the answer comes from
  # the same path and no reading is affected.
  if (!.cand_reduced_ok(reduced, n_state)) reduced <- NULL
  if (is.null(reduced)) {
    reduced <- if (isTRUE(trusted)) {
      .cand_reduce_trusted(
        contribution = cache$contribution,
        effective = cache$effective,
        parent_index = parent_index,
        n_state = n_state
      )
    } else {
      .cand_kernel_reduce(
        contribution = cache$contribution,
        effective = cache$effective,
        parent_index = parent_index,
        n_state = n_state
      )
    }
  }
  state_loglik <- reduced$loglik + state_background
  log_weight <- state_loglik + spec$state_log_prior
  marginal <- .log_sum_exp_values(log_weight)
  # The support fields are read only for the registered candidate's row
  # (`.parent_bundle_row()`: `valid_posterior` counts support reference siblings and
  # computes `support_weight`, `effective` enters the state decision). Other
  # candidates have only `$loglik` taken, and the whole post-processing block
  # is skipped; `loglik` itself is still computed above, bitwise unchanged.
  if (!isTRUE(support)) {
    return(list(
      loglik = marginal,
      effective = NA_integer_,
      valid_posterior = NULL,
      state_count = spec$state_count,
      state_space_exceeded = FALSE,
      background_loglik = spec$background_loglik,
      bundle_log_bf = marginal - spec$background_loglik
    ))
  }
  state_effective <- as.integer(reduced$effective)

  posterior <- numeric(n_state)
  finite <- is.finite(log_weight)
  if (any(finite)) {
    posterior[finite] <- exp(log_weight[finite] - marginal)
  }
  valid_posterior <- if (ncol(spec$state) == 0L) {
    numeric(0)
  } else {
    colSums(spec$state * posterior)
  }
  all_valid <- if (ncol(spec$state) == 0L) {
    1L
  } else {
    which(rowSums(spec$state) == ncol(spec$state))[[1L]]
  }

  list(
    loglik = marginal,
    effective = state_effective[[all_valid]],
    valid_posterior = valid_posterior,
    state_count = spec$state_count,
    state_space_exceeded = FALSE,
    background_loglik = spec$background_loglik,
    bundle_log_bf = marginal - spec$background_loglik
  )
}

# Note that `.bundle_marginal()` calls `likelihood(valid)` n_state times,
# once per state, and only the `child_ids` / `child_weight` subsets differ:
# `prior` / `emission` / `background_obs` / `offspring_probability` are
# **independent of the subset**, yet the original recomputed the whole set
# n_state times. With `precompute` passed through they are computed once.
# Bitwise equivalence is unaffected — what is reused is the same batch of
# doubles produced by the same function with the same arguments.
.bundle_half_sib_loglik <- function(genotype, spec,
                                         shared_parent_geno,
                                         shared_role,
                                         population_af, error_rate,
                                         ref_sib_contamination,
                                         precompute = NULL,
                                         static = NULL) {
  .bundle_marginal(spec, function(valid) {
    .shared_parent_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[valid],
      child_weight = spec$child_weight[valid],
      shared_parent_geno = shared_parent_geno,
      shared_role = shared_role,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      precompute = precompute,
      static = static
    )
  })
}

# H4: the family-independent layer at one marker. The parent log states in the
# static layer cover only the combination where **both parent observations are
# missing**; when a parent observation is present, sweep as before and never
# substitute a static value. When `static` is NULL every field is computed in
# place, bitwise identical to before the change.
.offspring_marker_layer <- function(marker, genotype, child_genotype,
                                         observed_index, sire_geno, dam_geno,
                                         transmission, population_af, error_rate,
                                         ref_sib_contamination, static) {
  cached <- if (is.null(static)) NULL else static(marker)
  prior <- if (is.null(cached)) {
    .hwe_probs(population_af[[marker]])
  } else {
    cached$prior
  }
  emission <- if (is.null(cached)) {
    .genotype_emission(error_rate[[marker]])
  } else {
    cached$emission
  }
  background_obs <- if (is.null(cached)) {
    as.numeric(prior %*% emission)
  } else {
    cached$background_obs
  }
  emission_log <- if (is.null(cached)) {
    .offspring_emission_log(
      transmission, emission, background_obs, ref_sib_contamination,
      child_genotype[observed_index, marker]
    )
  } else {
    cached$full_emission_log
  }
  sire_observed <- if (is.null(sire_geno)) NA_real_ else sire_geno[[marker]]
  dam_observed <- if (is.null(dam_geno)) NA_real_ else dam_geno[[marker]]
  if (!is.null(cached) && is.null(sire_geno) && is.null(dam_geno)) {
    return(list(
      sire_observed = sire_observed,
      dam_observed = dam_observed,
      parent_log_state = cached$parent_log_state,
      parent_normalizer = cached$parent_normalizer,
      emission_log = emission_log
    ))
  }
  parent_log_state <- outer(log(prior), log(prior), "+")
  if (!is.na(sire_observed)) {
    parent_log_state <- sweep(
      parent_log_state,
      1L,
      log(emission[, sire_observed + 1L]),
      "+"
    )
  }
  if (!is.na(dam_observed)) {
    parent_log_state <- sweep(
      parent_log_state,
      2L,
      log(emission[, dam_observed + 1L]),
      "+"
    )
  }
  parent_normalizer <- .log_sum_exp(
    parent_log_state,
    family_id = "BUNDLE",
    marker_id = colnames(genotype)[[marker]]
  )
  list(
    sire_observed = sire_observed,
    dam_observed = dam_observed,
    parent_log_state = parent_log_state,
    parent_normalizer = parent_normalizer,
    emission_log = emission_log
  )
}

.shared_offspring_loglik <- function(genotype, child_ids, child_weight,
                                          sire_geno, dam_geno,
                                          population_af, error_rate,
                                          ref_sib_contamination,
                                          cavity = FALSE,
                                          static = NULL) {
  if (length(child_ids) == 0L) {
    return(.empty_cavity_result(child_ids, cavity))
  }
  if (!is.null(static)) {
    # Internal invariant: the static layer and the genotype must come from the
    # same input (the same meaning as the `n_marker` check for `precompute`).
    # On a mismatch the computed numbers would come from a different set of
    # frequencies, with no indication at all.
    stopifnot(identical(attr(static, "n_marker"), ncol(genotype)))
  }

  transmission <- .transmission_array()
  child_genotype <- genotype[child_ids, , drop = FALSE]
  loglik <- 0
  effective <- 0L
  cavity_loglik <- if (cavity) {
    stats::setNames(numeric(length(child_ids)), child_ids)
  } else {
    NULL
  }
  for (marker in seq_len(ncol(genotype))) {
    observed_index <- which(!is.na(child_genotype[, marker]))
    if (length(observed_index) == 0L) {
      next
    }
    layer <- .offspring_marker_layer(
      marker = marker,
      genotype = genotype,
      child_genotype = child_genotype,
      observed_index = observed_index,
      sire_geno = sire_geno,
      dam_geno = dam_geno,
      transmission = transmission,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
    parent_log_state <- layer$parent_log_state
    parent_normalizer <- layer$parent_normalizer
    emission_log <- layer$emission_log
    sire_observed <- layer$sire_observed
    dam_observed <- layer$dam_observed
    joint_log_state <- parent_log_state
    contribution <- vector("list", length(observed_index))
    for (position in seq_along(observed_index)) {
      child <- observed_index[[position]]
      observed <- child_genotype[child, marker]
      contribution[[position]] <- child_weight[[child]] *
        emission_log[[observed + 1L]]
      joint_log_state <- joint_log_state + contribution[[position]]
    }
    joint_normalizer <- .log_sum_exp(
      joint_log_state,
      family_id = "BUNDLE",
      marker_id = colnames(genotype)[[marker]]
    )
    loglik <- loglik + joint_normalizer - parent_normalizer
    if (cavity) {
      cavity_loglik <- cavity_loglik +
        .cavity_marker_increment(
          joint_log_state, parent_log_state, joint_normalizer,
          parent_normalizer, contribution, observed_index,
          length(child_ids)
        )
    }
    parent_informative <- !is.na(sire_observed) || !is.na(dam_observed)
    effective <- effective + as.integer(
      parent_informative || length(observed_index) >= 2L
    )
  }
  .cavity_result(loglik, effective, cavity_loglik, cavity)
}

# Per-marker log emission for each observed dosage, computed once per marker
# instead of once per child. Only the dosages actually present are built.
#
# `offspring_probability` is an optional per-dosage lookup table (taken from
# `.bundle_precompute()$offspring_probability[[marker]]`). When given, it
# reads `[[observed + 1L]]` directly and saves the repeated evaluation in
# `.offspring_obs_prob()`; when not given, compute in place — both paths
# call the same function with the same `transmission` / `emission` /
# `observed`, so the doubles are bitwise identical. This is the same convention
# as the parameter of the same name in `.shared_parent_emit_log()`.
.offspring_emission_log <- function(transmission, emission, background_obs,
                                         ref_sib_contamination, observed_values,
                                         offspring_probability = NULL) {
  lookup <- vector("list", 3L)
  for (observed in unique(observed_values)) {
    index <- observed + 1L
    family_probability <- if (is.null(offspring_probability)) {
      .offspring_obs_prob(
        transmission,
        emission,
        observed
      )
    } else {
      offspring_probability[[index]]
    }
    lookup[[index]] <- log(
      (1 - ref_sib_contamination) * family_probability +
        ref_sib_contamination * background_obs[[index]]
    )
  }
  lookup
}

# Exact leave-one-out increments. The joint log state is additive over children,
# so removing one child is a subtraction. Degenerate markers where a child
# contributes `-Inf` (only reachable at `error_rate = 0`) are re-summed
# explicitly so the result stays identical to a full recomputation.
.cavity_marker_increment <- function(joint_log_state, parent_log_state,
                                          joint_normalizer, parent_normalizer,
                                          contribution, observed_index,
                                          n_child) {
  increment <- rep(joint_normalizer - parent_normalizer, n_child)
  subtractable <- all(vapply(contribution, function(x) all(is.finite(x)), logical(1)))
  for (position in seq_along(observed_index)) {
    peer_log_state <- if (subtractable) {
      joint_log_state - contribution[[position]]
    } else {
      Reduce(`+`, contribution[-position], parent_log_state)
    }
    increment[observed_index[[position]]] <-
      .log_sum_exp_values(peer_log_state) - parent_normalizer
  }
  increment
}

.empty_cavity_result <- function(child_ids, cavity) {
  if (!cavity) {
    return(list(loglik = 0, effective = 0L))
  }
  list(
    loglik = 0,
    effective = 0L,
    cavity_loglik = stats::setNames(numeric(length(child_ids)), child_ids)
  )
}

.cavity_result <- function(loglik, effective, cavity_loglik, cavity) {
  if (!cavity) {
    return(list(loglik = loglik, effective = effective))
  }
  list(loglik = loglik, effective = effective, cavity_loglik = cavity_loglik)
}

# H4: the static value at one marker under the shared-single-parent model. The
# cached log states hold only when the shared parent's genotype is missing;
# when a genotype is given, sweep as before. The static table covers only the
# sire path used by sibling-bundle checks; the dam path keeps `crossprod()` as
# before, and the two paths are not merged on grounds of mathematical symmetry.
.shared_parent_layer <- function(marker, child_genotype,
                                      observed_index,
                                      shared_parent_geno, shared_role,
                                      transmission, population_af,
                                      error_rate, ref_sib_contamination,
                                      precompute, static) {
  # When both `static` and `precompute` are given, `static` wins: it is built
  # per marker by the same constructor and costs only the first read. No call
  # site passes both today (the oracle has no `precompute` formal); this order
  # only keeps future parameter additions from being misread.
  cached <- if (is.null(static)) NULL else static(marker)
  if (!is.null(cached)) {
    prior <- cached$prior
    emission <- cached$emission
    background_obs <- cached$background_obs
    offspring_probability <- cached$offspring_probability
  } else if (is.null(precompute)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    background_obs <- as.numeric(prior %*% emission)
    offspring_probability <- NULL
  } else {
    prior <- precompute$prior[[marker]]
    emission <- precompute$emission[[marker]]
    background_obs <- precompute$background_obs[[marker]]
    offspring_probability <- precompute$offspring_probability[[marker]]
  }
  shared_observed <- if (is.null(shared_parent_geno)) {
    NA_real_
  } else {
    shared_parent_geno[[marker]]
  }
  if (!is.null(cached) && is.null(shared_parent_geno)) {
    shared_log_state <- cached$shared_parent_log_state
    parent_normalizer <- cached$shared_parent_normalizer
  } else {
    shared_log_state <- log(prior)
    if (!is.na(shared_observed)) {
      shared_log_state <- shared_log_state +
        log(emission[, shared_observed + 1L])
    }
    parent_normalizer <- .log_sum_exp_values(shared_log_state)
  }
  emission_log <- if (!is.null(cached) && identical(shared_role, "sire")) {
    cached$sire_emission_log
  } else {
    .shared_parent_emit_log(
      transmission, emission, prior, background_obs, ref_sib_contamination,
      shared_role, child_genotype[observed_index, marker],
      offspring_probability = offspring_probability
    )
  }
  list(
    shared_observed = shared_observed,
    shared_log_state = shared_log_state,
    parent_normalizer = parent_normalizer,
    emission_log = emission_log
  )
}

.shared_parent_loglik <- function(genotype, child_ids, child_weight,
                                       shared_parent_geno, shared_role,
                                       population_af, error_rate,
                                       ref_sib_contamination,
                                       cavity = FALSE,
                                       precompute = NULL,
                                       static = NULL) {
  shared_role <- match.arg(shared_role, c("sire", "dam"))
  if (length(child_ids) == 0L) {
    return(.empty_cavity_result(child_ids, cavity))
  }
  if (!is.null(static)) {
    # The same meaning as the `n_marker` check for `precompute`: the static
    # layer and the genotype must come from the same input.
    stopifnot(identical(attr(static, "n_marker"), ncol(genotype)))
  }
  # `precompute` has the same three states as in
  # `.bundle_candidate_cache()`: NULL = build in place (backward
  # compatible, and the control path for the equivalence regression); list =
  # use directly; function = read on demand.
  #
  # Safe reuse requires that this precomputation was built with the **same**
  # `population_af` / `error_rate`. At the only current call site,
  # `.score_parent_candidates()`, the precomputation and the two
  # parameters passed to this function both come from the same `control`, so
  # the premise holds by construction. The `stopifnot` below catches only the
  # coarsest mismatch, "marker counts do not match" — an internal invariant,
  # not user input.
  if (is.function(precompute)) {
    precompute <- precompute()
  }
  if (!is.null(precompute)) {
    stopifnot(identical(precompute$n_marker, ncol(genotype)))
  }

  transmission <- .transmission_array()
  child_genotype <- genotype[child_ids, , drop = FALSE]
  loglik <- 0
  effective <- 0L
  cavity_loglik <- if (cavity) {
    stats::setNames(numeric(length(child_ids)), child_ids)
  } else {
    NULL
  }
  for (marker in seq_len(ncol(genotype))) {
    observed_index <- which(!is.na(child_genotype[, marker]))
    if (length(observed_index) == 0L) {
      next
    }
    layer <- .shared_parent_layer(
      marker = marker,
      child_genotype = child_genotype,
      observed_index = observed_index,
      shared_parent_geno = shared_parent_geno,
      shared_role = shared_role,
      transmission = transmission,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      precompute = precompute,
      static = static
    )
    shared_observed <- layer$shared_observed
    shared_log_state <- layer$shared_log_state
    parent_normalizer <- layer$parent_normalizer
    emission_log <- layer$emission_log
    joint_log_state <- shared_log_state
    contribution <- vector("list", length(observed_index))
    for (position in seq_along(observed_index)) {
      child <- observed_index[[position]]
      observed <- child_genotype[child, marker]
      contribution[[position]] <- child_weight[[child]] *
        emission_log[[observed + 1L]]
      joint_log_state <- joint_log_state + contribution[[position]]
    }
    joint_normalizer <- .log_sum_exp_values(joint_log_state)
    loglik <- loglik + joint_normalizer - parent_normalizer
    if (cavity) {
      cavity_loglik <- cavity_loglik +
        .cavity_marker_increment(
          joint_log_state, shared_log_state, joint_normalizer,
          parent_normalizer, contribution, observed_index,
          length(child_ids)
        )
    }
    effective <- effective + as.integer(
      !is.na(shared_observed) || length(observed_index) >= 2L
    )
  }
  .cavity_result(loglik, effective, cavity_loglik, cavity)
}

# Per-marker log emission for the shared-single-parent model, built once per
# marker for each observed dosage rather than once per child.
#
# `offspring_probability` is an optional per-dosage lookup table (taken from
# `.bundle_precompute()$offspring_probability[[marker]]`). When given, it
# reads `[[observed + 1L]]` directly and saves the repeated evaluation in
# `.offspring_obs_prob()`; when not given, compute in place — both paths
# call the same function with the same `transmission` / `emission` /
# `observed`, so the doubles are bitwise identical.
.shared_parent_emit_log <- function(transmission, emission, prior,
                                             background_obs,
                                             ref_sib_contamination, shared_role,
                                             observed_values,
                                             offspring_probability = NULL) {
  lookup <- vector("list", 3L)
  for (observed in unique(observed_values)) {
    index <- observed + 1L
    family_probability <- if (is.null(offspring_probability)) {
      .offspring_obs_prob(
        transmission,
        emission,
        observed
      )
    } else {
      offspring_probability[[index]]
    }
    child_probability <- if (shared_role == "sire") {
      as.numeric(family_probability %*% prior)
    } else {
      as.numeric(crossprod(prior, family_probability))
    }
    lookup[[index]] <- log(
      (1 - ref_sib_contamination) * child_probability +
        ref_sib_contamination * background_obs[[index]]
    )
  }
  lookup
}

.log_sum_exp_values <- function(x) {
  finite <- is.finite(x)
  if (!any(finite)) {
    return(-Inf)
  }
  maximum <- max(x[finite])
  maximum + log(sum(exp(x[finite] - maximum)))
}

.split_partition_count <- function(n_child) {
  if (n_child < 4L) {
    return(0)
  }
  sum(vapply(seq.int(2L, n_child - 2L), function(left_size) {
    choose(n_child - 1L, left_size - 1L)
  }, numeric(1)))
}

.split_partitions <- function(child_ids) {
  n_child <- length(child_ids)
  if (n_child < 4L) {
    return(list())
  }

  partition <- list()
  remaining <- seq.int(2L, n_child)
  for (left_size in seq.int(2L, n_child - 2L)) {
    selected <- utils::combn(
      remaining,
      left_size - 1L,
      simplify = FALSE
    )
    for (choice in selected) {
      left <- c(1L, choice)
      right <- setdiff(seq_len(n_child), left)
      label <- paste0(
        paste(child_ids[left], collapse = "|"),
        " / ",
        paste(child_ids[right], collapse = "|")
      )
      partition[[length(partition) + 1L]] <- list(
        left = left,
        right = right,
        label = label
      )
    }
  }
  partition
}

.relation_validity_spec <- function(
  genotype, child_ids, child_weight, population_af, error_rate,
  ref_sib_mislabel_prior, max_bundle_states) {
  n_child <- length(child_ids)
  n_validity <- if (n_child >= 3L) n_child + 1L else 1L
  partition_count <- .split_partition_count(n_child)
  joint_state_count <- 2 * n_validity + partition_count + 1
  if (!is.finite(joint_state_count) || joint_state_count > max_bundle_states) {
    return(list(
      exceeded = TRUE,
      state_count = joint_state_count,
      partition_count = partition_count,
      child_ids = child_ids,
      child_weight = child_weight
    ))
  }

  spec <- .bundle_state_spec(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    enumerate_states = FALSE
  )
  state <- matrix(
    TRUE,
    nrow = n_validity,
    ncol = n_child,
    dimnames = list(NULL, child_ids)
  )
  state_log_prior <- 0
  if (n_child >= 3L) {
    for (child in seq_len(n_child)) {
      state[child + 1L, child] <- FALSE
    }
    state_log_prior <- c(
      n_child * log1p(-ref_sib_mislabel_prior),
      rep(
        log(ref_sib_mislabel_prior) +
          (n_child - 1L) * log1p(-ref_sib_mislabel_prior),
        n_child
      )
    )
    state_log_prior <- state_log_prior -
      .log_sum_exp_values(state_log_prior)
  }
  spec$state <- state
  spec$state_log_prior <- state_log_prior
  spec$state_count <- joint_state_count
  spec$partition_count <- partition_count
  spec
}

.split_relation_loglik <- function(
  genotype, spec, population_af, error_rate, ref_sib_contamination,
  static = NULL) {
  partition <- .split_partitions(spec$child_ids)
  if (length(partition) == 0L) {
    return(list(
      loglik = -Inf,
      effective = 0L,
      partition_count = 0L,
      best_partition = NA_character_,
      runner_up_partition = NA_character_,
      best_partition_posterior = NA_real_,
      runner_up_partition_posterior = NA_real_,
      search_coverage = NA_real_
    ))
  }

  fit <- lapply(partition, function(candidate) {
    left <- .shared_offspring_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[candidate$left],
      child_weight = spec$child_weight[candidate$left],
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
    right <- .shared_offspring_loglik(
      genotype = genotype,
      child_ids = spec$child_ids[candidate$right],
      child_weight = spec$child_weight[candidate$right],
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      static = static
    )
    list(
      loglik = left$loglik + right$loglik,
      effective = min(left$effective, right$effective)
    )
  })
  score <- vapply(fit, `[[`, numeric(1), "loglik")
  effective <- vapply(fit, `[[`, integer(1), "effective")
  label <- vapply(partition, `[[`, character(1), "label")
  names(score) <- label
  posterior <- .normalize_log_weights(score)
  order <- order(-score, label)
  best <- order[[1L]]
  runner_up <- if (length(order) >= 2L) order[[2L]] else NA_integer_

  list(
    loglik = .log_sum_exp_values(score) - log(length(score)),
    effective = effective[[best]],
    partition_count = length(partition),
    best_partition = label[[best]],
    runner_up_partition = if (is.na(runner_up)) NA_character_ else label[[runner_up]],
    best_partition_posterior = posterior[[best]],
    runner_up_partition_posterior = if (is.na(runner_up)) {
      NA_real_
    } else {
      posterior[[runner_up]]
    },
    search_coverage = 1
  )
}

.bundle_relation_oracle <- function(
  genotype, child_ids, child_weight, population_af, error_rate,
  ref_sib_contamination, ref_sib_mislabel_prior, max_bundle_states,
  static = NULL) {
  spec <- .relation_validity_spec(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states
  )
  if (isTRUE(spec$exceeded)) {
    return(list(
      exceeded = TRUE,
      state_count = spec$state_count,
      partition_count = spec$partition_count,
      explored_mass_lower = 0,
      unexplored_mass_upper = 1,
      winner_certified = FALSE
    ))
  }

  full_sib <- .bundle_candidate_loglik(
    genotype = genotype,
    spec = spec,
    sire_geno = NULL,
    dam_geno = NULL,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    static = static
  )
  half_sib <- .bundle_half_sib_loglik(
    genotype = genotype,
    spec = spec,
    shared_parent_geno = NULL,
    shared_role = "sire",
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    static = static
  )
  split <- .split_relation_loglik(
    genotype = genotype,
    spec = spec,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    static = static
  )
  score <- c(
    full_sib = full_sib$loglik,
    half_sib = half_sib$loglik,
    split = split$loglik,
    unrelated = spec$background_loglik
  )
  active <- is.finite(score)
  log_prior <- rep(-Inf, length(score))
  log_prior[active] <- -log(sum(active))
  posterior <- .normalize_log_weights(score + log_prior)
  order <- .rank_hypotheses(score + log_prior)
  best_index <- order[[1L]]
  runner_up_index <- order[[2L]]
  best_relationship <- names(score)[[best_index]]
  relationship_gap <- score[[best_index]] - score[[runner_up_index]]
  full_sib_gap <- full_sib$loglik - max(score[names(score) != "full_sib"])
  effective <- c(
    full_sib = full_sib$effective,
    half_sib = half_sib$effective,
    split = split$effective,
    unrelated = sum(colSums(!is.na(genotype[child_ids, , drop = FALSE])) > 0L)
  )
  valid_posterior <- switch(best_relationship,
    full_sib = full_sib$valid_posterior,
    half_sib = half_sib$valid_posterior,
    split = rep(1, length(child_ids)),
    unrelated = rep(0, length(child_ids))
  )
  suggested_outlier <- NA_character_
  if (best_relationship %in% c("full_sib", "half_sib") &&
        length(child_ids) >= 3L) {
    outlier_index <- which.min(valid_posterior)
    if (1 - valid_posterior[[outlier_index]] >= 0.5) {
      suggested_outlier <- child_ids[[outlier_index]]
    }
  }

  list(
    exceeded = FALSE,
    score = score,
    posterior = posterior,
    best_relationship = best_relationship,
    relationship_gap = relationship_gap,
    full_sib_gap = full_sib_gap,
    full_sib = full_sib,
    half_sib = half_sib,
    split = split,
    valid_posterior = valid_posterior,
    suggested_outlier = suggested_outlier,
    effective = effective[[best_relationship]],
    state_count = spec$state_count,
    partition_count = spec$partition_count,
    relationship_prior_source = "equal_truth_oracle",
    explored_mass_lower = 1,
    unexplored_mass_upper = 0,
    winner_certified = TRUE
  )
}

.relation_status <- function(best_relationship, n_ref_sib, has_outlier,
                                  informative, decisive) {
  if (!informative) {
    return("INSUFFICIENT_INFORMATION")
  }
  if (!decisive) {
    return("AMBIGUOUS")
  }
  if (best_relationship == "full_sib") {
    if (n_ref_sib == 2L) {
      return("PROVISIONAL_FS")
    }
    if (has_outlier) {
      return("FS_WITH_OUTLIER")
    }
    return("SUPPORTED_FS")
  }
  if (best_relationship == "half_sib") {
    return(if (has_outlier) "HS_WITH_OUTLIER" else "HS_LIKELY")
  }
  if (best_relationship == "split") {
    return("SPLIT_LIKELY")
  }
  "U_LIKELY"
}

.relationship_decision <- function(oracle, n_ref_sib, support_n,
                                        required_support_n,
                                        tau_bundle_bf,
                                        min_relationship_posterior,
                                        min_effective_markers) {
  if (isTRUE(oracle$exceeded)) {
    return(list(
      status = "INSUFFICIENT_INFORMATION",
      relationship_status = "INSUFFICIENT_INFORMATION",
      relationship_warning = FALSE
    ))
  }
  posterior <- oracle$posterior[[oracle$best_relationship]]
  informative <- all(c(
    n_ref_sib >= 2L,
    oracle$effective >= min_effective_markers
  ))
  decisive <- all(c(
    informative,
    posterior >= min_relationship_posterior,
    is.finite(oracle$relationship_gap),
    oracle$relationship_gap >= tau_bundle_bf
  ))
  has_outlier <- .has_id(oracle$suggested_outlier)
  relationship_status <- .relation_status(
    best_relationship = oracle$best_relationship,
    n_ref_sib = n_ref_sib,
    has_outlier = has_outlier,
    informative = informative,
    decisive = decisive
  )
  if (n_ref_sib == 2L) {
    return(list(
      status = "INSUFFICIENT_INFORMATION",
      relationship_status = relationship_status,
      relationship_warning = all(c(
        decisive,
        oracle$best_relationship != "full_sib"
      ))
    ))
  }
  full_sib_supported <- all(c(
    decisive,
    oracle$best_relationship == "full_sib",
    support_n >= required_support_n,
    oracle$full_sib$effective >= min_effective_markers
  ))
  status <- if (full_sib_supported) {
    "SUPPORTED"
  } else if (all(c(decisive, oracle$best_relationship != "full_sib"))) {
    "RELATIONSHIP_CONFLICT"
  } else if (any(c(!informative, support_n < required_support_n))) {
    "INSUFFICIENT_INFORMATION"
  } else {
    "AMBIGUOUS"
  }
  list(
    status = status,
    relationship_status = relationship_status,
    relationship_warning = all(c(
      decisive,
      oracle$best_relationship != "full_sib"
    ))
  )
}

.check_parent_records <- function(genotype, parent_entries, ref_sibs,
                                       ref_sib_check, population_af, error_rate,
                                       parent_error_prior, tau_parent_bf,
                                       tau_bundle_bf, min_parent_posterior,
                                       min_effective_markers,
                                       min_parent_support, max_parent_pairs,
                                       ref_sib_contamination,
                                       ref_sib_mislabel_prior,
                                       max_bundle_states,
                                       mode_aware_support = TRUE,
                                       tau_unsampled_bf = log(10),
                                       candidate_parents = NULL,
                                       n_cores = 1L) {
  family_ids <- names(parent_entries)
  pools <- .parent_search_pools(parent_entries, candidate_parents)
  sire_pool <- pools$sire
  dam_pool <- pools$dam
  control <- list(
    population_af = population_af,
    error_rate = error_rate,
    parent_error_prior = parent_error_prior,
    tau_parent_bf = tau_parent_bf,
    tau_bundle_bf = tau_bundle_bf,
    tau_unsampled_bf = tau_unsampled_bf,
    min_parent_posterior = min_parent_posterior,
    min_effective_markers = min_effective_markers,
    min_parent_support = min_parent_support,
    max_parent_pairs = max_parent_pairs,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    mode_aware_support = mode_aware_support
  )
  # The whole batch shares one family-independent precomputation (built only on
  # first real use, see `.precompute_thunk()`).
  precompute <- .precompute_thunk(
    genotype = genotype,
    population_af = control$population_af,
    error_rate = control$error_rate
  )
  # One task per family. Every task keeps the complete, frozen candidate pools
  # (`sire_pool` / `dam_pool` are built once above and never cut down with the
  # family) and the same `control`; splitting the task axis does not split the
  # context (design 10.5.2b).
  one_family <- function(family_id) {
    .check_parent_family(
      family_id = family_id,
      genotype = genotype,
      parent = parent_entries[[family_id]],
      ref_sibs = ref_sibs,
      ref_sib_check = ref_sib_check,
      sire_pool = sire_pool,
      dam_pool = dam_pool,
      control = control,
      precompute = precompute
    )
  }
  # `precompute` goes into the workers as the unbuilt thunk it is here: a worker
  # builds its own copy the first time it really needs one, which keeps the
  # original trigger condition and the families that return before ever using it
  # (design 10.5.2c, second reading). The duplicate build is what the memory and
  # time records have to account for, not something to eliminate by building it
  # up front.
  out <- if (n_cores > 1L) {
    .parallel_map(family_ids, one_family, n_cores)
  } else {
    lapply(family_ids, one_family)
  }
  .add_parent_sources(
    parent_check = do.call(rbind, out),
    parent_entries = parent_entries
  )
}

.add_parent_sources <- function(parent_check, parent_entries) {
  parent_check$best_alternative_sire_families <- vapply(
    parent_check$best_alternative_sire,
    .parent_role_families,
    character(1),
    parent_entries = parent_entries,
    role = "sire"
  )
  parent_check$best_alternative_dam_families <- vapply(
    parent_check$best_alternative_dam,
    .parent_role_families,
    character(1),
    parent_entries = parent_entries,
    role = "dam"
  )
  parent_check$best_alternative_pair_families <- mapply(
    .parent_pair_families,
    parent_check$best_alternative_sire,
    parent_check$best_alternative_dam,
    MoreArgs = list(parent_entries = parent_entries),
    USE.NAMES = FALSE
  )
  parent_check
}

.parent_role_families <- function(parent_id, parent_entries, role) {
  if (!.has_id(parent_id)) {
    return(NA_character_)
  }
  id_field <- paste0(role, "_id")
  source <- names(parent_entries)[vapply(parent_entries, function(parent) {
    identical(as.character(parent[[id_field]]), as.character(parent_id))
  }, logical(1))]
  if (length(source) == 0L) NA_character_ else paste(sort(source), collapse = "|")
}

.parent_pair_families <- function(sire_id, dam_id, parent_entries) {
  if (!.has_id(sire_id) || !.has_id(dam_id)) {
    return(NA_character_)
  }
  pair_key <- .parent_pair_key(sire_id, dam_id)
  source <- names(parent_entries)[vapply(parent_entries, function(parent) {
    .parent_pair_key(parent$sire_id, parent$dam_id) == pair_key
  }, logical(1))]
  if (length(source) == 0L) NA_character_ else paste(sort(source), collapse = "|")
}

.check_parent_family <- function(family_id, genotype, parent, ref_sibs,
                                      ref_sib_check, sire_pool, dam_pool,
                                      control, precompute = NULL) {
  family_ref_sib_index <- which(ref_sibs$family_id == family_id)
  family_ref_sib_ids <- ref_sibs$individual_id[family_ref_sib_index]
  ref_sib_weight <- ref_sibs$weight[family_ref_sib_index]
  loo_responsibility <- rep(NA_real_, length(family_ref_sib_ids))
  if (!is.null(ref_sib_check) && nrow(ref_sib_check) > 0L) {
    check_index <- match(family_ref_sib_ids, ref_sib_check$individual_id)
    loo_responsibility <- ref_sib_check$responsibility[check_index]
  }
  usable <- is.finite(ref_sib_weight) & ref_sib_weight > .Machine$double.eps
  family_ref_sib_ids <- family_ref_sib_ids[usable]
  ref_sib_weight <- ref_sib_weight[usable]
  loo_responsibility <- loo_responsibility[usable]
  known_parent_n <- .known_parent_count(parent)
  composition <- paste0(known_parent_n, "P+", length(family_ref_sib_index), "O")
  if (known_parent_n == 0L) {
    return(.parent_check_row(
      family_id = family_id,
      parent = parent,
      status = "NOT_APPLICABLE",
      support_n = sum(ref_sib_weight >= 0.5),
      reference_composition = composition
    ))
  }

  marker_count <- vapply(family_ref_sib_ids, function(child_id) {
    .offspring_loglik(
      child_geno = genotype[child_id, ],
      sire_geno = parent$sire_geno,
      dam_geno = parent$dam_geno,
      population_af = control$population_af,
      error_rate = control$error_rate
    )$n_effective
  }, integer(1))
  min_marker_count <- if (length(marker_count) == 0L) 0L else min(marker_count)
  informative <- marker_count >= control$min_effective_markers
  family_ref_sib_ids <- family_ref_sib_ids[informative]
  ref_sib_weight <- ref_sib_weight[informative]
  loo_responsibility <- loo_responsibility[informative]
  effective_ref_sib_n <- length(family_ref_sib_ids)
  if (effective_ref_sib_n == 0L) {
    return(.parent_check_row(
      family_id = family_id,
      parent = parent,
      status = "INSUFFICIENT_INFORMATION",
      support_n = 0L,
      min_marker_count = min_marker_count,
      reference_composition = composition
    ))
  }

  spec <- .bundle_state_spec(
    genotype = genotype,
    child_ids = family_ref_sib_ids,
    child_weight = ref_sib_weight,
    population_af = control$population_af,
    error_rate = control$error_rate,
    ref_sib_mislabel_prior = control$ref_sib_mislabel_prior,
    max_bundle_states = control$max_bundle_states,
    enumerate_states = control$mode_aware_support
  )
  if (isTRUE(spec$exceeded)) {
    return(.parent_check_row(
      family_id = family_id,
      parent = parent,
      status = "INSUFFICIENT_INFORMATION",
      support_n = 0L,
      effective_ref_sib_n = effective_ref_sib_n,
      min_marker_count = min_marker_count,
      reference_composition = composition,
      state_count = spec$state_count,
      state_space_exceeded = TRUE
    ))
  }

  scored <- .score_parent_candidates(
    genotype = genotype,
    parent = parent,
    spec = spec,
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    control = control,
    completion_search = effective_ref_sib_n >= 2L,
    precompute = precompute
  )
  .parent_bundle_row(
    family_id = family_id,
    parent = parent,
    scored = scored,
    spec = spec,
    ref_sib_weight = ref_sib_weight,
    loo_responsibility = loo_responsibility,
    known_parent_n = known_parent_n,
    effective_ref_sib_n = effective_ref_sib_n,
    min_marker_count = min_marker_count,
    reference_composition = composition,
    control = control
  )
}

.score_parent_candidates <- function(genotype, parent, spec, sire_pool,
                                          dam_pool, control,
                                          completion_search = TRUE,
                                          precompute = NULL) {
  candidates <- .parent_candidates(
    parent = parent,
    sire_pool = sire_pool,
    dam_pool = dam_pool,
    max_parent_pairs = control$max_parent_pairs,
    completion_search = completion_search
  )
  parent_index_usage <- .parent_pair_usage(
    candidates$sire_genotypes,
    candidates$dam_genotypes,
    ncol(genotype),
    include_missing = TRUE
  )
  cache <- .bundle_candidate_cache(
    genotype = genotype,
    spec = spec,
    population_af = control$population_af,
    error_rate = control$error_rate,
    ref_sib_contamination = control$ref_sib_contamination,
    precompute = precompute,
    parent_index_usage = parent_index_usage
  )
  state_background <- vapply(seq_len(nrow(spec$state)), function(state_index) {
    sum(spec$weighted_background[!spec$state[state_index, ]])
  }, numeric(1))
  # Each candidate's index depends only on the two parents' genotype vectors:
  # encode once per individual, then combine per candidate. The combination
  # expression here is word for word the one used when
  # `.candidate_from_cache()` is called on its own. The combined result is
  # used only by the current candidate and discarded afterwards; the list
  # keeps references to each individual's encoding, so what stays resident is
  # O(parents × markers), independent of the number of candidate rows.
  n_marker <- dim(cache$contribution)[[1L]]
  sire_codes <- .parent_candidate_codes(
    candidates$table$sire_id, sire_pool, n_marker
  )
  dam_codes <- .parent_candidate_codes(
    candidates$table$dam_id, dam_pool, n_marker
  )
  # Unscreened candidates go in the last row and join the final block together
  # with its candidate-table row.
  n_recorded <- nrow(candidates$table)
  total_candidates <- n_recorded + 1L
  n_state <- nrow(spec$state)
  missing_index <- .parent_index_pair(NULL, NULL, n_marker)
  segments <- .cand_batch_plan(total_candidates, n_marker, n_state)
  # Each block builds only this block's B index vectors: discarded once the
  # batch reduction finishes, so the whole candidate table's indices are not
  # left resident in the scoring frame. Post-processing is still per candidate,
  # in exactly the same order as outside the blocks.
  candidate_results <- unlist(lapply(segments, function(segment) {
    parent_indices <- lapply(segment, function(index) {
      if (index <= n_recorded) {
        sire_codes[[index]] + 4L * (dam_codes[[index]] - 1L)
      } else {
        missing_index
      }
    })
    reduced <- .cand_reduce_batch(
      contribution = cache$contribution,
      effective = cache$effective,
      parents = parent_indices,
      n_state = n_state
    )
    lapply(seq_along(segment), function(position) {
      index <- segment[[position]]
      recorded <- index <= n_recorded
      .candidate_from_cache(
        cache = cache,
        spec = spec,
        sire_geno = if (recorded) candidates$sire_genotypes[[index]] else NULL,
        dam_geno = if (recorded) candidates$dam_genotypes[[index]] else NULL,
        state_background = state_background,
        trusted = TRUE,
        parent_index = parent_indices[[position]],
        support = recorded &&
          candidates$table$candidate_type[[index]] == "recorded",
        reduced = if (is.null(reduced)) {
          NULL
        } else {
          list(
            loglik = reduced$loglik[position, , drop = TRUE],
            effective = reduced$effective[position, , drop = TRUE]
          )
        }
      )
    })
  }), recursive = FALSE)
  candidate_table <- rbind(
    candidates$table,
    data.frame(
      candidate_type = "unsampled",
      sire_id = NA_character_,
      dam_id = NA_character_,
      pair_key = "UNSAMPLED",
      stringsAsFactors = FALSE
    )
  )
  known_parent_n <- .known_parent_count(parent)
  if (known_parent_n == 1L) {
    half_sib <- .parent_hs_candidate(
      genotype = genotype,
      parent = parent,
      spec = spec,
      control = control,
      precompute = precompute
    )
    candidate_results <- c(candidate_results, list(half_sib$result))
    candidate_table <- rbind(candidate_table, half_sib$table)
  }
  if (known_parent_n == 2L) {
    for (missing_role in c("sire", "dam")) {
      half_sib <- .parent_hs_candidate(
        genotype = genotype,
        parent = parent,
        spec = spec,
        control = control,
        shared_role = if (missing_role == "sire") "dam" else "sire",
        candidate_type = paste0("half_sib_missing_", missing_role),
        precompute = precompute
      )
      candidate_results <- c(candidate_results, list(half_sib$result))
      candidate_table <- rbind(candidate_table, half_sib$table)
    }
  }
  list(
    table = candidate_table,
    results = candidate_results,
    truncated = candidates$truncated
  )
}

.parent_hs_candidate <- function(genotype, parent, spec, control,
                                      shared_role = NULL,
                                      candidate_type = "half_sib_missing_parent",
                                      precompute = NULL) {
  if (is.null(shared_role)) {
    shared_role <- if (.entry_has_parent(parent, "sire")) "sire" else "dam"
  }
  result <- .bundle_half_sib_loglik(
    genotype = genotype,
    spec = spec,
    shared_parent_geno = parent[[paste0(shared_role, "_geno")]],
    shared_role = shared_role,
    population_af = control$population_af,
    error_rate = control$error_rate,
    ref_sib_contamination = control$ref_sib_contamination,
    precompute = precompute
  )
  sire_id <- if (shared_role == "sire") parent$sire_id else NA_character_
  dam_id <- if (shared_role == "dam") parent$dam_id else NA_character_
  table <- data.frame(
    candidate_type = candidate_type,
    sire_id = sire_id,
    dam_id = dam_id,
    pair_key = paste0(
      if (candidate_type == "half_sib_missing_parent") {
        "HALF_SIB"
      } else {
        toupper(candidate_type)
      },
      ":",
      .parent_pair_key(sire_id, dam_id)
    ),
    stringsAsFactors = FALSE
  )
  list(result = result, table = table)
}

.parent_bundle_row <- function(family_id, parent, scored, spec,
                                    ref_sib_weight, loo_responsibility,
                                    known_parent_n, effective_ref_sib_n,
                                    min_marker_count,
                                    reference_composition, control) {
  candidate_scores <- vapply(scored$results, `[[`, numeric(1), "loglik")
  recorded_index <- which(scored$table$candidate_type == "recorded")[[1L]]
  alternative_index <- setdiff(seq_len(nrow(scored$table)), recorded_index)
  ranked_scores <- candidate_scores
  ranked_scores[is.na(ranked_scores)] <- -Inf
  alternative_order <- alternative_index[order(
    -ranked_scores[alternative_index],
    scored$table$pair_key[alternative_index]
  )]
  best_index <- alternative_order[[1L]]
  delta <- candidate_scores[[best_index]] - candidate_scores[[recorded_index]]
  log_prior <- rep(
    log(control$parent_error_prior / length(alternative_index)),
    length(candidate_scores)
  )
  log_prior[[recorded_index]] <- log1p(-control$parent_error_prior)
  posterior <- .normalize_log_weights(stats::setNames(
    candidate_scores + log_prior,
    scored$table$pair_key
  ))
  recorded_key <- scored$table$pair_key[[recorded_index]]
  best_key <- scored$table$pair_key[[best_index]]
  recorded_posterior <- posterior[[recorded_key]]
  recorded_result <- scored$results[[recorded_index]]
  valid_posterior <- recorded_result$valid_posterior
  support_n <- sum(
    ref_sib_weight >= 0.5 & valid_posterior >= 0.5,
    na.rm = TRUE
  )
  required_support_n <- .required_parent_support(
    known_parent_n,
    control$min_parent_support,
    control$mode_aware_support
  )
  relationship_index <- which(
    scored$table$candidate_type == "half_sib_missing_parent"
  )
  strongest_relationship <- .max_finite(c(
    spec$background_loglik,
    candidate_scores[relationship_index]
  ))
  bundle_gap <- recorded_result$loglik - strongest_relationship
  unsampled_index <- which(scored$table$candidate_type %in% c(
    "half_sib_missing_sire",
    "half_sib_missing_dam"
  ))
  best_unsampled <- .max_finite(candidate_scores[unsampled_index])
  unsampled_gap <- if (is.na(best_unsampled)) {
    Inf
  } else {
    recorded_result$loglik - best_unsampled
  }
  best_type <- scored$table$candidate_type[[best_index]]
  status <- .parent_bundle_status(
    delta = delta,
    recorded_posterior = recorded_posterior,
    best_type = best_type,
    support_n = support_n,
    required_support_n = required_support_n,
    effective = recorded_result$effective,
    bundle_gap = bundle_gap,
    unsampled_gap = unsampled_gap,
    candidate_truncated = scored$truncated,
    control = control
  )

  data.frame(
    family_id = family_id,
    recorded_sire_id = parent$sire_id,
    recorded_dam_id = parent$dam_id,
    status = status,
    recorded_loglik = candidate_scores[[recorded_index]],
    recorded_posterior = recorded_posterior,
    best_alternative_type = best_type,
    best_alternative_sire = scored$table$sire_id[[best_index]],
    best_alternative_dam = scored$table$dam_id[[best_index]],
    best_alternative_loglik = candidate_scores[[best_index]],
    best_alternative_posterior = posterior[[best_key]],
    delta_loglik = delta,
    support_n = support_n,
    required_support_n = required_support_n,
    effective_ref_sib_n = effective_ref_sib_n,
    min_marker_count = min_marker_count,
    support_weight = sum(ref_sib_weight * valid_posterior),
    loo_support_weight = if (all(is.na(loo_responsibility))) {
      NA_real_
    } else {
      sum(ref_sib_weight * loo_responsibility, na.rm = TRUE)
    },
    bundle_log_bf = recorded_result$bundle_log_bf,
    bundle_gap_log_bf = bundle_gap,
    unsampled_gap_log_bf = unsampled_gap,
    bundle_effective_marker_count = recorded_result$effective,
    reference_composition = reference_composition,
    state_count = recorded_result$state_count,
    state_space_exceeded = recorded_result$state_space_exceeded,
    candidate_count = nrow(scored$table),
    candidate_truncated = scored$truncated,
    possible_parent_error = status == "POSSIBLE_ERROR",
    possible_relationship_mixture = status == "RELATIONSHIP_CONFLICT",
    stringsAsFactors = FALSE
  )
}

.required_parent_support <- function(known_parent_n, minimum,
                                          mode_aware) {
  if (!mode_aware) {
    return(minimum)
  }
  if (known_parent_n == 2L) 1L else max(2L, minimum)
}

.parent_bundle_status <- function(delta, recorded_posterior, best_type,
                                       support_n, required_support_n,
                                       effective, bundle_gap, unsampled_gap,
                                       candidate_truncated, control) {
  strong_alternative <- is.finite(delta) &&
    delta >= control$tau_parent_bf && recorded_posterior < 0.5
  if (strong_alternative) {
    return(.parent_alt_status(best_type))
  }
  insufficient <- support_n < required_support_n ||
    effective < control$min_effective_markers
  supported <- recorded_posterior >= control$min_parent_posterior &&
    is.finite(bundle_gap) && bundle_gap >= control$tau_bundle_bf &&
    unsampled_gap >= control$tau_unsampled_bf
  if (candidate_truncated) {
    return("AMBIGUOUS")
  }
  if (insufficient) {
    return("INSUFFICIENT_INFORMATION")
  }
  if (supported) {
    return("SUPPORTED")
  }
  "AMBIGUOUS"
}

.parent_alt_status <- function(best_type) {
  if (best_type == "half_sib_missing_parent") {
    return("RELATIONSHIP_CONFLICT")
  }
  if (
    best_type %in% c(
      "half_sib_missing_sire",
      "half_sib_missing_dam",
      "unsampled"
    )
  ) {
    return("CONTRADICTED")
  }
  "POSSIBLE_ERROR"
}

.max_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else max(x)
}

.parent_check_row <- function(family_id, parent, status, support_n,
                                   effective_ref_sib_n = 0L,
                                   min_marker_count = 0L,
                                   reference_composition = NA_character_,
                                   state_count = 0,
                                   state_space_exceeded = FALSE) {
  data.frame(
    family_id = family_id,
    recorded_sire_id = parent$sire_id,
    recorded_dam_id = parent$dam_id,
    status = status,
    recorded_loglik = NA_real_,
    recorded_posterior = NA_real_,
    best_alternative_type = NA_character_,
    best_alternative_sire = NA_character_,
    best_alternative_dam = NA_character_,
    best_alternative_loglik = NA_real_,
    best_alternative_posterior = NA_real_,
    delta_loglik = NA_real_,
    support_n = support_n,
    required_support_n = NA_integer_,
    effective_ref_sib_n = effective_ref_sib_n,
    min_marker_count = min_marker_count,
    support_weight = NA_real_,
    loo_support_weight = NA_real_,
    bundle_log_bf = NA_real_,
    bundle_gap_log_bf = NA_real_,
    unsampled_gap_log_bf = NA_real_,
    bundle_effective_marker_count = 0L,
    reference_composition = reference_composition,
    state_count = state_count,
    state_space_exceeded = state_space_exceeded,
    candidate_count = 0L,
    candidate_truncated = FALSE,
    possible_parent_error = FALSE,
    possible_relationship_mixture = FALSE,
    stringsAsFactors = FALSE
  )
}

.add_parent_loo_support <- function(parent_check, ref_sibs,
                                         ref_sib_check) {
  parent_check$loo_support_weight <- vapply(
    parent_check$family_id,
    function(family_id) {
      ref_sib_index <- which(ref_sibs$family_id == family_id)
      if (length(ref_sib_index) == 0L) {
        return(NA_real_)
      }
      check_index <- match(
        ref_sibs$individual_id[ref_sib_index],
        ref_sib_check$individual_id
      )
      converged <- ref_sib_check$loo_converged[check_index]
      responsibility <- ref_sib_check$responsibility[check_index]
      usable <- !is.na(converged) & converged & is.finite(responsibility)
      if (!any(usable)) {
        return(NA_real_)
      }
      sum(ref_sibs$weight[ref_sib_index][usable] * responsibility[usable])
    },
    numeric(1)
  )
  parent_check
}

.check_sibling_bundles <- function(genotype, parent_entries, ref_sibs,
                                        family_ids,
                                        population_af, error_rate,
                                        ref_sib_contamination,
                                        ref_sib_mislabel_prior,
                                        tau_bundle_bf,
                                        min_parent_posterior,
                                        min_effective_markers,
                                        min_ref_sib_peers,
                                        max_bundle_states,
                                        n_cores = 1L) {
  # The worker closure receives an explicit environment below so that promise
  # serialization cannot retain this call's frame or the public reference check's frame.
  # The whole batch shares one family-independent per-marker static layer (H4).
  # What is returned is the accessor; a marker is constructed only the first
  # time it is actually read. Families that return early and all-missing
  # markers trigger nothing. On the parallel branch each worker receives the
  # same unconstructed function and builds its own copy, the same convention as
  # `precompute` in `.check_parent_records()`.
  # Only the marker count and marker names are handed to the static layer: the
  # accessor retains its own construction environment, and the `one_family`
  # closure already carries `genotype`, so dispatching both would send a whole
  # extra matrix.
  sibling_static <- .sibling_static_thunk(
    n_marker = ncol(genotype),
    marker_id = colnames(genotype),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
  # One task per family: the body reads frozen inputs only and writes nothing
  # another family reads, so splitting by family needs no cross-family reduction
  # (design 10.5.2b, and the "one row of a shared read-only context" rule in
  # 10.5.4). The serial branch is the path this function has always run.
  one_family <- function(family_id) {
    family_ref_sib_index <- which(ref_sibs$family_id == family_id)
    family_ref_sib_ids <- ref_sibs$individual_id[family_ref_sib_index]
    ref_sib_weight <- ref_sibs$weight[family_ref_sib_index]
    informative_n <- if (length(family_ref_sib_ids) == 0L) {
      integer(0)
    } else {
      rowSums(!is.na(genotype[family_ref_sib_ids, , drop = FALSE]))
    }
    usable <- informative_n >= min_effective_markers &
      is.finite(ref_sib_weight) & ref_sib_weight > .Machine$double.eps
    family_ref_sib_ids <- family_ref_sib_ids[usable]
    ref_sib_weight <- ref_sib_weight[usable]
    known_parent_n <- .known_parent_count(parent_entries[[family_id]])
    reference_composition <- paste0(
      known_parent_n,
      "P+",
      length(family_ref_sib_index),
      "O"
    )
    required_support_n <- min_ref_sib_peers + 1L

    if (length(family_ref_sib_ids) == 0L) {
      return(.sibling_bundle_row(
        family_id = family_id,
        reference_composition = reference_composition,
        n_recorded_parents = known_parent_n,
        n_recorded_ref_sibs = length(family_ref_sib_index),
        status = "INSUFFICIENT_INFORMATION",
        required_support_n = required_support_n
      ))
    }

    oracle <- .bundle_relation_oracle(
      genotype = genotype,
      child_ids = family_ref_sib_ids,
      child_weight = ref_sib_weight,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_bundle_states = max_bundle_states,
      static = sibling_static
    )
    if (isTRUE(oracle$exceeded)) {
      return(.sibling_bundle_row(
        family_id = family_id,
        reference_composition = reference_composition,
        n_recorded_parents = known_parent_n,
        n_recorded_ref_sibs = length(family_ref_sib_index),
        status = "INSUFFICIENT_INFORMATION",
        required_support_n = required_support_n,
        state_count = oracle$state_count,
        state_space_exceeded = TRUE,
        split_partition_count = oracle$partition_count,
        split_search_coverage = 0,
        explored_mass_lower = oracle$explored_mass_lower,
        unexplored_mass_upper = oracle$unexplored_mass_upper,
        winner_certified = oracle$winner_certified
      ))
    }

    support_n <- sum(
      ref_sib_weight >= 0.5 & oracle$full_sib$valid_posterior >= 0.5,
      na.rm = TRUE
    )
    decision <- .relationship_decision(
      oracle = oracle,
      n_ref_sib = length(family_ref_sib_ids),
      support_n = support_n,
      required_support_n = required_support_n,
      tau_bundle_bf = tau_bundle_bf,
      min_relationship_posterior = min_parent_posterior,
      min_effective_markers = min_effective_markers
    )

    data.frame(
      family_id = family_id,
      reference_composition = reference_composition,
      n_recorded_parents = known_parent_n,
      n_recorded_ref_sibs = length(family_ref_sib_index),
      status = decision$status,
      relationship_status = decision$relationship_status,
      pairwise_relationship_warning = decision$relationship_warning,
      full_sib_loglik = oracle$full_sib$loglik,
      full_sib_posterior = oracle$posterior[["full_sib"]],
      best_relationship = oracle$best_relationship,
      half_sib_loglik = oracle$half_sib$loglik,
      split_loglik = oracle$split$loglik,
      split_posterior = oracle$posterior[["split"]],
      unrelated_loglik = oracle$score[["unrelated"]],
      gap_log_bf = oracle$full_sib_gap,
      relationship_gap_log_bf = oracle$relationship_gap,
      effective_marker_count = oracle$full_sib$effective,
      support_n = support_n,
      required_support_n = required_support_n,
      support_weight = sum(ref_sib_weight * oracle$full_sib$valid_posterior),
      suggested_outlier = oracle$suggested_outlier,
      validity_posterior_min = min(oracle$valid_posterior),
      best_split = oracle$split$best_partition,
      runner_up_split = oracle$split$runner_up_partition,
      best_split_posterior = oracle$split$best_partition_posterior,
      runner_up_split_posterior = oracle$split$runner_up_partition_posterior,
      split_partition_count = oracle$split$partition_count,
      split_search_coverage = oracle$split$search_coverage,
      relationship_prior_source = oracle$relationship_prior_source,
      state_count = oracle$state_count,
      state_space_exceeded = oracle$exceeded,
      explored_mass_lower = oracle$explored_mass_lower,
      unexplored_mass_upper = oracle$unexplored_mass_upper,
      winner_certified = oracle$winner_certified,
      stringsAsFactors = FALSE
    )
  }
  one_family <- utils::removeSource(one_family)
  environment(one_family) <- list2env(
    list(
      genotype = genotype,
      parent_entries = parent_entries,
      ref_sibs = ref_sibs,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      tau_bundle_bf = tau_bundle_bf,
      min_parent_posterior = min_parent_posterior,
      min_effective_markers = min_effective_markers,
      min_ref_sib_peers = min_ref_sib_peers,
      max_bundle_states = max_bundle_states,
      sibling_static = sibling_static
    ),
    parent = .pkg_ns()
  )
  out <- if (n_cores > 1L) {
    .parallel_map(family_ids, one_family, n_cores)
  } else {
    lapply(family_ids, one_family)
  }
  do.call(rbind, out)
}

.sibling_bundle_row <- function(family_id, reference_composition,
                                     n_recorded_parents,
                                     n_recorded_ref_sibs, status,
                                     required_support_n,
                                     state_count = 0,
                                     state_space_exceeded = FALSE,
                                     split_partition_count = 0L,
                                     split_search_coverage = NA_real_,
                                     explored_mass_lower = NA_real_,
                                     unexplored_mass_upper = NA_real_,
                                     winner_certified = FALSE) {
  data.frame(
    family_id = family_id,
    reference_composition = reference_composition,
    n_recorded_parents = n_recorded_parents,
    n_recorded_ref_sibs = n_recorded_ref_sibs,
    status = status,
    relationship_status = "INSUFFICIENT_INFORMATION",
    pairwise_relationship_warning = FALSE,
    full_sib_loglik = NA_real_,
    full_sib_posterior = NA_real_,
    best_relationship = NA_character_,
    half_sib_loglik = NA_real_,
    split_loglik = NA_real_,
    split_posterior = NA_real_,
    unrelated_loglik = NA_real_,
    gap_log_bf = NA_real_,
    relationship_gap_log_bf = NA_real_,
    effective_marker_count = 0L,
    support_n = 0L,
    required_support_n = required_support_n,
    support_weight = NA_real_,
    suggested_outlier = NA_character_,
    validity_posterior_min = NA_real_,
    best_split = NA_character_,
    runner_up_split = NA_character_,
    best_split_posterior = NA_real_,
    runner_up_split_posterior = NA_real_,
    split_partition_count = split_partition_count,
    split_search_coverage = split_search_coverage,
    relationship_prior_source = "equal_truth_oracle",
    state_count = state_count,
    state_space_exceeded = state_space_exceeded,
    explored_mass_lower = explored_mass_lower,
    unexplored_mass_upper = unexplored_mass_upper,
    winner_certified = winner_certified,
    stringsAsFactors = FALSE
  )
}

.bundle_branch_decision <- function(parent_status, sibling_status,
                                         n_recorded_parents) {
  if (n_recorded_parents == 0L) {
    return(list(
      status = sibling_status,
      validation_source = if (sibling_status == "SUPPORTED") {
        "sibling_bundle"
      } else {
        "none"
      },
      selected_branch = "ref_sib_relationship"
    ))
  }
  if (parent_status == "SUPPORTED") {
    return(list(
      status = "SUPPORTED",
      validation_source = "parent_bundle",
      selected_branch = "parent_configuration"
    ))
  }
  if (sibling_status == "SUPPORTED") {
    return(list(
      status = "SUPPORTED",
      validation_source = "sibling_bundle",
      selected_branch = "sibling_fallback"
    ))
  }
  if (
    parent_status %in% c(
      "POSSIBLE_ERROR",
      "RELATIONSHIP_CONFLICT",
      "CONTRADICTED"
    )
  ) {
    return(list(
      status = parent_status,
      validation_source = "none",
      selected_branch = "parent_conflict"
    ))
  }
  if (sibling_status == "RELATIONSHIP_CONFLICT") {
    return(list(
      status = "RELATIONSHIP_CONFLICT",
      validation_source = "none",
      selected_branch = "relationship_conflict"
    ))
  }
  if ("AMBIGUOUS" %in% c(parent_status, sibling_status)) {
    return(list(
      status = "AMBIGUOUS",
      validation_source = "none",
      selected_branch = "ambiguous"
    ))
  }
  list(
    status = "INSUFFICIENT_INFORMATION",
    validation_source = "none",
    selected_branch = "insufficient_information"
  )
}

.compose_bundle_check <- function(parent_check, sibling_check,
                                       family_ids) {
  parent_index <- match(family_ids, parent_check$family_id)
  sibling_index <- match(family_ids, sibling_check$family_id)
  parent_status <- parent_check$status[parent_index]
  sibling_status <- sibling_check$status[sibling_index]
  decision <- lapply(seq_along(family_ids), function(index) {
    .bundle_branch_decision(
      parent_status = parent_status[[index]],
      sibling_status = sibling_status[[index]],
      n_recorded_parents = sibling_check$n_recorded_parents[[
        sibling_index[[index]]
      ]]
    )
  })
  status <- vapply(decision, `[[`, character(1), "status")
  validation_source <- vapply(
    decision,
    `[[`,
    character(1),
    "validation_source"
  )
  selected_branch <- vapply(decision, `[[`, character(1), "selected_branch")
  parent_state_exceeded <- parent_check$state_space_exceeded[parent_index]
  sibling_state_exceeded <- sibling_check$state_space_exceeded[sibling_index]
  state_space_exceeded <- parent_state_exceeded | sibling_state_exceeded

  data.frame(
    family_id = family_ids,
    reference_composition = sibling_check$reference_composition[sibling_index],
    n_recorded_ref_sibs = sibling_check$n_recorded_ref_sibs[sibling_index],
    bundle_model = ifelse(
      sibling_check$n_recorded_parents[sibling_index] == 0L,
      "ref_sib_relationship",
      "parent_primary_with_sibling_fallback"
    ),
    status = status,
    validation_source = validation_source,
    selected_bundle_branch = selected_branch,
    parent_status = parent_status,
    parent_posterior = parent_check$recorded_posterior[parent_index],
    parent_bundle_log_bf = parent_check$bundle_log_bf[parent_index],
    parent_bundle_gap_log_bf = parent_check$bundle_gap_log_bf[parent_index],
    parent_effective_marker_count =
      parent_check$bundle_effective_marker_count[parent_index],
    sibling_status = sibling_status,
    sibling_posterior = sibling_check$full_sib_posterior[sibling_index],
    sibling_bundle_gap_log_bf = sibling_check$gap_log_bf[sibling_index],
    sibling_effective_marker_count =
      sibling_check$effective_marker_count[sibling_index],
    sibling_best_relationship =
      sibling_check$best_relationship[sibling_index],
    relationship_status = sibling_check$relationship_status[sibling_index],
    pairwise_relationship_warning =
      sibling_check$pairwise_relationship_warning[sibling_index],
    relationship_gap_log_bf =
      sibling_check$relationship_gap_log_bf[sibling_index],
    split_posterior = sibling_check$split_posterior[sibling_index],
    best_split = sibling_check$best_split[sibling_index],
    runner_up_split = sibling_check$runner_up_split[sibling_index],
    best_split_posterior =
      sibling_check$best_split_posterior[sibling_index],
    runner_up_split_posterior =
      sibling_check$runner_up_split_posterior[sibling_index],
    split_partition_count =
      sibling_check$split_partition_count[sibling_index],
    split_search_coverage =
      sibling_check$split_search_coverage[sibling_index],
    suggested_outlier = sibling_check$suggested_outlier[sibling_index],
    relationship_prior_source =
      sibling_check$relationship_prior_source[sibling_index],
    explored_mass_lower = sibling_check$explored_mass_lower[sibling_index],
    unexplored_mass_upper = sibling_check$unexplored_mass_upper[sibling_index],
    winner_certified = sibling_check$winner_certified[sibling_index],
    state_space_exceeded = state_space_exceeded,
    stringsAsFactors = FALSE
  )
}

.role_parent_pool <- function(parent_entries, role = c("sire", "dam")) {
  role <- match.arg(role)
  id_field <- paste0(role, "_id")
  geno_field <- paste0(role, "_geno")
  pool <- list()
  for (parent in parent_entries) {
    parent_id <- parent[[id_field]]
    parent_geno <- parent[[geno_field]]
    if (.has_id(parent_id) && .has_genetic_evidence(parent_geno)) { # nolint: object_usage_linter.
      pool[[parent_id]] <- parent_geno
    }
  }
  pool[sort(names(pool))]
}

.extend_role_pool <- function(pool, candidate_parents, role, other_pool) {
  candidate_ids <- candidate_parents$parent_id[
    candidate_parents$role == toupper(role)
  ]
  if (length(candidate_ids) == 0L) {
    return(pool)
  }
  role_conflict <- intersect(candidate_ids, names(other_pool))
  if (length(role_conflict) > 0L) {
    cli::cli_abort(c(
      "`candidate_parents` roles conflict with registered parent records.",
      "x" = "{.val {role_conflict}} appear{?s/} as {.val {toupper(role)}} in the catalog",
      "x" = "but under the other role in the registered records."
    ))
  }
  candidate_geno <- attr(candidate_parents, "geno")
  for (parent_id in candidate_ids) {
    geno <- candidate_geno[parent_id, , drop = TRUE]
    if (!.has_genetic_evidence(geno)) { # nolint: object_usage_linter.
      next
    }
    existing <- pool[[parent_id]]
    if (
      !is.null(existing) &&
        !identical(as.numeric(existing), as.numeric(geno))
    ) {
      cli::cli_abort(c(
        "`candidate_parents` genotype for {.val {parent_id}} conflicts with the registered parent record."
      ))
    }
    pool[[parent_id]] <- geno
  }
  pool[sort(names(pool))]
}

# The typed sire x dam grid: every role-compatible pair with same-ID rows
# dropped. Both the recorded-family builder and the zero-parent search start
# from this table, so the guard's counter and the two builders agree by
# construction on what a typed pair is. The recorded-family builder collapses
# a pair that appears in both orientations later, by pair key; the zero-parent
# grid keeps both orientations, which is why its demand counts them.
.typed_pair_grid <- function(sire_ids, dam_ids) {
  grid <- expand.grid(
    sire_id = sire_ids,
    dam_id = dam_ids,
    stringsAsFactors = FALSE
  )
  grid[
    is.na(grid$sire_id) | is.na(grid$dam_id) | grid$sire_id != grid$dam_id, ,
    drop = FALSE
  ]
}

# Rows of `.typed_pair_grid()` without expanding it. This is the one
# quantity the guard cannot read off a built table: the zero-parent grid is
# what can exceed `max_parent_pairs` by orders of magnitude. The count is the
# rectangle less the same-ID rows, read by string equality the way the grid's
# own filter reads them; it says nothing about which rows a pair key merges,
# because this grid keeps both orientations. The package tests compare this
# count with the expanded grid across the shapes.
.typed_pair_rows <- function(sire_ids, dam_ids) {
  if (length(sire_ids) == 0L || length(dam_ids) == 0L) {
    return(0)
  }
  shared <- if (anyNA(sire_ids) || anyNA(dam_ids)) {
    0L
  } else {
    length(intersect(sire_ids, dam_ids))
  }
  as.double(length(sire_ids)) * as.double(length(dam_ids)) - shared
}

# Which rows a family compares, decided once for both the builder and the
# guard's counter. The builder materialises `sources`; the counter reads the
# same sources. Neither re-derives which pool feeds which role, whether the
# completion rows apply, or which same-ID row `setdiff()` removed.
#
# Each source is a rectangle of (sire_id, dam_id) rows before the shared
# filters. `excluded_same_id` records a same-ID row the source itself drops:
# completion rows exclude the recorded ID from the opposite pool, and the
# pair message reports that exclusion.
.parent_candidate_plan <- function(parent, sire_pool, dam_pool,
                                        completion_search = TRUE) {
  recorded_has_sire <- .entry_has_parent(parent, "sire")
  recorded_has_dam <- .entry_has_parent(parent, "dam")
  completion <- isTRUE(completion_search) &&
    xor(recorded_has_sire, recorded_has_dam)
  sources <- list(list(
    kind = "alternative",
    sire_ids = if (recorded_has_sire) names(sire_pool) else NA_character_,
    dam_ids = if (recorded_has_dam) names(dam_pool) else NA_character_,
    excluded_same_id = 0L
  ))
  if (completion) {
    sources[[length(sources) + 1L]] <- if (recorded_has_dam) {
      list(
        kind = "completion",
        sire_ids = setdiff(names(sire_pool), parent$dam_id),
        dam_ids = parent$dam_id,
        excluded_same_id = as.integer(
          .has_id(parent$dam_id) &&
            as.character(parent$dam_id) %in% names(sire_pool)
        )
      )
    } else {
      list(
        kind = "completion",
        sire_ids = parent$sire_id,
        dam_ids = setdiff(names(dam_pool), parent$sire_id),
        excluded_same_id = as.integer(
          .has_id(parent$sire_id) &&
            as.character(parent$sire_id) %in% names(dam_pool)
        )
      )
    }
  }
  list(
    sources = sources,
    recorded_sire_id = parent$sire_id,
    recorded_dam_id = parent$dam_id,
    recorded_key = .parent_pair_key(parent$sire_id, parent$dam_id),
    recorded_side = if (recorded_has_sire) {
      "sire"
    } else if (recorded_has_dam) {
      "dam"
    } else {
      NA_character_
    },
    completion = completion
  )
}

# Materialise the rows a plan describes: every source expanded, same-ID rows
# dropped, the recorded row prepended, and repeated pair keys collapsed. This
# is the only place that builds the table; the guard's counter walks the same
# plan instead of repeating these rules.
.build_parent_candidates <- function(plan) {
  pieces <- lapply(plan$sources, function(source) {
    piece <- .typed_pair_grid(source$sire_ids, source$dam_ids)
    piece$completion <- rep(
      identical(source$kind, "completion"), nrow(piece)
    )
    piece
  })
  grid <- do.call(rbind, pieces)
  grid$pair_key <- if (nrow(grid) == 0L) {
    character(0)
  } else {
    mapply(.parent_pair_key, grid$sire_id, grid$dam_id, USE.NAMES = FALSE)
  }
  recorded_row <- data.frame(
    sire_id = plan$recorded_sire_id,
    dam_id = plan$recorded_dam_id,
    completion = FALSE,
    pair_key = plan$recorded_key,
    stringsAsFactors = FALSE
  )
  grid <- rbind(
    recorded_row,
    grid[grid$pair_key != plan$recorded_key, , drop = FALSE]
  )
  grid[!duplicated(grid$pair_key), , drop = FALSE]
}

.parent_candidates <- function(parent, sire_pool, dam_pool,
                                    max_parent_pairs,
                                    completion_search = TRUE) {
  plan <- .parent_candidate_plan(
    parent, sire_pool, dam_pool, completion_search
  )
  grid <- .build_parent_candidates(plan)
  truncated <- nrow(grid) > max_parent_pairs
  if (truncated) {
    grid <- grid[seq_len(max_parent_pairs), , drop = FALSE]
  }
  grid$candidate_type <- c("recorded", rep("alternative", nrow(grid) - 1L))
  grid$candidate_type[grid$completion] <- "completion"
  grid <- grid[, c("candidate_type", "sire_id", "dam_id", "pair_key"), drop = FALSE]

  sire_genotypes <- lapply(grid$sire_id, function(parent_id) {
    if (.has_id(parent_id)) sire_pool[[parent_id]] else NULL
  })
  dam_genotypes <- lapply(grid$dam_id, function(parent_id) {
    if (.has_id(parent_id)) dam_pool[[parent_id]] else NULL
  })
  list(
    table = grid,
    sire_genotypes = sire_genotypes,
    dam_genotypes = dam_genotypes,
    truncated = truncated
  )
}

.parent_search_pools <- function(parent_entries, candidate_parents = NULL) {
  sire_pool <- .role_parent_pool(parent_entries, "sire")
  dam_pool <- .role_parent_pool(parent_entries, "dam")
  if (!is.null(candidate_parents)) {
    sire_pool <- .extend_role_pool(
      sire_pool, candidate_parents, "sire", dam_pool
    )
    dam_pool <- .extend_role_pool(
      dam_pool, candidate_parents, "dam", sire_pool
    )
  }
  list(sire = sire_pool, dam = dam_pool)
}

# A zero-parent family is searched only when it has at least two usable
# observed reference siblings and at least one role pool to search -- the same gate
# `.search_0p_family()` applies. A candidate catalog extends the pools; it
# is not required, because the registered records supply them too.
.zero_p_family_searched <- function(family_id, ref_sib_table, genotype,
                                     sire_n, dam_n) {
  if ((sire_n + dam_n) == 0L || is.null(ref_sib_table)) {
    return(FALSE)
  }
  index <- which(ref_sib_table$family_id == family_id)
  if (length(index) == 0L) {
    return(FALSE)
  }
  weight <- ref_sib_table$weight[index]
  usable <- is.finite(weight) & weight > .Machine$double.eps
  child_ids <- ref_sib_table$individual_id[index][usable]
  if (length(child_ids) < 2L) {
    return(FALSE)
  }
  observed <- if (is.null(genotype)) {
    rep(TRUE, length(child_ids))
  } else {
    vapply(child_ids, function(child_id) {
      any(!is.na(genotype[child_id, ]))
    }, logical(1))
  }
  sum(observed) >= 2L
}

# The marker floor an internally built ref_check applies when the guard is called
# without one. Read from the reference check's own formals so the two cannot drift, the
# same way `.internal_pair_limit()` reads the pair limit.
.check_marker_floor <- function() {
  eval(
    formals(sibswift_check_references)$min_effective_markers,
    envir = environment(sibswift_check_references)
  )
}

# Effective reference siblings of one family, counted the way `.check_parent_family()`
# counts them before it opens the completion search: a finite positive weight,
# and at least `min_effective_markers` markers observed in both the reference sibling and
# the recorded parent. `.offspring_loglik()` counts a marker when the
# child is observed and at least one recorded parent is observed; a one-parent
# family has one recorded side, so the count is the overlap of the two observed
# vectors. A `NULL` genotype row counts no markers, which matches a floor of
# zero still treating every usable reference sibling as effective. The reference check's early
# return at zero effective reference siblings builds no grid at all; this count keeps the
# recorded-side rows instead, which is never smaller and is already the
# direction the guard takes elsewhere.
.effective_ref_sib_count <- function(family_id, parent, ref_sib_table,
                                         genotype, min_effective_markers) {
  index <- which(ref_sib_table$family_id == family_id)
  if (length(index) == 0L) {
    return(0L)
  }
  weight <- ref_sib_table$weight[index]
  usable <- is.finite(weight) & weight > .Machine$double.eps
  child_ids <- ref_sib_table$individual_id[index][usable]
  if (length(child_ids) == 0L) {
    return(0L)
  }
  parent_geno <- if (.entry_has_parent(parent, "sire")) {
    parent$sire_geno
  } else {
    parent$dam_geno
  }
  observed <- if (is.null(parent_geno)) {
    rep(FALSE, ncol(genotype))
  } else {
    !is.na(parent_geno)
  }
  marker_count <- vapply(child_ids, function(child_id) {
    sum(!is.na(genotype[child_id, ]) & observed)
  }, integer(1))
  sum(marker_count >= min_effective_markers)
}

# How many rows one plan source contributes, without expanding anything. The
# plan already decided the shape:
#   * "grid": both roles carry real ids, so the builder expands the typed
#     rectangle and drops same-ID rows;
#   * "line": one role is the missing-ID sentinel, so every row carries an NA
#     on that side. The same-ID filter never fires;
#   * "empty": a role has no ids at all.
#
# `expanded` is the rectangle the builder creates before the same-ID filter.
# It contains every row the source can contribute, so it is a safe upper
# bound; nothing here predicts which rows the pair key will merge. A source's
# `excluded_same_id` is not part of `expanded`: `setdiff()` removed that row
# before the rectangle existed.
.parent_source_footprint <- function(source) {
  sire <- source$sire_ids
  dam <- source$dam_ids
  if (length(sire) == 0L || length(dam) == 0L) {
    return(list(kind = "empty", expanded = 0, same_id = 0L))
  }
  sire_missing <- anyNA(sire)
  dam_missing <- anyNA(dam)
  if (sire_missing || dam_missing) {
    # `.parent_candidate_plan()` writes the sentinel as the unrecorded
    # role, never a mix of NA and ids. A mix would let the same-ID filter fire
    # on the real part, which this count does not model.
    mixed <- (sire_missing && !all(is.na(sire))) ||
      (dam_missing && !all(is.na(dam)))
    if (mixed) {
      stop("internal error: a candidate source mixes the missing-ID sentinel with ids")
    }
    return(list(
      kind = "line",
      expanded = as.double(length(sire)) * as.double(length(dam)),
      same_id = 0L,
      missing_role = if (sire_missing) "sire" else "dam",
      ids = if (sire_missing) dam else sire
    ))
  }
  list(
    kind = "grid",
    expanded = as.double(length(sire)) * as.double(length(dam)),
    same_id = as.integer(length(intersect(sire, dam))),
    sire_ids = sire,
    dam_ids = dam
  )
}

# Pair keys are built from the two id strings: the sorted ids are joined with
# ":", and a missing id becomes "?". The encoding is not one-to-one, and no
# arithmetic over the id sets can say which rows it merges:
#   * an id may contain ":" (`A x B:C` and `A:B x C` both key to `A:B:C`), and
#     the empty string and "?" both read as missing;
#   * `.parent_pair_key()` sorts the two ids in the process locale, so two
#     distinct ids that compare equal there (a precomposed and a decomposed
#     form of the same letter under `en_US.UTF-8`, for example) keep their
#     input order and key the two orientations differently;
#   * `sort()` is documented as stable only for named vectors, and sorting a
#     whole vector can reorder tied elements, so even `sort(x)` equal to both
#     `x` and `sort(rev(x))` does not establish that each pair's two
#     orientations key alike. A sorted nine-id set can pass such a check and
#     still key one reversed pair apart.
# The counter therefore has one mechanism: key every row the builder would
# materialise with the builder's own `.parent_pair_key()`, dedupe, and
# count. Identity has one definition and the count has one route.
#
# Keys of concrete rows, with same-ID rows dropped the way the typed grid
# drops them.
.row_keys <- function(sire_id, dam_id) {
  keep <- is.na(sire_id) | is.na(dam_id) | sire_id != dam_id
  if (!any(keep)) {
    return(character(0))
  }
  mapply(
    .parent_pair_key, sire_id[keep], dam_id[keep],
    USE.NAMES = FALSE
  )
}

# Pair-key work while counting. The guard only needs to know whether a
# family's table reaches the limit, so enumeration walks a rectangle in chunks
# and stops once the accumulated keys pass the budget. A rectangle can be far
# larger than the budget -- a roster of ten thousand sires and ten thousand
# dams is a hundred million rows -- so the index vectors are built per chunk
# and never materialised whole.
.pair_key_chunk <- 65536L
.pair_key_slack <- 50000

# Walk `sire_ids x dam_ids` chunk by chunk, adding each chunk's keys to
# `state$keys` and clearing `state$complete` once the budget is passed. The
# row-to-pair mapping is arithmetic, so no `rep()` of the pools is ever made.
.walk_pair_rectangle <- function(sire_ids, dam_ids, state, key_budget,
                                      chunk = .pair_key_chunk) {
  n_dam <- length(dam_ids)
  total <- as.double(length(sire_ids)) * as.double(n_dam)
  start <- 1
  while (start <= total) {
    stop_at <- min(start + chunk - 1, total)
    index <- start:stop_at
    sire_pick <- (index - 1) %/% n_dam + 1
    dam_pick <- (index - 1) %% n_dam + 1
    state$keys <- unique(c(state$keys, .row_keys(
      sire_ids[sire_pick], dam_ids[dam_pick]
    )))
    if (length(state$keys) > key_budget) {
      state$complete <- FALSE
      return(invisible(FALSE))
    }
    start <- stop_at + 1
  }
  invisible(TRUE)
}

# Keys of every row a footprint contributes. A grid contributes its whole
# `sire_ids x dam_ids` rectangle and a line its `NA x ids` or `ids x NA`
# rectangle; each rectangle is walked in chunks, so no pool is expanded whole.
.source_keys <- function(footprint, state, key_budget = Inf) {
  if (identical(footprint$kind, "empty")) {
    return(invisible(NULL))
  }
  if (identical(footprint$kind, "line")) {
    ids <- footprint$ids
    missing <- NA_character_
    if (identical(footprint$missing_role, "sire")) {
      .walk_pair_rectangle(missing, ids, state, key_budget)
    } else {
      .walk_pair_rectangle(ids, missing, state, key_budget)
    }
    return(invisible(NULL))
  }
  .walk_pair_rectangle(
    footprint$sire_ids, footprint$dam_ids, state, key_budget
  )
  invisible(NULL)
}

# The row set `.build_parent_candidates()` would create from a plan,
# before the recorded row is prepended: distinct pair keys over every source
# row, same-ID rows dropped the way the typed grid drops them. Every row is
# keyed with the builder's own key function; nothing is counted
# arithmetically, so a key collision or a locale-dependent sort tie is read
# exactly as the builder meets it.
#
# `upper` bounds the table without computing a key: every source row once,
# plus the recorded row. No membership test subtracts the recorded row, in
# either orientation: whether the builder folds that row into the source rows
# is decided by the pair key alone, and the reverse orientation need not share
# a key (the locale may tie two distinct ids). Deduplication can only make the
# table smaller, so the raw row count is a safe bound; same-ID rows are inside
# `expanded` too, which only raises it.
#
# `key_budget` bounds the enumeration. Reaching it means the family has
# already exceeded the limit the budget was sized for, so `exact` becomes
# FALSE and `distinct` is a lower bound rather than the count. `admit` is the
# opposite shortcut: a plan whose upper bound is at most `admit` cannot exceed
# it, so no key is computed and `bounded` is TRUE. `skip_above` drops a family
# whose upper bound cannot raise its shape's count already measured; it is
# skipped without keys and carries no count. Both shortcuts read the same
# bound, so both are safe for the same reason.
.parent_candidate_rowset <- function(plan, key_budget = Inf, admit = Inf,
                                          skip_above = -Inf) {
  footprints <- lapply(plan$sources, .parent_source_footprint)
  kinds <- vapply(footprints, `[[`, character(1), "kind")
  if (sum(kinds == "grid") > 1L) {
    stop("internal error: more than one typed candidate source")
  }
  if (sum(kinds == "line") > 1L) {
    stop("internal error: more than one line candidate source")
  }
  same_id <- sum(vapply(footprints, `[[`, integer(1), "same_id")) +
    sum(vapply(plan$sources, `[[`, integer(1), "excluded_same_id"))
  expanded <- sum(vapply(footprints, `[[`, numeric(1), "expanded"))
  typed <- sum(vapply(footprints, function(footprint) {
    footprint$expanded - footprint$same_id
  }, numeric(1)))
  upper <- expanded + 1
  rowset <- list(
    distinct = NA_real_,
    recorded_inside = NA,
    expanded = expanded,
    same_id = same_id,
    typed = typed,
    merged = NA_real_,
    exact = FALSE,
    bounded = FALSE,
    skipped = FALSE,
    upper = upper
  )
  if (upper <= skip_above) {
    rowset$skipped <- TRUE
    return(rowset)
  }
  if (is.finite(admit) && upper <= admit) {
    rowset$bounded <- TRUE
    return(rowset)
  }
  state <- new.env(parent = emptyenv())
  state$keys <- character(0)
  state$complete <- TRUE
  for (footprint in footprints) {
    .source_keys(footprint, state, key_budget = key_budget)
    if (!state$complete) {
      break
    }
  }
  rowset$distinct <- length(state$keys)
  rowset$exact <- state$complete
  # The recorded row may sit among the keys the walk did not reach. Counting
  # it as inside leaves `distinct` itself the lower bound.
  rowset$recorded_inside <- if (state$complete) {
    plan$recorded_key %in% state$keys
  } else {
    TRUE
  }
  rowset$merged <- if (state$complete) {
    typed - length(state$keys)
  } else {
    NA_real_
  }
  rowset
}

# `bound` says what `size` is: "exact" the table's row count, "upper" the
# family's upper bound (the limit has already admitted it), "lower" the keys
# counted before the walk stopped, or "skipped" no count at all because the
# family cannot raise the batch maximum. Only "lower" can appear when the
# guard refuses, because a bounded count is at most the limit by construction.
.parent_candidate_count <- function(plan, key_budget = Inf, admit = Inf,
                                         skip_above = -Inf) {
  rowset <- .parent_candidate_rowset(
    plan, key_budget = key_budget, admit = admit, skip_above = skip_above
  )
  bound <- if (rowset$skipped) {
    "skipped"
  } else if (rowset$bounded) {
    "upper"
  } else if (rowset$exact) {
    "exact"
  } else {
    "lower"
  }
  list(
    size = switch(bound,
      exact = 1 + rowset$distinct - as.double(rowset$recorded_inside),
      upper = rowset$upper,
      lower = rowset$distinct,
      NA_real_
    ),
    same_id = rowset$same_id,
    merged = rowset$merged,
    recorded_outside = if (identical(bound, "exact")) {
      !rowset$recorded_inside
    } else {
      NA
    },
    completion = plan$completion,
    side = plan$recorded_side,
    bound = bound,
    upper = rowset$upper
  )
}

# Demand of the parent-pair comparison grid (design section 6.2). A call that
# builds its own reference check would otherwise truncate a grid larger than
# the reference check's default without the caller having asked for it. The demand is
# the largest grid any one family compares, because truncation is applied per
# family, not to the batch sum. Families are the reference check's own set: the declared
# parent families plus families declared only by reference siblings, completed as
# zero-parent records the same way the reference check completes them.
#
# Per-family counts are read from the same plan the builder walks
# (`.parent_candidate_plan()`): the plan, not this function, decides
# which pool feeds which role, whether the completion rows apply, and which
# same-ID row `setdiff()` removed. `.parent_candidate_count()` then
# counts the plan's rows: a table small enough to build is counted by building
# it with the real generator; a larger one is read from the same plan without
# expanding anything.
#
# What the counts cover:
#   * two recorded parents compare the typed sire x dam grid (S * D pairs less
#     the same-ID pairs the typed grid drops) plus the recorded pair row, less
#     the source rows the builder folds into that row. Which rows fold is read
#     from the pair key during enumeration; no direction or set arithmetic is
#     assumed. A registered parent whose genotype is entirely missing
#     normalises to `NULL` and drops out of the search pool, so its recorded
#     pair is a new row, not a replacement;
#   * zero recorded parents compare `.zero_p_candidate_grid()`, for every
#     zero-parent family the reference check actually searches (see above), with or
#     without a candidate catalog. That grid keeps both orientations of a
#     pair, so its demand is the typed row count without the reversed fold;
#   * one recorded parent compares the recorded-side ledger plus the completion
#     rows (S + D rows), less one when the recorded parent also appears in the
#     opposite pool (that pair is the same-ID row the completion source drops).
#     The recorded row replaces a ledger row only when the recorded parent is
#     in its own role's pool; when its genotype is entirely missing it adds a
#     row instead. The ref_check switches completion search on only at two or more
#     effective reference siblings, so the plan carries each family's own switch: below
#     it the table is the recorded side alone (S or D rows, no same-ID row to
#     drop, plus the recorded row when it is outside its own pool). When no
#     reference-sibling table is supplied (internal callers only), the reference-sibling count
#     cannot be taken and the completion form is measured, which is never
#     smaller.
# The binding demand is the maximum over the family shapes present. It is not
# their sum, and it is not always the typed product: S + D exceeds S * D when
# one pool holds a single parent.
#
# The package tests compare this count with `.parent_candidates()` row
# counts across the shapes, including the missing-genotype case, and check it
# row for row against `.build_parent_candidates()`.
# The precheck does not repeat the reference check's state-space cap, so a family the
# ref_check would skip as too large is still counted here. Both omissions can only
# make the measurement larger, never smaller.
# A batch with no two-parent family, no searchable zero-parent family and no
# one-parent family has no grid, so the guard does not apply to it.
#
# `limit` makes the measurement cheap for the batch it will admit. Without it
# every family is counted by real keys. With it, a family whose upper bound
# (its source rows plus the recorded row, with no membership deduction) is at
# most the limit is admitted without computing a key and reports that upper
# bound; a family that could reach the limit has its keys
# enumerated in chunks, with a budget just above the limit, stopping as soon
# as the count passes it. Two families never compute a key: one admitted by
# that bound, and one whose upper bound cannot beat the largest count already
# measured. `demand_exact` is TRUE only when the whole batch was compared --
# the binding count is exact and no family stopped at its floor. A refusal
# reports an exact count or a floor, never an upper bound, because an admitted
# family is under the limit by construction.
# Completion flags for one-parent families. Kept out of the demand function so
# the reference-sibling-floor branching does not count against its own complexity.
.pair_completion_flags <- function(entries, known, ref_sib_table, genotype,
                                        min_effective_markers = NULL) {
  completion <- rep(TRUE, length(entries))
  if (is.null(ref_sib_table) || is.null(genotype)) {
    return(completion)
  }
  one <- which(known == 1L)
  if (length(one) == 0L) {
    return(completion)
  }
  if (is.null(min_effective_markers)) {
    min_effective_markers <- .check_marker_floor()
  }
  completion[one] <- vapply(entries[one], function(parent) {
    .effective_ref_sib_count(
      parent$family_id, parent, ref_sib_table, genotype,
      min_effective_markers
    ) >= 2L
  }, logical(1))
  completion
}

# The key budget and the admission shortcut that go with a `limit`. Without a
# limit both are infinite, which also turns the shortcut off.
.pair_key_limits <- function(limit = NULL) {
  if (is.null(limit)) {
    return(list(budget = Inf, admit = Inf))
  }
  list(budget = limit + .pair_key_slack, admit = limit)
}

# Count each family's plan, stopping once a family is known to be over the
# limit: the refusal is settled then, and the remaining families are not read.
# `complete` is FALSE when a family stopped at its floor, because the
# remaining families were never compared with it. A family whose upper bound
# cannot beat the largest count already measured *for its own shape* is
# skipped without keys -- its true size is at most its upper bound, so it
# cannot become that shape's maximum, and the two shapes are compared with
# each other later. The per-shape bests keep each shape's reported count the
# true maximum of the families actually compared.
.pair_family_counts <- function(plans, known, budget, admit) {
  counts <- vector("list", length(plans))
  best <- list(`1` = -Inf, `2` = -Inf)
  complete <- TRUE
  for (index in seq_along(plans)) {
    if (is.null(plans[[index]])) {
      next
    }
    shape <- as.character(known[[index]])
    counts[[index]] <- .parent_candidate_count(
      plans[[index]], key_budget = budget, admit = admit,
      skip_above = best[[shape]]
    )
    if (identical(counts[[index]]$bound, "lower")) {
      complete <- FALSE
      break
    }
    if (!identical(counts[[index]]$bound, "skipped")) {
      best[[shape]] <- max(best[[shape]], counts[[index]]$size)
    }
  }
  list(counts = counts, complete = complete)
}

# The family with the largest measured row count, ignoring skipped families
# (their upper bound cannot raise the maximum). `NULL` when none was counted.
.largest_family_count <- function(counts, known, kind) {
  candidates <- counts[known == kind]
  candidates <- Filter(function(count) {
    !is.null(count) && !is.na(count$size)
  }, candidates)
  if (length(candidates) == 0L) {
    return(NULL)
  }
  candidates[[which.max(vapply(candidates, `[[`, numeric(1), "size"))]]
}

.parent_pair_grid_demand <- function(parent_entries, candidate_parents = NULL,
                                          ref_sib_table = NULL, genotype = NULL,
                                          min_effective_markers = NULL,
                                          limit = NULL) {
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  entries <- .complete_parent_entries(parent_entries, family_ids)
  pools <- .parent_search_pools(entries, candidate_parents)
  sire_ids <- names(pools$sire)
  dam_ids <- names(pools$dam)
  sire_n <- length(sire_ids)
  dam_n <- length(dam_ids)
  overlap <- length(intersect(sire_ids, dam_ids))
  known <- vapply(entries, .known_parent_count, integer(1))
  # Follow each one-parent family's own `completion_search` value. Without an
  # reference-sibling table (internal callers only) the reference-sibling count cannot be taken, so
  # the completion form is measured, as before.
  completion <- .pair_completion_flags(
    entries, known, ref_sib_table, genotype, min_effective_markers
  )
  n_two <- sum(known == 2L)
  n_one <- sum(known == 1L)
  n_zero <- sum(known == 0L)
  n_zero_search <- if (n_zero == 0L) {
    0L
  } else {
    sum(vapply(entries[known == 0L], function(parent) {
      .zero_p_family_searched(
        parent$family_id, ref_sib_table, genotype, sire_n, dam_n
      )
    }, logical(1)))
  }
  pair_grid <- n_two > 0L || n_zero_search > 0L
  single_grid <- n_one > 0L
  if (!pair_grid && !single_grid) {
    return(list(
      applicable = FALSE,
      shape = "none",
      pair_source = "none",
      demand = 0,
      demand_exact = TRUE,
      pair_demand = 0,
      single_demand = 0,
      single_same_id = 0L,
      single_recorded_outside = FALSE,
      single_completion = NA,
      single_side = NA_character_,
      pair_same_id = 0L,
      pair_merged = 0,
      pair_recorded_outside = FALSE,
      sire_pool = sire_n,
      dam_pool = dam_n,
      overlap = overlap,
      n_two = n_two,
      n_one = n_one,
      n_zero = n_zero,
      n_zero_search = n_zero_search
    ))
  }
  plans <- lapply(seq_along(entries), function(index) {
    if (known[[index]] == 0L) {
      # A zero-parent family is measured by its own search grid below, which
      # appends single-side rows after truncation and never reaches the
      # recorded-family builder.
      return(NULL)
    }
    .parent_candidate_plan(
      entries[[index]], pools$sire, pools$dam,
      completion_search = completion[[index]]
    )
  })
  # A family whose upper bound already fits under the limit is admitted
  # without computing a key; one that could reach the limit is enumerated in
  # chunks with a budget just above it, because the guard needs to know
  # whether the limit was passed, not the exact count; and one whose upper
  # bound cannot beat the largest count so far is skipped. Once a family stops
  # at its floor the refusal is settled, so the remaining families are not
  # read -- but the batch count they would have contributed to is then only a
  # floor, and it stays marked as one below.
  key_limits <- .pair_key_limits(limit)
  measured <- .pair_family_counts(
    plans, known, key_limits$budget, key_limits$admit
  )
  counts <- measured$counts
  counts_complete <- measured$complete
  pair_demand <- 0
  pair_bound <- "exact"
  pair_source <- "none"
  pair_same_id <- 0L
  pair_merged <- 0
  pair_recorded_outside <- FALSE
  two_best <- .largest_family_count(counts, known, 2L)
  if (!is.null(two_best)) {
    pair_demand <- two_best$size
    pair_bound <- two_best$bound
    pair_source <- "two"
    pair_same_id <- two_best$same_id
    pair_merged <- two_best$merged
    pair_recorded_outside <- two_best$recorded_outside
  }
  if (n_zero_search > 0L) {
    zero_size <- .typed_pair_rows(sire_ids, dam_ids)
    if (zero_size > pair_demand) {
      # The zero-parent grid is exact by construction, but a family that
      # stopped at its floor was never compared with it, so the batch is still
      # a floor. It may raise the number; it may not clear the mark.
      pair_demand <- zero_size
      pair_bound <- if (counts_complete) "exact" else "lower"
      pair_source <- "zero"
      pair_same_id <- as.integer(overlap)
      pair_merged <- 0
      pair_recorded_outside <- FALSE
    }
  }
  single_demand <- 0
  single_bound <- "exact"
  single_same_id <- 0L
  single_recorded_outside <- FALSE
  single_completion <- NA
  single_side <- NA_character_
  single_best <- .largest_family_count(counts, known, 1L)
  if (!is.null(single_best)) {
    single_demand <- single_best$size
    single_bound <- single_best$bound
    single_same_id <- single_best$same_id
    single_recorded_outside <- single_best$recorded_outside
    single_completion <- single_best$completion
    single_side <- single_best$side
  }
  pair_binds <- pair_grid && (!single_grid || pair_demand >= single_demand)
  demand_bound <- if (pair_binds) pair_bound else single_bound
  list(
    applicable = TRUE,
    shape = if (pair_binds) "pair" else "single",
    pair_source = pair_source,
    demand = if (pair_binds) pair_demand else single_demand,
    # An exact count from the binding family is not an exact batch figure
    # while another family was left at its floor.
    demand_exact = identical(demand_bound, "exact") && counts_complete,
    pair_demand = pair_demand,
    single_demand = single_demand,
    single_same_id = single_same_id,
    single_recorded_outside = single_recorded_outside,
    single_completion = single_completion,
    single_side = single_side,
    pair_same_id = pair_same_id,
    pair_merged = pair_merged,
    pair_recorded_outside = pair_recorded_outside,
    sire_pool = sire_n,
    dam_pool = dam_n,
    overlap = overlap,
    n_two = n_two,
    n_one = n_one,
    n_zero = n_zero,
    n_zero_search = n_zero_search
  )
}

# Preflight refusal for an over-limit grid. The equal-to-limit case passes:
# the boundary itself is not a truncation.
.check_parent_pair_grid <- function(parent_entries, candidate_parents = NULL,
                                         max_parent_pairs,
                                         ref_sib_table = NULL, genotype = NULL,
                                         min_effective_markers = NULL) {
  demand <- .parent_pair_grid_demand(
    parent_entries, candidate_parents, ref_sib_table, genotype,
    min_effective_markers = min_effective_markers,
    limit = max_parent_pairs
  )
  if (!demand$applicable || demand$demand <= max_parent_pairs) {
    return(invisible(demand))
  }
  # The display text and the code argument are different strings: a floor is
  # "at least N" in prose, but `max_parent_pairs` takes a number, and a floor
  # is not a limit known to be sufficient anyway, so it never enters the code.
  needed_number <- format(demand$demand, scientific = FALSE, trim = TRUE)
  needed <- if (isTRUE(demand$demand_exact)) {
    needed_number
  } else {
    paste0("at least ", needed_number)
  }
  limit <- format(max_parent_pairs, scientific = FALSE, trim = TRUE)
  composition <- paste0(
    "Families in this ref_check: ", demand$n_two,
    " with two recorded parents, ", demand$n_one, " with one, ",
    demand$n_zero, " with none"
  )
  if (demand$n_zero > 0L) {
    composition <- paste0(
      composition, " (", demand$n_zero_search,
      " searched for a parent pair)"
    )
  }
  detail <- if (identical(demand$shape, "pair")) {
    family_kind <- if (identical(demand$pair_source, "zero")) {
      "A zero-parent family search compares "
    } else {
      "A two-parent family compares "
    }
    same_id <- if (isTRUE(demand$pair_same_id > 0L)) {
      paste0(" less ", demand$pair_same_id, " same-ID pairs")
    } else {
      ""
    }
    # One measured correction: every pair the key encoding merges, whether the
    # same pair appears under both roles or two ids share a key.
    merged <- if (isTRUE(demand$pair_merged > 0)) {
      paste0(
        " less ",
        format(demand$pair_merged, scientific = FALSE, trim = TRUE),
        " pairs that share a pair key"
      )
    } else {
      ""
    }
    extra <- if (isTRUE(demand$pair_recorded_outside)) {
      " plus 1 recorded pair outside the pools"
    } else {
      ""
    }
    paste0(
      family_kind, needed, " role-compatible pairs: sire pool ",
      demand$sire_pool, " x dam pool ", demand$dam_pool, same_id, merged,
      extra, "; the current limit is ", limit, "."
    )
  } else {
    extra <- if (isTRUE(demand$single_recorded_outside)) {
      " plus 1 recorded row outside the pool"
    } else {
      ""
    }
    if (isTRUE(demand$single_completion)) {
      same_id <- if (isTRUE(demand$single_same_id > 0L)) {
        " less 1 same-ID row"
      } else {
        ""
      }
      paste0(
        "A one-parent family compares ", needed, " rows: sire pool ",
        demand$sire_pool, " + dam pool ", demand$dam_pool, same_id, extra,
        "; the current limit is ", limit, "."
      )
    } else {
      side_n <- if (identical(demand$single_side, "sire")) {
        demand$sire_pool
      } else {
        demand$dam_pool
      }
      paste0(
        "A one-parent family compares ", needed, " rows: ",
        demand$single_side, " pool ", side_n,
        " only (the family has fewer than two effective reference siblings, so the ",
        "completion search stays closed)", extra,
        "; the current limit is ", limit, "."
      )
    }
  }
  # Recovery differs by route. Either way the caller can build a larger ref_check;
  # with a catalog it must be passed together with that same catalog (the frozen
  # source record is checked before scoring). Dropping the catalog would turn
  # off candidate (X) competition and is not the same analysis.
  recovery <- if (is.null(candidate_parents)) {
    if (isTRUE(demand$demand_exact)) {
      paste0(
        "To run it, build the reference check with a larger limit and pass it as ",
        "`reference_check`: `ref_check <- sibswift_check_references(..., ",
        "max_parent_pairs = ", needed_number, ")`; ",
        "`sibswift_assign(..., reference_check = ref_check)`."
      )
    } else {
      c(
        paste0(
          "The number above is a floor, not a sufficient limit: the count ",
          "stopped once it passed the current limit, so it does not state ",
          "how many rows the largest family compares."
        ),
        "i" = paste0(
          "To run it, build the reference check with a `max_parent_pairs` you have ",
          "shown to be large enough, or with a provable upper bound, and ",
          "pass it as `reference_check`. The ref_check reports truncation per ",
          "family; check that `candidate_truncated` is FALSE for every ",
          "family before relying on the result."
        )
      )
    }
  } else {
    if (isTRUE(demand$demand_exact)) {
      paste0(
        "To run it, build the reference check with a larger limit together with the ",
        "same catalog, then pass both: `ref_check <- sibswift_check_references(..., ",
        "candidate_parents = catalog, max_parent_pairs = ", needed_number,
        ")`; `sibswift_assign(..., candidate_parents = catalog, ",
        "reference_check = ref_check)`. The reference check's frozen source record is ",
        "checked against the catalog before any scoring."
      )
    } else {
      c(
        paste0(
          "The number above is a floor, not a sufficient limit: the count ",
          "stopped once it passed the current limit, so it does not state ",
          "how many rows the largest family compares."
        ),
        "i" = paste0(
          "To run it, build the reference check with a `max_parent_pairs` you have ",
          "shown to be large enough, or with a provable upper bound, ",
          "together with the same catalog, and pass both to `sibswift_assign()`; ",
          "check that `candidate_truncated` is FALSE for every family before ",
          "relying on the result."
        )
      )
    }
  }
  cli::cli_abort(
    c(
      "The parent-pair comparison grid exceeds `max_parent_pairs`.",
      "x" = detail,
      "i" = paste0(composition, "."),
      "i" = "No comparison was run: a truncated grid cannot support a frozen parent record.",
      recovery
    ),
    class = "sibswift_parent_pairs_exceeded"
  )
}

# Families whose comparison grid the reference check truncated. The flag lives on two
# tables: `parents` for registered parent records and
# `provisional_parent_pairs` for zero-parent searches. Checks written before
# the flag existed contribute nothing rather than erroring.
.truncated_grid_families <- function(reference_check) {
  if (is.null(reference_check)) {
    return(list(registered = character(0), provisional = character(0)))
  }
  collect <- function(table) {
    if (!is.data.frame(table) ||
          !all(c("family_id", "candidate_truncated") %in% names(table))) {
      return(character(0))
    }
    flag <- table$candidate_truncated
    if (length(flag) == 0L) {
      return(character(0))
    }
    keep <- !is.na(flag) & flag & !is.na(table$family_id)
    sort(unique(as.character(table$family_id[keep])))
  }
  list(
    registered = collect(reference_check$parents),
    provisional = collect(reference_check$provisional_parent_pairs)
  )
}

# One warning per call, after the result is complete. A truncated grid is a
# comparison the caller did not get; it must not pass as a finished ref_check.
.warn_truncated_grid <- function(reference_check) {
  truncated <- .truncated_grid_families(reference_check)
  family_ids <- sort(unique(c(truncated$registered, truncated$provisional)))
  if (length(family_ids) == 0L) {
    return(invisible(FALSE))
  }
  limit <- reference_check$params$max_parent_pairs
  limit_text <- if (length(limit) == 1L && !is.na(limit)) {
    format(limit, scientific = FALSE, trim = TRUE)
  } else {
    "its recorded limit"
  }
  shown <- utils::head(family_ids, 9L)
  more <- length(family_ids) - length(shown)
  family_text <- paste(shown, collapse = ", ")
  if (more > 0L) {
    family_text <- paste0(family_text, ", and ", more, " more")
  }
  consequences <- character(0)
  if (length(truncated$registered) > 0L) {
    consequences <- c(
      consequences,
      paste0(
        "A registered family with a truncated grid is held at AMBIGUOUS ",
        "unless a strong alternative was already found, and cannot reach ",
        "SUPPORTED."
      )
    )
  }
  if (length(truncated$provisional) > 0L) {
    consequences <- c(
      consequences,
      paste0(
        "A zero-parent pair search with a truncated grid stays provisional ",
        "and cannot be treated as a complete comparison."
      )
    )
  }
  # The ref_check records whether it was built with a candidate catalog. With one,
  # the larger ref_check must be paired with that same catalog in `sibswift_assign()`;
  # the frozen source record is checked before scoring. Dropping the catalog
  # would turn off candidate (X) competition and is not the same analysis.
  used_catalog <- isTRUE(reference_check$params$candidate_parents_used)
  recovery <- if (!used_catalog) {
    paste0(
      "To compare them, build the reference check with a larger limit ",
      "(`sibswift_check_references(..., max_parent_pairs = <larger>)`) and pass ",
      "it as `reference_check`."
    )
  } else {
    paste0(
      "To compare them, build the reference check with a larger limit together with the ",
      "same catalog (`sibswift_check_references(..., candidate_parents = catalog, ",
      "max_parent_pairs = <larger>)`) and pass both to `sibswift_assign()`; the ",
      "reference check's frozen source record is checked against the catalog before ",
      "scoring."
    )
  }
  # Family IDs travel as data through cli interpolation. Pasting them into the
  # template would evaluate a legal ID such as `F{valid1}` as a cli
  # expression and turn a completed call into an error.
  cli::cli_warn(
    c(
      paste0(
        "The parent-pair comparison was truncated for ", length(family_ids),
        " family/families: the candidate pair combinations exceed ",
        "`max_parent_pairs` (", limit_text, ")."
      ),
      "i" = "Affected families: {family_text}.",
      "i" = consequences,
      recovery
    ),
    class = "sibswift_parent_pairs_truncated"
  )
  invisible(TRUE)
}

.parent_pair_key <- function(sire_id, dam_id) {
  encode <- function(id) {
    if (!.has_id(id)) {
      return("?")
    }
    id <- gsub("%", "%25", as.character(id), fixed = TRUE)
    utils::URLencode(id, reserved = TRUE)
  }
  pair <- c(encode(sire_id), encode(dam_id))
  paste(sort(pair, method = "radix"), collapse = ":")
}

# 0P+kO provisional parent search (design Section 6.2): families without
# registered parents are searched for a shared parent pair over the same
# role-compatible pool as the 2P path (typed sire x dam grid, single-side
# unsampled candidates, and the double-unsampled candidate). The result is a
# read-only PROVISIONAL_PARENT_PAIR diagnostic: it never rewrites `parents`,
# never changes family status, and never feeds the mating topology.
.search_0p_parents <- function(genotype, parent_entries, ref_sibs,
                                    population_af, error_rate,
                                    ref_sib_contamination,
                                    ref_sib_mislabel_prior,
                                    max_parent_pairs,
                                    max_bundle_states,
                                    candidate_parents = NULL,
                                    n_cores = 1L) {
  zero_p_ids <- names(parent_entries)[vapply(parent_entries, function(parent) {
    .known_parent_count(parent) == 0L
  }, logical(1))]
  if (length(zero_p_ids) == 0L) {
    return(.empty_0p_pairs())
  }
  pools <- .parent_search_pools(parent_entries, candidate_parents)
  # The whole batch shares one family-independent precomputation (built only on
  # first real use, see `.precompute_thunk()`).
  precompute <- .precompute_thunk(
    genotype = genotype,
    population_af = population_af,
    error_rate = error_rate
  )
  # One task per family without registered parents (design 10.5.2b names
  # `.search_0p_family()` as cuttable by family). As in the two loops
  # above: the complete pools travel with every task, and `precompute` goes in
  # unbuilt so each worker builds its own copy on first real use.
  one_family <- function(family_id) {
    .search_0p_family(
      family_id = family_id,
      genotype = genotype,
      ref_sibs = ref_sibs,
      sire_pool = pools$sire,
      dam_pool = pools$dam,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_parent_pairs = max_parent_pairs,
      max_bundle_states = max_bundle_states,
      precompute = precompute
    )
  }
  rows <- if (n_cores > 1L) {
    .parallel_map(zero_p_ids, one_family, n_cores)
  } else {
    lapply(zero_p_ids, one_family)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

.search_0p_family <- function(family_id, genotype, ref_sibs,
                                   sire_pool, dam_pool,
                                   population_af, error_rate,
                                   ref_sib_contamination,
                                   ref_sib_mislabel_prior,
                                   max_parent_pairs,
                                   max_bundle_states,
                                   precompute = NULL) {
  ref_sib_index <- which(ref_sibs$family_id == family_id)
  child_ids <- ref_sibs$individual_id[ref_sib_index]
  child_weight <- ref_sibs$weight[ref_sib_index]
  usable <- is.finite(child_weight) & child_weight > .Machine$double.eps
  child_ids <- child_ids[usable]
  child_weight <- child_weight[usable]
  observed <- vapply(child_ids, function(child_id) {
    any(!is.na(genotype[child_id, ]))
  }, logical(1))
  child_ids <- child_ids[observed]
  child_weight <- child_weight[observed]
  if (
    length(child_ids) < 2L ||
      (length(sire_pool) == 0L && length(dam_pool) == 0L)
  ) {
    return(.zero_p_pair_row(family_id, "INSUFFICIENT_INFORMATION"))
  }
  spec <- .bundle_state_spec(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    enumerate_states = TRUE
  )
  if (isTRUE(spec$exceeded)) {
    return(.zero_p_pair_row(family_id, "INSUFFICIENT_INFORMATION"))
  }
  grid <- .zero_p_candidate_grid(sire_pool, dam_pool, max_parent_pairs)
  parent_index_usage <- .parent_pair_usage(
    grid$sire_genotypes,
    grid$dam_genotypes,
    ncol(genotype)
  )
  cache <- .bundle_candidate_cache(
    genotype = genotype,
    spec = spec,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    precompute = precompute,
    parent_index_usage = parent_index_usage
  )
  # The state background depends only on `spec$state` and
  # `spec$weighted_background`, and both are fixed for the whole grid of this
  # family, so it is computed once here instead of once per candidate. The
  # expression is the one `.candidate_from_cache()` runs when it is not
  # given the vector.
  n_state <- nrow(spec$state)
  state_background <- vapply(seq_len(n_state), function(state_index) {
    sum(spec$weighted_background[!spec$state[state_index, ]])
  }, numeric(1))
  # Reduction runs block by block: each block builds only its own index
  # vectors and discards them once the batch reduction finishes. Candidate
  # order is preserved jointly by the segment order of `segments` and the order
  # within each segment, and `scores` are still stored by grid row number.
  # `n_examined` is still the number of grid rows, not any deduplicated count.
  n_marker <- dim(cache$contribution)[[1L]]
  segments <- .cand_batch_plan(nrow(grid$table), n_marker, n_state)
  scores <- numeric(nrow(grid$table))
  for (segment in segments) {
    parent_indices <- lapply(segment, function(index) {
      .parent_index_pair(
        grid$sire_genotypes[[index]],
        grid$dam_genotypes[[index]],
        n_marker
      )
    })
    reduced <- .cand_reduce_batch(
      contribution = cache$contribution,
      effective = cache$effective,
      parents = parent_indices,
      n_state = n_state
    )
    for (position in seq_along(segment)) {
      index <- segment[[position]]
      scores[[index]] <- .candidate_from_cache(
        cache = cache,
        spec = spec,
        sire_geno = grid$sire_genotypes[[index]],
        dam_geno = grid$dam_genotypes[[index]],
        state_background = state_background,
        parent_index = parent_indices[[position]],
        reduced = if (is.null(reduced)) {
          NULL
        } else {
          list(
            loglik = reduced$loglik[position, , drop = TRUE],
            effective = reduced$effective[position, , drop = TRUE]
          )
        }
      )$loglik
    }
  }
  ranked <- scores
  ranked[is.na(ranked)] <- -Inf
  ordering <- order(-ranked, grid$table$pair_key)
  best <- ordering[[1L]]
  best_vs_second <- unname(scores[[best]] - scores[[ordering[[2L]]]])
  n_examined <- nrow(grid$table)
  penalty <- log(n_examined)
  .zero_p_pair_row(
    family_id = family_id,
    status = "PROVISIONAL_PARENT_PAIR",
    sire_id = grid$table$sire_id[[best]],
    dam_id = grid$table$dam_id[[best]],
    best_vs_second_log_bf = best_vs_second,
    multiplicity_penalty_log_bf = penalty,
    corrected_log_bf = best_vs_second - penalty,
    conflict_rate = .zero_p_conflict_rate(
      genotype = genotype,
      child_ids = child_ids,
      sire_geno = grid$sire_genotypes[[best]],
      dam_geno = grid$dam_genotypes[[best]]
    ),
    n_examined = n_examined,
    candidate_truncated = grid$truncated
  )
}

.zero_p_candidate_grid <- function(sire_pool, dam_pool, max_parent_pairs) {
  typed <- .typed_pair_grid(names(sire_pool), names(dam_pool))
  truncated <- nrow(typed) > max_parent_pairs
  if (truncated) {
    typed <- typed[seq_len(max_parent_pairs), , drop = FALSE]
  }
  grid <- rbind(
    typed,
    data.frame(
      sire_id = names(sire_pool),
      dam_id = rep(NA_character_, length(sire_pool)),
      stringsAsFactors = FALSE
    ),
    data.frame(
      sire_id = rep(NA_character_, length(dam_pool)),
      dam_id = names(dam_pool),
      stringsAsFactors = FALSE
    ),
    data.frame(
      sire_id = NA_character_,
      dam_id = NA_character_,
      stringsAsFactors = FALSE
    )
  )
  grid$pair_key <- mapply(
    .parent_pair_key, grid$sire_id, grid$dam_id,
    USE.NAMES = FALSE
  )
  sire_genotypes <- lapply(grid$sire_id, function(parent_id) {
    if (.has_id(parent_id)) sire_pool[[parent_id]] else NULL
  })
  dam_genotypes <- lapply(grid$dam_id, function(parent_id) {
    if (.has_id(parent_id)) dam_pool[[parent_id]] else NULL
  })
  list(
    table = grid,
    sire_genotypes = sire_genotypes,
    dam_genotypes = dam_genotypes,
    truncated = truncated
  )
}

.zero_p_conflict_rate <- function(genotype, child_ids, sire_geno, dam_geno) {
  rates <- vapply(child_ids, function(child_id) {
    .zero_p_child_conflict(genotype[child_id, ], sire_geno, dam_geno)
  }, numeric(1))
  if (all(is.na(rates))) NA_real_ else mean(rates, na.rm = TRUE)
}

.zero_p_child_conflict <- function(child_geno, sire_geno, dam_geno) {
  has_sire <- !is.null(sire_geno)
  has_dam <- !is.null(dam_geno)
  if (!has_sire && !has_dam) {
    return(NA_real_)
  }
  if (has_sire && has_dam) {
    valid <- !is.na(child_geno) & !is.na(sire_geno) & !is.na(dam_geno)
    if (!any(valid)) {
      return(NA_real_)
    }
    allowed <- .compute_allowed_genotypes(sire_geno, dam_geno)
    compatible <- .is_compatible(
      child_geno[valid],
      allowed[valid, , drop = FALSE]
    )
    return(mean(!compatible))
  }
  parent_geno <- if (has_sire) sire_geno else dam_geno
  valid <- !is.na(child_geno) & !is.na(parent_geno)
  if (!any(valid)) {
    return(NA_real_)
  }
  conflict <- (parent_geno[valid] == 0 & child_geno[valid] == 2) |
    (parent_geno[valid] == 2 & child_geno[valid] == 0)
  mean(conflict)
}

.empty_0p_pairs <- function() {
  data.frame(
    family_id = character(0),
    status = character(0),
    sire_id = character(0),
    dam_id = character(0),
    best_vs_second_log_bf = numeric(0),
    multiplicity_penalty_log_bf = numeric(0),
    corrected_log_bf = numeric(0),
    conflict_rate = numeric(0),
    n_examined = integer(0),
    candidate_truncated = logical(0),
    stringsAsFactors = FALSE
  )
}

.zero_p_pair_row <- function(family_id, status,
                              sire_id = NA_character_,
                              dam_id = NA_character_,
                              best_vs_second_log_bf = NA_real_,
                              multiplicity_penalty_log_bf = NA_real_,
                              corrected_log_bf = NA_real_,
                              conflict_rate = NA_real_,
                              n_examined = 0L,
                              candidate_truncated = FALSE) {
  data.frame(
    family_id = family_id,
    status = status,
    sire_id = sire_id,
    dam_id = dam_id,
    best_vs_second_log_bf = best_vs_second_log_bf,
    multiplicity_penalty_log_bf = multiplicity_penalty_log_bf,
    corrected_log_bf = corrected_log_bf,
    conflict_rate = conflict_rate,
    n_examined = as.integer(n_examined),
    candidate_truncated = candidate_truncated,
    stringsAsFactors = FALSE
  )
}

.background_loglik <- function(observed, population_af, error_rate) {
  valid <- which(!is.na(observed))
  if (length(valid) == 0L) {
    return(NA_real_)
  }
  probability <- vapply(valid, function(marker) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    sum(prior * emission[, observed[[marker]] + 1L])
  }, numeric(1))
  sum(log(probability))
}

.add_conditioned_ref_sib <- function(ref_sib_check,
                                         parent_conditioned) {
  index <- match(ref_sib_check$individual_id, parent_conditioned$individual_id)
  ref_sib_check$parent_conditioned_status <- parent_conditioned$status[index]
  ref_sib_check$parent_conditioned_suggested_family <-
    parent_conditioned$suggested_family[index]
  ref_sib_check$parent_conditioned_best_hypothesis <-
    parent_conditioned$best_hypothesis[index]
  ref_sib_check$parent_conditioned_recorded_family_posterior <-
    parent_conditioned$recorded_family_posterior[index]
  ref_sib_check
}

.component_ambiguity <- function(
  conditioned_ref_sib_check, parent_check, family_ids) {
  ref_sib_target <- stats::setNames(vapply(
    family_ids,
    .ref_sib_cycle_target,
    character(1),
    ref_sib_check = conditioned_ref_sib_check
  ), family_ids)
  parent_target <- stats::setNames(vapply(
    family_ids,
    .parent_cycle_target,
    character(1),
    parent_check = parent_check
  ), family_ids)
  mapping <- stats::setNames(rep(NA_character_, length(family_ids)), family_ids)
  agrees <- !is.na(ref_sib_target) & !is.na(parent_target) &
    ref_sib_target == parent_target
  mapping[agrees] <- ref_sib_target[agrees]
  cycles <- .mapping_cycles(mapping)
  out <- data.frame(
    family_id = family_ids,
    parent_conditioned_ref_sib_target = unname(ref_sib_target),
    ref_sib_conditioned_parent_target = unname(parent_target),
    cross_family_component_ambiguity = FALSE,
    component_ambiguity_id = NA_character_,
    component_ambiguity_set = NA_character_,
    component_repair_options = NA_character_,
    stringsAsFactors = FALSE
  )
  ambiguous_members <- character(0)
  for (cycle in seq_along(cycles)) {
    members <- sort(cycles[[cycle]])
    ambiguous_members <- union(ambiguous_members, members)
    selected <- out$family_id %in% members
    out$cross_family_component_ambiguity[selected] <- TRUE
    out$component_ambiguity_id[selected] <- sprintf("CFP%03d", cycle)
    out$component_ambiguity_set[selected] <- paste(members, collapse = "|")
    out$component_repair_options[selected] <-
      "REF_SIB_LABEL_PERMUTATION|PARENT_RECORD_PERMUTATION"
  }
  ref_sib_cycles <- .mapping_cycles(ref_sib_target)
  ref_sib_cycle_index <- 0L
  for (cycle in ref_sib_cycles) {
    if (any(cycle %in% ambiguous_members)) {
      next
    }
    ref_sib_cycle_index <- ref_sib_cycle_index + 1L
    members <- sort(cycle)
    selected <- out$family_id %in% members
    out$component_ambiguity_id[selected] <- sprintf("CFA%03d", ref_sib_cycle_index)
    out$component_ambiguity_set[selected] <- paste(members, collapse = "|")
    out$component_repair_options[selected] <- "REF_SIB_LABEL_PERMUTATION"
  }
  out
}

.ref_sib_cycle_target <- function(family_id, ref_sib_check) {
  selected <- ref_sib_check$recorded_family == family_id
  if (!any(selected) || !all(ref_sib_check$status[selected] == "MISASSIGNED")) {
    return(NA_character_)
  }
  target <- unique(ref_sib_check$suggested_family[selected])
  target <- target[!is.na(target) & nzchar(target) & target != family_id]
  if (length(target) == 1L) target else NA_character_
}

.parent_cycle_target <- function(family_id, parent_check) {
  index <- match(family_id, parent_check$family_id)
  if (
    is.na(index) || parent_check$status[[index]] != "POSSIBLE_ERROR" ||
      parent_check$best_alternative_type[[index]] != "alternative"
  ) {
    return(NA_character_)
  }
  source <- parent_check$best_alternative_pair_families[[index]]
  if (is.na(source) || !nzchar(source)) {
    return(NA_character_)
  }
  source <- setdiff(strsplit(source, "|", fixed = TRUE)[[1L]], family_id)
  if (length(source) == 1L) source else NA_character_
}

.mapping_cycles <- function(mapping) {
  cycles <- list()
  visited <- stats::setNames(rep(FALSE, length(mapping)), names(mapping))
  for (start in names(mapping)) {
    if (visited[[start]]) {
      next
    }
    path <- character(0)
    current <- start
    while (
      !is.na(current) && current %in% names(mapping) &&
        !current %in% path && !visited[[current]]
    ) {
      path <- c(path, current)
      current <- mapping[[current]]
    }
    if (!is.na(current) && current %in% path) {
      cycle <- path[seq.int(match(current, path), length(path))]
      if (length(cycle) >= 2L) {
        cycles[[length(cycles) + 1L]] <- cycle
      }
    }
    visited[path] <- TRUE
  }
  cycles
}

.ref_sib_permutation_plan <- function(component_ambiguity,
                                          conditioned_ref_sib_check) {
  eligible <- !is.na(component_ambiguity$component_repair_options) &
    component_ambiguity$component_repair_options == "REF_SIB_LABEL_PERMUTATION" &
    !component_ambiguity$cross_family_component_ambiguity
  if (!any(eligible) || nrow(conditioned_ref_sib_check) == 0L) {
    return(NULL)
  }
  sets <- unique(component_ambiguity$component_ambiguity_set[eligible])
  maps <- lapply(sets, function(set) {
    members <- strsplit(set, "|", fixed = TRUE)[[1L]]
    if (length(members) != 2L) {
      return(NULL)
    }
    left <- members[[1L]]
    right <- members[[2L]]
    involved <- conditioned_ref_sib_check[
      conditioned_ref_sib_check$recorded_family %in% members, ,
      drop = FALSE
    ]
    complete <- nrow(involved) > 0L &&
      all(involved$status == "MISASSIGNED") &&
      all(involved$suggested_family %in% members) &&
      all(involved$suggested_family[involved$recorded_family == left] == right) &&
      all(involved$suggested_family[involved$recorded_family == right] == left)
    if (!isTRUE(complete)) {
      return(NULL)
    }
    data.frame(
      individual_id = involved$individual_id,
      from_family = involved$recorded_family,
      to_family = involved$suggested_family,
      recorded_family_log_bf = involved$recorded_family_log_bf,
      suggested_family_log_bf = involved$best_log_bf,
      recorded_family_posterior = involved$recorded_family_posterior,
      effective_marker_count = involved$effective_marker_count,
      stringsAsFactors = FALSE
    )
  })
  maps <- maps[!vapply(maps, is.null, logical(1))]
  if (length(maps) == 0L) {
    return(NULL)
  }
  do.call(rbind, maps)
}

.parent_record_actions <- function(parent_check, allow_unverified_parents) {
  status <- parent_check$status
  best_type <- parent_check$best_alternative_type
  best_type[is.na(best_type)] <- ""
  action <- rep("keep", length(status))
  action[status %in% c(
    "POSSIBLE_ERROR",
    "RELATIONSHIP_CONFLICT",
    "AMBIGUOUS",
    "INSUFFICIENT_INFORMATION"
  )] <- "clear"
  # For 1P records the `completion` alternative **fixes the registered side's
  # parent by construction** and only fills the missing side from registered
  # parents in the pool; it therefore proves "the missing side is
  # identifiable", not "the registered side is wrong". Sending this class of
  # `POSSIBLE_ERROR` to `clear` as well would systematically discard the
  # **correctly registered** side's parent under "1P alternating registration ×
  # shared parent pool" data conditions: calibration batch C08/B1 measured
  # 50/50 paternal-side registration records driven to zero (zero noise,
  # delta_loglik 448–546, deterministic and reproducible), the family-level
  # pattern rewritten from `duo_ref_sib` to `ref_sib_only`, leaving the nominal
  # `registered_parent_mode = "1P"` / `registered_fraction = 0.5` inconsistent
  # with the conditions actually in force. Here the `POSSIBLE_ERROR` state is
  # kept for review, but the action becomes `keep`: the registered side's
  # parent stays in place. Resolution of the missing side is handled separately
  # by the shared-parent resolution check.
  completion_driven <- status == "POSSIBLE_ERROR" & best_type == "completion"
  action[completion_driven] <- "keep"
  provisional <- status %in% c("AMBIGUOUS", "INSUFFICIENT_INFORMATION")
  action[provisional] <- "preserve"
  trusted <- status == "INSUFFICIENT_INFORMATION" & allow_unverified_parents
  action[trusted] <- "keep"
  contradicted <- status == "CONTRADICTED"
  action[contradicted] <- "clear"
  action[contradicted & best_type == "half_sib_missing_sire"] <- "isolate_sire"
  action[contradicted & best_type == "half_sib_missing_dam"] <- "isolate_dam"
  action[contradicted & best_type == "unsampled"] <- "isolate_both"
  data.frame(
    family_id = parent_check$family_id,
    action = action,
    isolated_sire = action %in% c("isolate_sire", "isolate_both"),
    isolated_dam = action %in% c("isolate_dam", "isolate_both"),
    stringsAsFactors = FALSE
  )
}

.apply_record_actions <- function(parent_entries, actions,
                                       provisional = c("preserve", "clear")) {
  provisional <- match.arg(provisional)
  out <- parent_entries
  for (index in seq_len(nrow(actions))) {
    family_id <- actions$family_id[[index]]
    if (!family_id %in% names(out)) {
      next
    }
    action <- actions$action[[index]]
    if (action == "preserve") {
      action <- if (provisional == "preserve") "keep" else "clear"
    }
    if (action == "keep") {
      next
    }
    entry <- out[[family_id]]
    if (action %in% c("clear", "isolate_both")) {
      entry$sire_id <- NA_character_
      entry$sire_geno <- NULL
      entry$dam_id <- NA_character_
      entry$dam_geno <- NULL
    } else if (action == "isolate_sire") {
      entry$sire_id <- NA_character_
      entry$sire_geno <- NULL
    } else if (action == "isolate_dam") {
      entry$dam_id <- NA_character_
      entry$dam_geno <- NULL
    }
    out[[family_id]] <- entry
  }
  out
}

.freeze_reference_check <- function(genotype, parent_entries, ref_sibs,
                                         ref_sib_check, parent_check,
                                         bundle_check, component_ambiguity,
                                         family_ids, min_ref_sib_peers,
                                         allow_unverified_parents,
                                         record_actions) {
  ambiguity_family <- component_ambiguity$family_id[
    component_ambiguity$cross_family_component_ambiguity
  ]
  confirmed_ref_sib <- ref_sib_check$status == "CONFIRMED" &
    !ref_sib_check$recorded_family %in% ambiguity_family
  confirmed_ref_sib[is.na(confirmed_ref_sib)] <- FALSE
  checked_ref_sib_table <- ref_sibs[confirmed_ref_sib, , drop = FALSE]
  if (nrow(checked_ref_sib_table) > 0L) {
    attr(checked_ref_sib_table, "geno") <-
      attr(ref_sibs, "geno")[confirmed_ref_sib, , drop = FALSE]
    class(checked_ref_sib_table) <- c("sibswift_ref_sibs", "data.frame")
  } else {
    checked_ref_sib_table <- .empty_ref_sib_object(genotype)
  }

  actions <- record_actions
  actions$action[actions$family_id %in% ambiguity_family] <- "clear"
  checked_parent_entries <- .apply_record_actions(
    parent_entries,
    actions,
    provisional = "preserve"
  )
  family_action <- actions$action[
    match(family_ids, actions$family_id)
  ]
  family_action[is.na(family_action)] <- "keep"

  families <- data.frame(
    family_id = family_ids,
    status = NA_character_,
    assignment_ready = FALSE,
    external_authorised = FALSE,
    parent_status = parent_check$status[match(family_ids, parent_check$family_id)],
    bundle_status = bundle_check$status[match(family_ids, bundle_check$family_id)],
    reference_composition = bundle_check$reference_composition[
      match(family_ids, bundle_check$family_id)
    ],
    relationship_status = bundle_check$relationship_status[
      match(family_ids, bundle_check$family_id)
    ],
    best_relationship = bundle_check$sibling_best_relationship[
      match(family_ids, bundle_check$family_id)
    ],
    pairwise_relationship_warning = bundle_check$pairwise_relationship_warning[
      match(family_ids, bundle_check$family_id)
    ],
    relationship_gap_log_bf = bundle_check$relationship_gap_log_bf[
      match(family_ids, bundle_check$family_id)
    ],
    split_posterior = bundle_check$split_posterior[
      match(family_ids, bundle_check$family_id)
    ],
    suggested_split = bundle_check$best_split[
      match(family_ids, bundle_check$family_id)
    ],
    suggested_outlier = bundle_check$suggested_outlier[
      match(family_ids, bundle_check$family_id)
    ],
    genetic_status = NA_character_,
    label_status = NA_character_,
    label_evidence_scope = NA_character_,
    cohort_check_status = "NOT_USED",
    n_usable_parents = integer(length(family_ids)),
    n_confirmed_ref_sibs = integer(length(family_ids)),
    n_flagged_ref_sibs = integer(length(family_ids)),
    n_parent_conditioned_misassigned_ref_sibs = integer(length(family_ids)),
    isolated_sire = actions$isolated_sire[
      match(family_ids, actions$family_id)
    ],
    isolated_dam = actions$isolated_dam[
      match(family_ids, actions$family_id)
    ],
    downgraded_from = NA_character_,
    provisional_parents = family_action == "preserve",
    closest_confusing_family = NA_character_,
    parent_conditioned_ref_sib_target = component_ambiguity$parent_conditioned_ref_sib_target[
      match(family_ids, component_ambiguity$family_id)
    ],
    ref_sib_conditioned_parent_target = component_ambiguity$ref_sib_conditioned_parent_target[
      match(family_ids, component_ambiguity$family_id)
    ],
    cross_family_component_ambiguity = component_ambiguity$cross_family_component_ambiguity[
      match(family_ids, component_ambiguity$family_id)
    ],
    component_ambiguity_id = component_ambiguity$component_ambiguity_id[
      match(family_ids, component_ambiguity$family_id)
    ],
    component_ambiguity_set = component_ambiguity$component_ambiguity_set[
      match(family_ids, component_ambiguity$family_id)
    ],
    component_repair_options = component_ambiguity$component_repair_options[
      match(family_ids, component_ambiguity$family_id)
    ],
    equivalence_id = NA_character_,
    equivalence_set = NA_character_,
    family_identifiable = TRUE,
    validation_source = NA_character_,
    parent_bundle_posterior = bundle_check$parent_posterior[
      match(family_ids, bundle_check$family_id)
    ],
    parent_bundle_gap_log_bf = bundle_check$parent_bundle_gap_log_bf[
      match(family_ids, bundle_check$family_id)
    ],
    sibling_bundle_posterior = bundle_check$sibling_posterior[
      match(family_ids, bundle_check$family_id)
    ],
    sibling_bundle_gap_log_bf = bundle_check$sibling_bundle_gap_log_bf[
      match(family_ids, bundle_check$family_id)
    ],
    stringsAsFactors = FALSE
  )

  for (ff in seq_along(family_ids)) {
    family_id <- family_ids[[ff]]
    family_ref_sib <- ref_sib_check$recorded_family == family_id
    record_action <- family_action[[ff]]
    families$n_usable_parents[[ff]] <- if (record_action == "keep") {
      .known_parent_count(checked_parent_entries[[family_id]])
    } else if (record_action %in% c("isolate_sire", "isolate_dam")) {
      1L
    } else {
      0L
    }
    if (record_action %in% c("isolate_sire", "isolate_dam", "isolate_both")) {
      families$downgraded_from[[ff]] <- families$reference_composition[[ff]]
      n_retained <- if (record_action == "isolate_both") 0L else 1L
      families$reference_composition[[ff]] <- paste0(
        n_retained,
        "P+",
        sum(family_ref_sib),
        "O"
      )
    }
    families$n_confirmed_ref_sibs[[ff]] <- sum(
      family_ref_sib & ref_sib_check$status == "CONFIRMED",
      na.rm = TRUE
    )
    families$n_flagged_ref_sibs[[ff]] <- sum(
      family_ref_sib & ref_sib_check$status %in% c("MISASSIGNED", "OUTLIER"),
      na.rm = TRUE
    )
    families$n_parent_conditioned_misassigned_ref_sibs[[ff]] <- sum(
      family_ref_sib &
        ref_sib_check$parent_conditioned_status == "MISASSIGNED",
      na.rm = TRUE
    )
    family_alternatives <- ref_sib_check$best_alternative[family_ref_sib]
    alternative_type <- ref_sib_check$best_alternative_type[family_ref_sib]
    family_alternatives <- family_alternatives[
      !is.na(family_alternatives) & alternative_type == "family"
    ]
    if (length(family_alternatives) > 0L) {
      families$closest_confusing_family[[ff]] <- names(sort(
        table(family_alternatives),
        decreasing = TRUE
      ))[[1L]]
    }
    decision <- .family_check_decision(
      parent_status = families$parent_status[[ff]],
      sibling_status = bundle_check$sibling_status[
        match(family_id, bundle_check$family_id)
      ],
      n_usable_parents = families$n_usable_parents[[ff]],
      n_confirmed_ref_sibs = families$n_confirmed_ref_sibs[[ff]],
      min_ref_sib_peers = min_ref_sib_peers,
      reference_composition = families$reference_composition[[ff]],
      n_recorded_ref_sibs = sum(family_ref_sib),
      downgraded_parent = record_action %in% c("isolate_sire", "isolate_dam")
    )
    # Design 3.3.1, adjudication of 2026-10-08 (Q1): `assignment_ready` says
    # both that the reference authorised this record and that the record can
    # structurally carry a label. A `1P+0O` record never can -- with one parent
    # and no offspring evidence of its own, its full-sib model and the
    # corresponding half-sib model are the same by construction (4.6 / 4.9),
    # and no authorisation lifts a structural identity. What the authorisation
    # was is kept: `external_authorised` records that the readiness rested on
    # the caller's explicit external trust rather than on sibswift's own genetic
    # verification.
    families$external_authorised[[ff]] <- decision$external_authorised
    families$assignment_ready[[ff]] <- decision$assignment_ready &&
      !identical(families$reference_composition[[ff]], "1P+0O")
    families$validation_source[[ff]] <- decision$validation_source
    families$status[[ff]] <- decision$status
    families$genetic_status[[ff]] <- decision$genetic_status
    families$label_status[[ff]] <- decision$label_status
    families$label_evidence_scope[[ff]] <- decision$label_evidence_scope
    if (isTRUE(decision$downgraded_provisional)) {
      families$provisional_parents[[ff]] <- TRUE
    }
    if (families$cross_family_component_ambiguity[[ff]]) {
      families$assignment_ready[[ff]] <- FALSE
      families$external_authorised[[ff]] <- FALSE
      families$validation_source[[ff]] <- "none"
      families$status[[ff]] <- "AMBIGUOUS"
      families$genetic_status[[ff]] <- "AMBIGUOUS"
      families$label_status[[ff]] <- "UNRESOLVED"
      families$label_evidence_scope[[ff]] <- "NONE"
      partner <- setdiff(
        strsplit(families$component_ambiguity_set[[ff]], "|", fixed = TRUE)[[1L]],
        family_id
      )
      families$closest_confusing_family[[ff]] <- paste(partner, collapse = "|")
    }
  }

  equivalence <- .parent_equivalence(
    parent_entries = checked_parent_entries,
    family_ids = family_ids
  )
  families$equivalence_id <- equivalence$equivalence_id
  families$equivalence_set <- equivalence$equivalence_set
  families$family_identifiable <- equivalence$family_identifiable
  families$family_identifiable[
    families$cross_family_component_ambiguity
  ] <- FALSE

  # Design section 6.3.1: every registered family carries its own ref_check
  # conclusion, its qualification tier (3.3.1) and, when it is excluded, the
  # reason and the field that decided it. The scored-parent count reads the
  # frozen entries, so a recorded parent the reference check stripped does not count as
  # scoring evidence.
  frozen_parent_n <- vapply(
    family_ids,
    function(family_id) {
      .known_parent_count(checked_parent_entries[[family_id]])
    },
    integer(1)
  )
  frozen_research <- .research_candidate_mask(
    families,
    scoring_parent_n = frozen_parent_n
  )
  qualification <- .qualification(
    families,
    formal = families$assignment_ready,
    research = frozen_research,
    scoring_parent_n = frozen_parent_n
  )
  families$qualification_tier <- qualification$tier
  families$exclusion_reason <- qualification$reason
  families$exclusion_basis <- qualification$basis

  # The frozen scoring set is keyed on the authorisation reading, not on the
  # label-writing one: design 3.3.1 keeps the zero-reference-sibling layer scored and
  # diagnosed, so a `1P+0O` record the reference trusted stays in the set even
  # though it can never carry a `family_id`. Only the label goes through
  # `.non_binding_families()`.
  ready_family_ids <- families$family_id[
    .reference_authorised(families)
  ]
  retained_family_ids <- union(
    ready_family_ids,
    families$family_id[families$provisional_parents]
  )
  checked_parent_entries <- checked_parent_entries[retained_family_ids]
  checked_ref_sib_table <- checked_ref_sib_table[
    checked_ref_sib_table$family_id %in% ready_family_ids, ,
    drop = FALSE
  ]
  if (nrow(checked_ref_sib_table) > 0L) {
    ref_sib_index <- match(checked_ref_sib_table$individual_id, ref_sibs$individual_id)
    attr(checked_ref_sib_table, "geno") <-
      attr(ref_sibs, "geno")[ref_sib_index, , drop = FALSE]
    class(checked_ref_sib_table) <- c("sibswift_ref_sibs", "data.frame")
  } else {
    checked_ref_sib_table <- .empty_ref_sib_object(genotype)
  }

  list(
    parents = checked_parent_entries,
    ref_sibs = checked_ref_sib_table,
    families = families
  )
}

.family_check_decision <- function(parent_status, sibling_status,
                                        n_usable_parents,
                                        n_confirmed_ref_sibs,
                                        min_ref_sib_peers,
                                        reference_composition,
                                        n_recorded_ref_sibs,
                                        downgraded_parent = FALSE) {
  readiness <- .family_readiness(
    sibling_status = sibling_status,
    n_usable_parents = n_usable_parents,
    n_confirmed_ref_sibs = n_confirmed_ref_sibs,
    min_ref_sib_peers = min_ref_sib_peers,
    reference_composition = reference_composition,
    downgraded_parent = downgraded_parent
  )
  ref_sib_only_pair <- readiness$ref_sib_only_pair
  ref_sib_ready <- readiness$ref_sib_ready
  parent_ready <- readiness$parent_ready
  assignment_ready <- parent_ready || ref_sib_ready
  # A CONTRADICTED side isolation landing on 1P+1O keeps the isolation as a
  # hard conclusion; the residual configuration is evidence-limited (§6.3).
  downgraded_provisional <- isTRUE(downgraded_parent) &&
    n_usable_parents == 1L && n_confirmed_ref_sibs < 2L &&
    n_recorded_ref_sibs >= 1L && !assignment_ready
  validated_parent <- identical(parent_status, "SUPPORTED") && parent_ready
  unverified_parent <- identical(
    parent_status,
    "INSUFFICIENT_INFORMATION"
  ) && parent_ready
  ref_sib_only_cluster <- isTRUE(startsWith(reference_composition, "0P+")) &&
    n_recorded_ref_sibs >= 3L
  validation_source <- .reference_source(
    validated_parent,
    ref_sib_ready,
    unverified_parent
  )
  status <- .reference_family_status(
    parent_status = parent_status,
    sibling_status = sibling_status,
    assignment_ready = assignment_ready,
    validated_parent = validated_parent,
    unverified_parent = unverified_parent,
    ref_sib_ready = ref_sib_ready,
    ref_sib_only_pair = ref_sib_only_pair,
    ref_sib_only_cluster = ref_sib_only_cluster,
    downgraded_provisional = downgraded_provisional
  )
  list(
    assignment_ready = assignment_ready,
    # `unverified_parent` is this reference check's name for design 6.3.1's explicit
    # external-trust channel: the record is cleared because the caller said to
    # trust it, not because sibswift's own genetics cleared it. Published as its own
    # column so a record the structural condition then holds back still carries
    # why the reference was willing to clear it.
    external_authorised = unverified_parent,
    validation_source = validation_source,
    status = status,
    downgraded_provisional = downgraded_provisional,
    genetic_status = .reference_genetic_status(
      status,
      assignment_ready
    ),
    label_status = .reference_label_status(
      validated_parent,
      ref_sib_ready,
      unverified_parent,
      n_recorded_ref_sibs > 0L && startsWith(reference_composition, "0P+")
    ),
    label_evidence_scope = .reference_label_scope(
      validated_parent,
      ref_sib_ready,
      unverified_parent,
      n_recorded_ref_sibs > 0L && startsWith(reference_composition, "0P+")
    )
  )
}

.family_readiness <- function(sibling_status, n_usable_parents,
                                   n_confirmed_ref_sibs, min_ref_sib_peers,
                                   reference_composition, downgraded_parent) {
  ref_sib_only_pair <- identical(reference_composition, "0P+2O")
  ref_sib_ready <- identical(sibling_status, "SUPPORTED") &&
    n_confirmed_ref_sibs >= min_ref_sib_peers + 1L &&
    !ref_sib_only_pair
  parent_ready <- n_usable_parents > 0L
  if (
    isTRUE(downgraded_parent) && n_usable_parents == 1L &&
      n_confirmed_ref_sibs < 2L
  ) {
    parent_ready <- FALSE
  }
  list(
    ref_sib_ready = ref_sib_ready,
    parent_ready = parent_ready,
    ref_sib_only_pair = ref_sib_only_pair
  )
}

.reference_source <- function(validated_parent, ref_sib_ready,
                                   unverified_parent) {
  source <- c(
    if (validated_parent) "validated_parent",
    if (ref_sib_ready) "confirmed_ref_sib",
    if (unverified_parent) "unverified_parent"
  )
  if (length(source) == 0L) "none" else paste(source, collapse = "+")
}

.reference_family_status <- function(parent_status, sibling_status,
                                          assignment_ready,
                                          validated_parent,
                                          unverified_parent, ref_sib_ready,
                                          ref_sib_only_pair,
                                          ref_sib_only_cluster = FALSE,
                                          downgraded_provisional = FALSE) {
  if (ref_sib_only_pair) {
    return("INSUFFICIENT_INFORMATION")
  }
  if (unverified_parent && !validated_parent && !ref_sib_ready) {
    return("PASS_UNVERIFIED")
  }
  if (assignment_ready) {
    return("PASS")
  }
  if (downgraded_provisional) {
    return("INSUFFICIENT_INFORMATION")
  }
  parent_conflict <- parent_status %in% c(
    "POSSIBLE_ERROR",
    "RELATIONSHIP_CONFLICT",
    "CONTRADICTED"
  )
  if (parent_conflict || identical(sibling_status, "RELATIONSHIP_CONFLICT")) {
    return("FAIL")
  }
  ambiguous <- identical(parent_status, "AMBIGUOUS") ||
    (identical(sibling_status, "AMBIGUOUS") && !ref_sib_only_cluster)
  if (ambiguous) {
    return("AMBIGUOUS")
  }
  "INSUFFICIENT_INFORMATION"
}

.reference_genetic_status <- function(status, assignment_ready) {
  if (identical(status, "PASS_UNVERIFIED")) {
    return("EXTERNAL_ONLY")
  }
  if (assignment_ready) {
    return("SUPPORTED")
  }
  switch(status,
    FAIL = "CONFLICT",
    AMBIGUOUS = "AMBIGUOUS",
    "INSUFFICIENT_INFORMATION"
  )
}

.reference_label_status <- function(validated_parent, ref_sib_ready,
                                         unverified_parent,
                                         registered_ref_sib_label) {
  if (validated_parent) {
    return("REGISTERED_SUPPORTED")
  }
  if (ref_sib_ready || registered_ref_sib_label) {
    return("REGISTERED_ONLY")
  }
  if (unverified_parent) "EXTERNAL_ONLY" else "UNRESOLVED"
}

.reference_label_scope <- function(validated_parent, ref_sib_ready,
                                        unverified_parent,
                                        registered_ref_sib_label) {
  if (validated_parent || ref_sib_ready) {
    return("WITHIN_REFERENCE_BUNDLE")
  }
  if (unverified_parent) {
    return("EXTERNAL_PARENT_TRUST")
  }
  if (registered_ref_sib_label) "REGISTERED_RECORD_ONLY" else "NONE"
}

# Design section 4.6.3: a zero-reference-sibling family joins family ranking and the
# alternative sets only when the reference check has not concluded it is wrong and the
# frozen parents still carry scoring evidence. A family whose recorded parents
# were contradicted and stripped is excluded: it carries no genetic explanation
# to compete with.
#
# The mask marks the zero-reference-sibling *evidence class*, and it reads the composition
# alone (design 3.3.1, adjudication of 2026-10-08): whether a record may carry a
# label is a separate question, answered by `.non_binding_families()`. So a
# `2P+0O` record the reference was told to trust is still a research candidate
# here -- the tier records what sibswift has, not what the caller authorised.
#
# `candidates = FALSE` removes only the zero-reference-sibling layer, so callers can
# attribute every change by re-running otherwise identical input without it.
# The mask is the single switch, so the control differs from the full run in
# this one reading and nothing else -- in particular the *frozen ref_check* keeps
# calling this with the default, because the qualification tier records what
# the reference holds (3.3.1), not which experiment is being run.
.research_candidate_mask <- function(families, scoring_parent_n,
                                          candidates = TRUE) {
  if (!isTRUE(candidates)) {
    return(rep(FALSE, nrow(families)))
  }
  composition <- .reference_composition(families)
  composition %in% c("2P+0O", "1P+0O") &
    !.family_contradicted(families) &
    scoring_parent_n > 0L
}

# The composition spelling every route publishes: parents known vs reference siblings
# recorded. A table that carries neither column reads as unknown, which the
# mask treats as "not a zero-reference-sibling candidate".
.reference_composition <- function(families) {
  if ("reference_composition" %in% names(families)) {
    families$reference_composition
  } else {
    rep(NA_character_, nrow(families))
  }
}

# The authorisation reading of design 3.3.1: whether the reference was willing
# to clear this record, whatever the structural condition then did with it. An
# ref_check table keeps the two clauses apart -- genetic or ref_check clearances in
# `assignment_ready`, the caller's explicit external trust in
# `external_authorised` -- because a `1P+0O` record is held back even when the
# caller vouches for it (adjudication of 2026-10-08, Q1). The scored set reads
# this union so that the zero-reference-sibling layer stays scored (3.3.1); the label
# still reads `.non_binding_families()`.
.reference_authorised <- function(family_table) {
  # A table that already carries the frozen reading keeps it; the reference check table
  # carries the two clauses apart instead.
  if ("reference_assignment_ready" %in% names(family_table)) {
    return(family_table$reference_assignment_ready)
  }
  authorised <- family_table$assignment_ready
  if ("external_authorised" %in% names(family_table)) {
    authorised <- authorised | family_table$external_authorised
  }
  authorised
}

# Design section 3.3.1 / 4.6.3: which registered families may not carry a
# `family_id` in this run.
#
# A `1P+0O` record never binds, whatever the reference was told to trust: with
# one parent and no offspring evidence of its own, its full-sib model and the
# corresponding half-sib model are the same by construction (4.6 / 4.9), and
# external trust cannot lift a structural identity.
#
# A `2P+0O` record binds only where the reference already authorised it: the
# reference check's own verdict, the unchecked route's blanket trust, or
# `allow_unverified_parents = TRUE` (6.3.1, EXTERNAL_TRUST_ONLY /
# PASS_UNVERIFIED). That authorisation is the caller's explicit external trust,
# not sibswift's own genetic verification -- which is why such a family is still
# published as a research candidate while the run is allowed to write its
# label. Cohort membership on its own (a joint activation) is not an
# authorisation: it never restores the published `assignment_ready`.
#
# The composition clause covers `1P+0O` either way, so the label is the same
# whichever of the two readings the table was built under.
#
# `include_cohort` answers a different question, asked at the one gate that
# writes the joint route's *own* decision rather than the published one. That
# decision is a diagnostic -- design section 2.5 keeps the retained Static
# decision as the published one, so what the gate writes is what the cohort
# evidence alone would say. There a `2P+0O` record the cohort's own membership
# activated is reported with the label that membership would give it; only a
# `1P+0O` record is held back either way.
.non_binding_families <- function(family_table, include_cohort = FALSE) {
  composition <- .reference_composition(family_table)
  authorised <- composition == "2P+0O" &
    .reference_authorised(family_table)
  if (include_cohort && "joint_activated" %in% names(family_table)) {
    authorised <- authorised |
      (composition == "2P+0O" & family_table$joint_activated)
  }
  composition == "1P+0O" | (composition == "2P+0O" & !authorised)
}

# A family is "concluded wrong" when the reference check contradicted a recorded parent
# or isolated one side on that evidence (design 6.3).
.family_contradicted <- function(families) {
  n <- nrow(families)
  isolated <- rep(FALSE, n)
  for (field in c("isolated_sire", "isolated_dam")) {
    if (!field %in% names(families)) {
      next
    }
    value <- families[[field]]
    value[is.na(value)] <- FALSE
    isolated <- isolated | value
  }
  parent_status <- if ("parent_status" %in% names(families)) {
    families$parent_status
  } else {
    rep(NA_character_, n)
  }
  isolated | (!is.na(parent_status) & parent_status == "CONTRADICTED")
}

# Qualification tier (design 3.3.1) plus, for families that enter no scored
# set, the reason and the deciding field (design 6.3.1). `formal` marks the
# families this table's side may bind a `family_id` for; `research` marks the
# zero-reference-sibling families, which are scored and diagnosed whether or not they may
# bind. The tier is decided by composition and therefore overrides `formal`: a
# `2P+0O` record the caller authorised still reads as a research candidate,
# because the tier records what the genotype evidence says. Read
# `assignment_ready` for what the run was allowed to do, not this column.
.qualification <- function(families, formal, research, scoring_parent_n) {
  n <- nrow(families)
  composition <- .reference_composition(families)
  status <- if ("status" %in% names(families)) {
    families$status
  } else {
    rep(NA_character_, n)
  }
  tier <- rep("EXCLUDED", n)
  tier[formal] <- "FORMAL"
  tier[research & composition == "2P+0O"] <- "RESEARCH_CANDIDATE"
  tier[research & composition == "1P+0O"] <- "PARENT_OFFSPRING_EVIDENCE"

  reason <- rep("", n)
  basis <- rep("", n)
  excluded <- tier == "EXCLUDED"
  contradicted <- .family_contradicted(families)
  resolved <- rep(FALSE, n)
  for (entry in list(
    list(flag = excluded & contradicted, reason = "contradicted_reference_record", basis = "parent_status"),
    list(flag = excluded & !contradicted & status == "FAIL", reason = "check_fail", basis = "status"),
    list(flag = excluded & !contradicted & status == "AMBIGUOUS", reason = "check_ambiguous", basis = "status"),
    list(
      flag = excluded & !contradicted & !status %in% c("FAIL", "AMBIGUOUS") & scoring_parent_n == 0L,
      reason = "no_parent_evidence",
      basis = "reference_composition"
    )
  )) {
    selected <- entry$flag & !resolved
    reason[selected] <- entry$reason
    basis[selected] <- entry$basis
    resolved <- resolved | entry$flag
  }
  remaining <- excluded & !resolved
  reason[remaining] <- "insufficient_information"
  basis[remaining] <- "status"
  list(tier = tier, reason = reason, basis = basis)
}

.parent_equivalence <- function(parent_entries, family_ids) {
  group <- seq_along(family_ids)
  if (length(family_ids) >= 2L) {
    for (left in seq_len(length(family_ids) - 1L)) {
      for (right in seq.int(left + 1L, length(family_ids))) {
        if (.same_parent_pair(
          parent_entries[[family_ids[[left]]]],
          parent_entries[[family_ids[[right]]]]
        )) {
          old_group <- group[[right]]
          new_group <- min(group[[left]], group[[right]])
          group[group == old_group | group == group[[left]]] <- new_group
        }
      }
    }
  }
  unique_group <- unique(group)
  group_id <- stats::setNames(
    paste0("EQ", sprintf("%03d", seq_along(unique_group))),
    unique_group
  )
  equivalence_id <- unname(group_id[as.character(group)])
  equivalence_set <- vapply(seq_along(family_ids), function(ii) {
    paste(sort(family_ids[group == group[[ii]]]), collapse = "|")
  }, character(1))
  group_size <- vapply(group, function(value) sum(group == value), integer(1))
  data.frame(
    family_id = family_ids,
    equivalence_id = equivalence_id,
    equivalence_set = equivalence_set,
    family_identifiable = group_size == 1L,
    stringsAsFactors = FALSE
  )
}

.same_parent_pair <- function(left, right) {
  if (.known_parent_count(left) < 2L || .known_parent_count(right) < 2L) {
    return(FALSE)
  }
  same_ids <- (
    identical(left$sire_id, right$sire_id) &&
      identical(left$dam_id, right$dam_id)
  ) || (
    identical(left$sire_id, right$dam_id) &&
      identical(left$dam_id, right$sire_id)
  )
  if (same_ids) {
    return(TRUE)
  }
  direct <- .same_genotype(left$sire_geno, right$sire_geno) &&
    .same_genotype(left$dam_geno, right$dam_geno)
  swapped <- .same_genotype(left$sire_geno, right$dam_geno) &&
    .same_genotype(left$dam_geno, right$sire_geno)
  direct || swapped
}

.same_genotype <- function(left, right) {
  if (is.null(left) || is.null(right) || length(left) != length(right)) {
    return(FALSE)
  }
  identical(as.numeric(left), as.numeric(right))
}

.validate_reference_check <- function(reference_check, genotype,
                                           parents, ref_sibs) {
  if (!inherits(reference_check, "sibswift_reference_check")) {
    cli::cli_abort("`reference_check` must inherit from `sibswift_reference_check`.")
  }
  required <- c(
    "families", "bundles", "checked_ref_sibs", "checked_parents", "population_af",
    "error_rate", "background_metadata", "contract", "params"
  )
  valid_metadata <- all(
    c("frequency_source", "sample_ids") %in%
      names(reference_check$background_metadata)
  )
  valid_contract <- all(c(
    "marker_ids", "family_ids", "parent_ids", "ref_sib_ids",
    "parent_map", "ref_sib_map", "reference_genotype"
  ) %in% names(reference_check$contract))
  valid_params <- all(c(
    "ref_sib_contamination",
    "tau_bundle_bf",
    "max_bundle_states"
  ) %in% names(reference_check$params)) &&
    reference_check$params$model %in% c(
      "reference_bundle_check_v2",
      "reference_bundle_check_v3"
    )
  valid_structure <- all(required %in% names(reference_check)) &&
    valid_metadata && valid_contract && valid_params
  if (!valid_structure) {
    cli::cli_abort("`reference_check` does not satisfy the current frozen ref_check contract.")
  }
  # Frozen contract (2026-09-24): an old object that declares candidate parents
  # but does not record their IDs cannot run the test intersection guard; on
  # error, fail conservatively and require the reference check to be rerun, never let it
  # through unnoticed.
  if (isTRUE(reference_check$params$candidate_parents_used) &&
    is.null(reference_check$contract$candidate_parent_ids)) {
    cli::cli_abort(c(
      "`reference_check` declares candidate parents but does not record their IDs.",
      "i" = "Re-run `sibswift_check_references()` with the current version to freeze candidate parent IDs."
    ))
  }
  if (!identical(reference_check$contract$marker_ids, colnames(genotype))) {
    cli::cli_abort("`reference_check` marker IDs do not match `genotype` exactly.")
  }
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  if (!identical(reference_check$contract$family_ids, family_ids)) {
    cli::cli_abort("`reference_check` family IDs do not match the supplied reference records.")
  }
  valid_marker_params <- length(reference_check$population_af) == ncol(genotype) &&
    length(reference_check$error_rate) == ncol(genotype)
  if (!valid_marker_params) {
    cli::cli_abort("`reference_check` marker-level parameters have invalid lengths.")
  }
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  if (!identical(reference_check$contract$parent_ids, .parent_ids(parent_entries))) {
    cli::cli_abort("`reference_check` parent IDs do not match the supplied parent records.")
  }
  if (!identical(reference_check$contract$ref_sib_ids, ref_sib_table$individual_id)) {
    cli::cli_abort("`reference_check` reference-sibling IDs do not match the supplied reference-sibling records.")
  }
  if (!identical(reference_check$contract$parent_map, .parent_map(parent_entries))) {
    cli::cli_abort("`reference_check` parent-family mapping does not match the supplied parent records.")
  }
  current_ref_sib_map <- as.data.frame(
    ref_sib_table[, c("individual_id", "family_id", "weight"), drop = FALSE],
    stringsAsFactors = FALSE
  )
  if (!identical(reference_check$contract$ref_sib_map, current_ref_sib_map)) {
    cli::cli_abort(paste(
      "`reference_check` reference-sibling-family mapping does not match",
      "the supplied reference-sibling records."
    ))
  }
  reference_ids <- rownames(reference_check$contract$reference_genotype)
  if (!identical(
    reference_check$contract$reference_genotype,
    genotype[reference_ids, , drop = FALSE]
  )) {
    cli::cli_abort("`reference_check` reference genotypes do not match `genotype`.")
  }
  invisible(TRUE)
}
