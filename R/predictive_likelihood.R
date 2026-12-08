# ============================================================================
# predictive_likelihood.R — Unified family posterior-predictive likelihood
# ============================================================================

# The scoring backend forks HERE, and the two arms never meet again (design
# section 10.5.3). `n_cores` reaches the row split of `.score_tests()` on
# the pure-R arm only; the whole-matrix compiled arm computes every row in one
# C++ call and does not enter that function at all, so on an installation with
# the compiled kernel and the default `backend = "cpp"` this stage runs in one
# lane no matter what `n_cores` says. Passing the argument is still accepted on
# that arm -- it is a stage that does not split, not an error.
.family_predictive_scores <- function(genotype, parents = NULL, ref_sibs = NULL,
                                           test_ids, error_rate = 0.01,
                                           population_af = NULL,
                                           ref_sib_contamination = 0.01,
                                           backend = c("cpp", "R"),
                                           return_model = FALSE,
                                           n_cores = 1L,
                                           request_conflict_probability = FALSE) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "posterior-predictive")
  .native_kernel_available(
    "family_predictive_scores_cpp", backend, "posterior-predictive"
  )
  if (backend == "cpp") {
    return(.predictive_scores_cpp(
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      ref_sib_contamination = ref_sib_contamination,
      return_model = return_model,
      request_conflict_probability = request_conflict_probability
    ))
  }

  .predictive_scores_r(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    ref_sib_contamination = ref_sib_contamination,
    return_model = return_model,
    n_cores = n_cores,
    request_conflict_probability = request_conflict_probability
  )
}

.predictive_scores_r <- function(genotype, parents = NULL, ref_sibs = NULL,
                                      test_ids, error_rate = 0.01,
                                      population_af = NULL,
                                      ref_sib_contamination = 0.01,
                                      return_model = FALSE,
                                      n_cores = 1L,
                                      request_conflict_probability = FALSE) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_character(test_ids, min.len = 1, any.missing = FALSE, unique = TRUE)
  checkmate::assert_number(ref_sib_contamination, lower = 0, upper = 1)

  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }

  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  if (nrow(ref_sib_table) > 0) {
    ref_sib_table <- .prepare_ref_sibs(ref_sibs, genotype)
    .validate_ref_sib_weights(ref_sib_table$weight)
  }

  mode_table <- classify_assignment_mode(genotype = genotype, parents = parents, ref_sibs = ref_sibs)
  mode_table <- mode_table[mode_table$mode != "unsupported", , drop = FALSE]
  family_ids <- mode_table$family_id
  if (length(family_ids) == 0) {
    cli::cli_abort("At least one supported family evidence source is required.")
  }

  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  background <- .prepare_background(genotype, test_ids, population_af)
  population_af <- background$population_af

  model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    return_log_state = return_model,
    return_conflict_probability = request_conflict_probability
  )
  # The model above is built once in the main process and reaches every worker
  # whole and read-only; only the test individuals are split (design §10.5.3:
  # "split individuals, never the model"). No worker rebuilds it, so no number
  # of lanes pays the assembly cost again, and background frequencies and the
  # model are not re-estimated in any lane.
  scored <- .score_tests(
    test_genotype = genotype[test_ids, , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative,
    n_cores = n_cores
  )
  alternative <- .relationship_alternative(
    full_sib_loglik = scored$predictive_loglik,
    paternal_half_sib_loglik = scored$paternal_half_sib_loglik,
    maternal_half_sib_loglik = scored$maternal_half_sib_loglik,
    unknown_loglik = scored$background_loglik
  )

  out <- list(
    log_bf_matrix = scored$log_bf,
    predictive_loglik_matrix = scored$predictive_loglik,
    paternal_half_sib_loglik_matrix = scored$paternal_half_sib_loglik,
    maternal_half_sib_loglik_matrix = scored$maternal_half_sib_loglik,
    relation_gap_matrix = alternative$relation_gap,
    relationship_alternative_loglik = alternative$alternative_loglik,
    top_alternative_relationship = alternative$relationship,
    top_alternative_family = alternative$family_id,
    background_loglik = scored$background_loglik,
    effective_marker_count = scored$effective,
    relationship_effective_marker_count = scored$relationship_effective,
    informative_marker = model$informative,
    relationship_informative_marker = model$relationship_informative,
    mode_table = mode_table,
    parent_support = stats::setNames(mode_table$n_known_parents, family_ids),
    ref_sib_support = stats::setNames(mode_table$n_ref_sibs, family_ids),
    record_log_bf = model$record_log_bf,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    background_metadata = list(
      frequency_source = background$frequency_source,
      sample_ids = background$sample_ids,
      marker_ids = colnames(genotype)
    ),
    backend_used = "R"
  )
  # Attach conditionally: a list constructor keeps the name of a NULL element,
  # which would make the R path carry `conflict_probability` even when the
  # caller did not ask for it and break the field-for-field agreement with the
  # compiled path.
  out <- .ec_probability_attach(out, model$conflict_probability)
  if (return_model) {
    out$joint_model <- model
  }
  .filter_family_scores(out)
}

# `shared_role` is checked here, once, for every caller that carries a role
# from outside the package. The family model passes the literals `"sire"` and
# `"dam"` and enters through the resolved half directly: a literal cannot match
# differently from the way `match.arg()` would resolve it, so the check is the
# same check and the arithmetic is the same arithmetic.
.partial_pc_probability <- function(shared_parent,
                                         unrelated_parent,
                                         transmission,
                                         shared_role) {
  shared_role <- match.arg(shared_role, c("sire", "dam"))
  .partial_pc_resolved(
    shared_parent = shared_parent,
    unrelated_parent = unrelated_parent,
    transmission = transmission,
    shared_role = shared_role
  )
}

# The body that does the arithmetic, for a role that has already been resolved.
# Only the two literals `"sire"` and `"dam"` are legal here. Any role that comes
# from outside the package has to enter through `.partial_pc_probability()`
# above, which is where `match.arg()` runs; the family model is the only caller
# that reaches this half directly, and it passes the literals.
.partial_pc_resolved <- function(shared_parent,
                                      unrelated_parent,
                                      transmission,
                                      shared_role) {
  state_probability <- if (shared_role == "sire") {
    outer(shared_parent, unrelated_parent)
  } else {
    outer(unrelated_parent, shared_parent)
  }
  vapply(seq_len(3L), function(genotype) {
    sum(state_probability * transmission[, , genotype])
  }, numeric(1))
}

# Observed-genotype distribution of an offspring: true-genotype probabilities
# (length 3) times the 3-by-3 emission matrix. Each column is three double
# products summed sequentially in extended precision, the same order as
# `h3_matmul()` in the native H3 kernel. A BLAS product (`%*%`) is not used:
# its accumulation follows the BLAS build and `options(matprod)`, so R and the
# native kernel would agree only while both happened to call the same routine.
.child_emission_product <- function(child, emission) {
  .colSums(child * emission, 3L, 3L)
}

.hwe_probs <- function(allele_frequency) {
  checkmate::assert_number(allele_frequency, lower = 0, upper = 1, finite = TRUE)
  as.vector(.hwe_probs_matrix(allele_frequency))
}

# Single definition of the HWE genotype probabilities; the matrix form keeps
# the per-marker kernels vectorized.
.hwe_probs_matrix <- function(allele_frequency) {
  cbind(
    (1 - allele_frequency)^2,
    2 * allele_frequency * (1 - allele_frequency),
    allele_frequency^2
  )
}

.genotype_emission_terms <- function(error_rate) {
  checkmate::assert_numeric(
    error_rate,
    lower = 0,
    upper = 1,
    finite = TRUE,
    any.missing = FALSE
  )
  if (any(error_rate >= 1)) {
    cli::cli_abort("`error_rate` must be smaller than one.")
  }
  list(correct = 1 - error_rate, miscoded = error_rate / 2)
}

.genotype_emission <- function(error_rate) {
  checkmate::assert_number(error_rate, lower = 0, upper = 1, finite = TRUE)
  terms <- .genotype_emission_terms(error_rate)
  emission <- matrix(terms$miscoded, nrow = 3L, ncol = 3L)
  diag(emission) <- terms$correct
  emission
}

.transmission_array <- function() {
  transmission <- array(0, dim = c(3L, 3L, 3L))
  for (sire in 0:2) {
    for (dam in 0:2) {
      p_sire <- sire / 2
      p_dam <- dam / 2
      transmission[sire + 1L, dam + 1L, ] <- c(
        (1 - p_sire) * (1 - p_dam),
        p_sire * (1 - p_dam) + (1 - p_sire) * p_dam,
        p_sire * p_dam
      )
    }
  }
  transmission
}

.offspring_obs_prob <- function(transmission, emission, observed) {
  probability <- matrix(0, nrow = 3L, ncol = 3L)
  for (sire in seq_len(3L)) {
    for (dam in seq_len(3L)) {
      probability[sire, dam] <- sum(
        transmission[sire, dam, ] * emission[, observed + 1L]
      )
    }
  }
  probability
}

.parent_observation <- function(parent, which, marker_index) {
  genotype <- parent[[paste0(which, "_geno")]]
  if (is.null(genotype) || is.na(genotype[[marker_index]])) {
    return(NA_integer_)
  }
  as.integer(genotype[[marker_index]])
}

.log_sum_exp <- function(log_state, family_id, marker_id) {
  maximum <- max(log_state)
  if (!is.finite(maximum)) {
    cli::cli_abort(c(
      "Family evidence has zero probability under the requested error model.",
      "x" = "Family {.val {family_id}}, marker {.val {marker_id}}.",
      "i" = "Use a non-zero genotyping error rate or inspect the family records."
    ))
  }

  maximum + log(sum(exp(log_state - maximum)))
}

.normalize_log_state <- function(log_state, family_id, marker_id) {
  exp(log_state - .log_sum_exp(log_state, family_id, marker_id))
}

.validate_ref_sib_weights <- function(weight) {
  checkmate::assert_numeric(weight, any.missing = FALSE, lower = 0)
  if (any(!is.finite(weight)) || (length(weight) > 0L && all(weight == 0))) {
    cli::cli_abort("Reference-sibling weights must be finite, non-negative, and contain at least one positive value.")
  }
  invisible(weight)
}

.prepare_background <- function(genotype, test_ids, population_af = NULL) {
  if (!is.null(population_af)) {
    return(list(
      population_af = .population_af(genotype, population_af),
      frequency_source = "user_supplied",
      sample_ids = character(0)
    ))
  }

  sample_ids <- setdiff(rownames(genotype), test_ids)
  if (length(sample_ids) == 0L) {
    cli::cli_abort(
      "`population_af` is required when no non-test reference records are available."
    )
  }
  list(
    population_af = .population_af(genotype[sample_ids, , drop = FALSE]),
    frequency_source = "reference_records_unvalidated",
    sample_ids = sample_ids
  )
}

.pair_lookup <- function(marker_ids, population_af, error_rate) {
  relationships <- c("FS", "HS", "PO", "U", "DUP")
  probability <- array(0, c(length(marker_ids), 9L, 5L),
    dimnames = list(marker_ids, NULL, relationships)
  )
  offspring <- array(0, c(length(marker_ids), 9L, 3L))
  parent_prior <- matrix(0, length(marker_ids), 3L)
  transmission <- .transmission_array()
  for (marker in seq_along(marker_ids)) {
    prior <- .hwe_probs(population_af[marker])
    emission <- .genotype_emission(error_rate[marker])
    parent_prior[marker, ] <- prior
    child <- vapply(0:2, function(observed) {
      as.numeric(.offspring_obs_prob(transmission, emission, observed))
    }, numeric(9L))
    offspring[marker, , ] <- child
    fs <- crossprod(child, as.numeric(outer(prior, prior)) * child)
    hs <- po <- matrix(0, 3L, 3L)
    for (shared in seq_len(3L)) {
      conditional <- colSums(prior * child[shared + 3L * (0:2), , drop = FALSE])
      hs <- hs + prior[shared] * outer(conditional, conditional)
      po <- po + prior[shared] * 0.5 * (
        outer(emission[shared, ], conditional) + outer(conditional, emission[shared, ]))
    }
    background <- as.numeric(prior %*% emission)
    probability[marker, , "FS"] <- as.numeric(fs)
    probability[marker, , "HS"] <- as.numeric(hs)
    probability[marker, , "PO"] <- as.numeric(po)
    probability[marker, , "U"] <- as.numeric(outer(background, background))
    probability[marker, , "DUP"] <- as.numeric(crossprod(emission, prior * emission))
  }
  # `log_offspring` / `log_parent_prior` / `log_parent_pair_prior` are
  # per-call invariants of `.sibship_state()`. That function is called
  # once per family during reconstruction (the acceptance shape n=10000 has
  # 5000 families), and the split-candidate loop multiplies that again —
  # leaving these `log()` calls inside the function body recomputes the same 27
  # log values thousands of times. This matches the existing paired
  # `probability` / `log_probability` style.
  log_offspring <- log(offspring)
  list(
    probability = probability, log_probability = log(probability),
    relationship_ids = relationships, offspring = offspring,
    log_offspring = log_offspring,
    # Slice pre-storage: `.sibship_state()` materialises an n×9 matrix with
    # `x[, , observed]` on every call (and needs `matrix()` when the first
    # dimension is 1), while the slice's shape depends only on `lookup`. Go
    # through the same `.offspring_matrix()` to keep drop semantics
    # consistent.
    log_offspring_slice = lapply(
      seq_len(3L), function(observed) .offspring_matrix(log_offspring, observed)
    ),
    parent_prior = parent_prior, log_parent_prior = log(parent_prior),
    log_parent_pair_prior = log(
      parent_prior[, rep(1:3, 3), drop = FALSE] * parent_prior[, rep(1:3, each = 3), drop = FALSE]
    ),
    population_af = population_af, error_rate = error_rate
  )
}

# `x[, , observed]` drops to a bare vector when the first dimension is 1, but
# the caller wants an n × 9 matrix; when the first dimension is > 1 the slice
# is already a matrix, and `matrix()` just copies it for nothing (3.16% in the
# profile).
.offspring_matrix <- function(x, observed) {
  if (dim(x)[1L] > 1L) x[, , observed] else matrix(x[, , observed], 1L, 9L)
}

.pair_scores_r <- function(genotype, pairs, lookup) {
  first <- genotype[pairs[, 1L], , drop = FALSE]
  second <- genotype[pairs[, 2L], , drop = FALSE]
  valid <- !is.na(first) & !is.na(second)
  observed <- first + 1L + 3L * second
  observed[!valid] <- 1L
  marker <- rep(seq_len(ncol(genotype)), each = nrow(pairs))
  score <- matrix(0, nrow(pairs), length(lookup$relationship_ids),
    dimnames = list(NULL, lookup$relationship_ids)
  )
  for (relationship in seq_along(lookup$relationship_ids)) {
    table <- matrix(lookup$log_probability[, , relationship], nrow = ncol(genotype), ncol = 9L)
    contribution <- table[cbind(marker, as.vector(observed))]
    contribution[!as.vector(valid)] <- 0
    score[, relationship] <- rowSums(matrix(contribution, nrow(pairs)))
  }
  effective <- rowSums(valid)
  score[effective == 0L, ] <- NA_real_
  list(loglik = score, effective = effective)
}

.sibship_counts <- function(genotype) {
  vapply(0:2, function(value) colSums(genotype == value, na.rm = TRUE), numeric(ncol(genotype)))
}

.rows_logsum <- function(x) {
  maximum <- do.call(pmax, lapply(seq_len(ncol(x)), function(column) x[, column]))
  usable <- is.finite(maximum)
  # When every row is usable (the normal case in reconstruction: a -Inf row
  # maximum appears only when a whole column is missing), skip
  # `x[usable, , drop = FALSE] - maximum[usable]`: with an all-TRUE logical
  # subscript, R still copies the whole n×k table first, then copies
  # `maximum[usable]` as well.
  # Bitwise equivalence: `x[TRUE, ]` and `x` have the same content, and
  # `maximum[TRUE]` and `maximum` do too, so the subtraction, `rowSums`,
  # `log`, and the outer addition are all element-wise identical; the returned
  # `maximum + log(...)` is also bitwise identical to "`rep(-Inf, n)` then
  # assign the whole segment". Isolated measurement (n_marker=1129; the
  # differences below include this change and the omitted `rep(-Inf, n)`
  # together): n×9 173.370 -> 142.555 µs, n×3 82.720 -> 58.315 µs.
  if (all(usable)) return(maximum + log(rowSums(exp(x - maximum))))
  result <- rep(-Inf, nrow(x))
  result[usable] <- maximum[usable] + log(rowSums(exp(x[usable, , drop = FALSE] - maximum[usable])))
  result
}

# `posterior = FALSE` skips the two items needed only by the posterior
# (`exp(state - marginal)` and
# `posterior[!is.finite(marginal), ] <- NA_real_`). Split candidates and
# sibship decisions read only `loglik` / `conditional`, and those are the
# hottest call paths; only `.reconstruction_predictive()` actually reads
# `posterior` (the default TRUE keeps the original contract).
.sibship_state <- function(counts, lookup, posterior = TRUE) {
  n_marker <- nrow(counts)
  log_offspring_slice <- lookup$log_offspring_slice
  # The first round no longer starts from `matrix(0, n_marker, 9L)`: `0 + term`
  # is bitwise identical to `term` (under IEEE 754, 0 + x == x, including when
  # x is -Inf / NaN; the only exception is x = -0 giving +0, and `identical()`
  # does not distinguish ±0, while downstream consumption goes only through
  # `logsumexp` and `exp`), so this saves one n×9 allocation and one n×9
  # addition. `counts[, observed]` keeps its original drop behaviour (taking a
  # column of a single-row matrix still drops to a scalar, so the broadcast
  # semantics of `term[cond, ] <- 0` are unchanged).
  count <- counts[, 1L]
  child <- log_offspring_slice[[1L]] * count
  child[count == 0, ] <- 0
  for (observed in 2:3) {
    count <- counts[, observed]
    term <- log_offspring_slice[[observed]] * count
    term[count == 0, ] <- 0
    child <- child + term
  }
  log_parent_prior <- lookup$log_parent_prior
  state <- child + lookup$log_parent_pair_prior
  marginal <- .rows_logsum(state)
  # An explicit loop replaces `vapply()`: the return value is still an
  # n_marker × 3 matrix (`vapply()`'s `numeric(n_marker)` template collects by
  # column), saving three anonymous-function calls; the four log sums are
  # bitwise unchanged, so downstream
  # `log_parent_prior + first$conditional + ...` is unaffected.
  conditional <- matrix(0, n_marker, 3L)
  for (shared in seq_len(3L)) {
    conditional[, shared] <- .rows_logsum(
      child[, shared + 3L * (0:2), drop = FALSE] + log_parent_prior
    )
  }
  if (!posterior) {
    return(list(loglik = marginal, conditional = conditional))
  }
  result <- exp(state - marginal)
  result[!is.finite(marginal), ] <- NA_real_
  list(loglik = marginal, conditional = conditional, posterior = result)
}

.sibship_split_gap <- function(first_counts, second_counts, lookup, full_loglik) {
  first <- .sibship_state(first_counts, lookup, posterior = FALSE)
  second <- .sibship_state(second_counts, lookup, posterior = FALSE)
  independent <- sum(first$loglik + second$loglik)
  shared <- sum(.rows_logsum(
    lookup$log_parent_prior + first$conditional + second$conditional
  ))
  full_loglik - max(independent, shared)
}

# D2 first batch: cluster-level merge test (MergeGap, formal design §6.5) for
# two full-sib candidate clusters A/B against the truth baseline. It reuses only
# the existing 9-state per-locus counts and `lookup`'s frequency/error prior,
# introducing no empirical score. The three competing explanations sit on the
# same log marginal likelihood scale and can be subtracted directly:
#
#   loglik_same_pair      LL_same_pair(A∪B): both clusters are full sibs of one
#                         latent parent pair
#   loglik_distinct_pairs LL_distinct_pairs(A,B): the clusters each have their
#                         own independent latent parent pair
#   loglik_shared_parent  LL_shared_parent(A,B): both clusters are full sibs
#                         sharing one untyped parent. Without sex or parent-role
#                         evidence, paternal and maternal are not distinguished;
#                         the 9-state prior is symmetric in the two parents, so
#                         sharing the father and sharing the mother give the
#                         same value.
#
#   merge_gap = LL_same_pair - max(LL_distinct_pairs, LL_shared_parent)
#
# `merge_gap` is the **sum** of per-locus log-likelihood differences, and its
# magnitude grows with the number of informative markers: two raw gaps computed
# under different informative_markers are not directly comparable, and this
# helper applies no normalisation. Whether to merge needs a decision line and
# an effective-marker rule (including a minimum informative_markers) frozen in
# advance at the workflow layer; before that freeze this value is evidence for
# the ledger, not a decision.
#
# Effective-marker rule (an algebraic identity, not an approximation): when a
# locus has no observation for a cluster, that cluster's per-state observation
# term at the locus is all 1, the conditional term reduces to
# log(sum(p_prior)) = 0, and the three explanations are then strictly equal at
# that locus (all equal the other cluster's marginal alone) and cancel in the
# gap; at a locus where neither cluster has an observation all three are 0.
# Therefore:
#   effective_markers   markers with at least one observation in A∪B (these
#                       enter the absolute likelihood);
#   informative_markers markers with at least one observation in both clusters
#                       (these actually determine the gap).
# When `informative_markers == 0` the gap is not scorable, and `merge_gap` and
# `best_alternative` return NA — consistent with the NA semantics of
# `.pair_scores_r()`; the deciding party must check that count first and
# must not read the numeric 0 as "no support either way".
#
# If any of the three log likelihoods is non-finite (for example af/error make
# some observations probability-zero under every explanation, or -Inf - -Inf
# makes the gap NaN) it is likewise not scorable: the three components are
# returned as computed for diagnosis, and `merge_gap` and `best_alternative`
# are always NA — never a NaN paired with a label.
#
# `best_alternative` records the competing explanation that attains the
# denominator's maximum: "DISTINCT_PAIRS", "SHARED_PARENT", or "TIED" when
# tied. The tie test uses the same relative floating-point tolerance as
# `.relationship_alternative()`,
# `128 * .Machine$double.eps * max(1, abs(maximum))`: when the difference
# between shared and distinct falls within tolerance it reports "TIED" and does
# not lean arbitrarily toward either class; only beyond tolerance is the
# direction labelled. This helper makes no merge/reject decision; the decision
# line and search scope belong to the workflow layer.
#
# Input contract: `first_counts` / `second_counts` must be count matrices
# produced by `.sibship_counts()` — exactly 3 columns, identical
# dimensions, no NA/NaN/Inf, non-negative integer values, and row count equal
# to `lookup`'s marker count; anything else raises an error naming the input,
# with no unannounced reordering, selection, or repair.
.cluster_merge_gap <- function(first_counts, second_counts, lookup) {
  for (argument in c("first_counts", "second_counts")) {
    counts <- if (argument == "first_counts") first_counts else second_counts
    if (!is.matrix(counts) || ncol(counts) != 3L) {
      cli::cli_abort("`{argument}` must be a matrix with exactly 3 columns.")
    }
    if (any(!is.finite(counts))) {
      cli::cli_abort("`{argument}` must not contain NA, NaN or infinite values.")
    }
    if (any(counts < 0) || any(counts != floor(counts))) {
      cli::cli_abort("`{argument}` must contain non-negative integer counts.")
    }
  }
  if (!identical(dim(first_counts), dim(second_counts))) {
    cli::cli_abort("`first_counts` and `second_counts` must have identical dimensions.")
  }
  if (nrow(first_counts) != length(lookup$population_af)) {
    cli::cli_abort("`first_counts` and `second_counts` must have one row per marker in `lookup`.")
  }
  first <- .sibship_state(first_counts, lookup, posterior = FALSE)
  second <- .sibship_state(second_counts, lookup, posterior = FALSE)
  both <- .sibship_state(first_counts + second_counts, lookup, posterior = FALSE)
  loglik_same <- sum(both$loglik)
  loglik_distinct <- sum(first$loglik) + sum(second$loglik)
  loglik_shared <- sum(.rows_logsum(
    lookup$log_parent_prior + first$conditional + second$conditional
  ))
  observed_first <- rowSums(first_counts) > 0
  observed_second <- rowSums(second_counts) > 0
  informative <- sum(observed_first & observed_second)
  gap <- loglik_same - max(loglik_distinct, loglik_shared)
  alternative <- NA_character_
  scorable <- informative > 0L &&
    all(is.finite(c(loglik_same, loglik_distinct, loglik_shared, gap)))
  if (scorable) {
    maximum <- max(loglik_distinct, loglik_shared)
    tolerance <- 128 * .Machine$double.eps * max(1, abs(maximum))
    alternative <- if (loglik_shared > loglik_distinct + tolerance) {
      "SHARED_PARENT"
    } else if (loglik_distinct > loglik_shared + tolerance) {
      "DISTINCT_PAIRS"
    } else {
      "TIED"
    }
  } else {
    gap <- NA_real_
  }
  list(
    merge_gap = gap, best_alternative = alternative,
    loglik_same_pair = loglik_same, loglik_distinct_pairs = loglik_distinct,
    loglik_shared_parent = loglik_shared,
    effective_markers = sum(observed_first | observed_second),
    informative_markers = informative
  )
}

.parent_predictive_loglik <- function(genotype, probability) {
  n_family <- dim(probability)[1L]
  n_marker <- dim(probability)[2L]
  n_test <- nrow(genotype)
  result <- matrix(NA_real_, n_test, n_family)
  # Each individual's observed markers: all-missing individuals stay NA in
  # `result` and do not enter the block loop.
  observed_rows <- vector("list", n_test)
  for (i in seq_len(n_test)) {
    markers <- which(!is.na(genotype[i, ]))
    if (!length(markers)) next
    observed_rows[[i]] <- list(markers = markers, genotype = genotype[i, markers] + 1L)
  }
  scored <- which(!vapply(observed_rows, is.null, logical(1L)))
  # Backend availability is decided **outside** `if (length(scored))`, for the
  # same reason as in `.score_tests()`.
  score_backend <- .score_backend("parent_loglik_block_cpp")
  if (length(scored)) {
    # Same style as `.score_tests()`: log the whole block once, then
    # `dim<-` the three-dimensional table into `(block, 3 * markers)` in flat
    # order and locate slices with a matrix column subset. The third subscript
    # is a scalar genotype code, so each block extracts `block × observed
    # markers` elements (not × 3).
    #
    # Do not write
    # `rowSums(matrix(log_probability_all[index], size, length(markers)))`:
    # that path first lays out `index` (two `block × markers`-long rep
    # expansions plus one equally long addition), then does an equally long
    # fancy index, and finally materialises a matrix — three large allocations
    # on the `block × markers` scale, whereas a column subset needs only
    # `length(markers)` integer indices and copies by column.
    n_genotype <- dim(probability)[3L]
    family_block <- max(1L, min(n_family, as.integer(2^20 / max(1L, n_marker))))
    if (score_backend == "cpp") {
      observed_scored <- observed_rows[scored]
      markers_list <- lapply(observed_scored, `[[`, "markers")
      genotype_list <- lapply(observed_scored, `[[`, "genotype")
    }
    for (start in seq.int(1L, n_family, by = family_block)) {
      families <- seq.int(start, min(start + family_block - 1L, n_family))
      size <- length(families)
      log_probability_all <- log(probability[families, , , drop = FALSE])
      # The flat position of three-dimensional array element
      # (family, marker, genotype) is
      # `family + size * ((marker - 1) + n_marker * (genotype - 1))`;
      # `dim<-` does not reorder elements, so the column number is
      # `marker + n_marker * (genotype - 1)`.
      dim(log_probability_all) <- c(size, n_genotype * n_marker)
      if (score_backend == "cpp") {
        result[scored, families] <- .parent_loglik_block_cpp(
          log_probability_all, markers_list, genotype_list, n_marker
        )
        next
      }
      for (i in scored) {
        item <- observed_rows[[i]]
        cols <- item$markers + n_marker * (item$genotype - 1L)
        result[i, families] <- rowSums(log_probability_all[, cols, drop = FALSE])
      }
    }
  }
  result
}

# Offspring-only reconstruction likelihoods: HWE founders, Mendelian transmission,
# genotype-error/dropout emissions and count-weighted FS/HS restrictions.
# Preserve the inherited active finite-floor convention; zero times -Inf contributes zero.
.fs_transmission <- function() {
  .transmission_array()
}
.fs_emission <- function(e, delta) {
  out <- cbind((1 - delta) * .genotype_emission(e), delta)
  dimnames(out) <- NULL
  out
}
.fs_kernels <- function(p, n, e, delta, floor_bits, codes = NULL) {
  m <- length(p)
  tiny <- 2^(-floor_bits)
  h <- .hwe_probs_matrix(p)
  tm <- .fs_transmission()
  em <- .fs_emission(e, delta)
  te <- array(0, dim = c(4, 3, 3))
  for (a in 1:3) for (b in 1:3) te[, a, b] <- as.vector(crossprod(tm[a, b, ], em))
  gie <- array(0, dim = c(m, 4, 3))
  for (a in 1:3) gie[, , a] <- h %*% t(matrix(te[, a, ], nrow = 4, ncol = 3))
  p_all <- matrix(0, m, 4)
  for (a in 1:3) p_all <- p_all + h[, a] * gie[, , a]
  lh <- log2(pmax(h, tiny))
  l_te <- log2(pmax(te, tiny))
  l_gie <- log2(pmax(gie, tiny))
  lp <- log2(pmax(p_all, tiny))
  l_gie_t <- lapply(1:3, function(a) t(matrix(l_gie[, , a], nrow = m, ncol = 4)))
  list(
    m = m, p = p, n = n, codes = codes, e = e, delta = delta, floor_bits = floor_bits, tiny = tiny, h = h,
    Tm = tm, E = em, TE = te, giE = gie, P = p_all, lh = lh, lTE = l_te, lgiE = l_gie, lp = lp, lgiEt = l_gie_t,
      cell = NA_character_
  )
}
# Per-marker genotype-code tables shared by the pure-R pair reference and the
# native pair kernel. Row a + 4 * (b - 1) of each 16 x m table holds the pair
# term for codes a and b. Every product is accumulated over latent parental
# states in a fixed order with elementwise arithmetic, never with a matrix
# product, so a pair term cannot depend on the BLAS library, its kernels, its
# thread partitions, the matrix shape or `options(matprod)`. Each step adds the
# same two factors in either code order, so the tables are symmetric.
.fs_pair_tables <- function(kern) {
  m <- kern$m
  sw <- sqrt(kern$h)
  first <- rep(1:4, times = 4L)
  second <- rep(1:4, each = 4L)
  fs <- hs <- matrix(0, 16L, m)
  for (b in 1:3) {
    for (a in 1:3) {
      v <- outer(kern$TE[, a, b], sw[, a] * sw[, b])
      fs <- fs + v[first, , drop = FALSE] * v[second, , drop = FALSE]
    }
  }
  for (a in 1:3) {
    v <- t(matrix(kern$giE[, , a], m, 4L) * sw[, a])
    hs <- hs + v[first, , drop = FALSE] * v[second, , drop = FALSE]
  }
  swap <- second + 4L * (first - 1L)
  same <- function(x) identical(x, x[swap, , drop = FALSE], num.eq = FALSE, single.NA = FALSE)
  list(
    fs = log2(pmax(fs, kern$tiny)), hs = log2(pmax(hs, kern$tiny)),
    ff = fs <= 0, hf = hs <= 0, lp = t(kern$lp), symmetric = same(fs) && same(hs)
  )
}
.fs_pair_matrices <- function(kern, idx = NULL) {
  codes <- if (is.null(idx)) kern$codes else kern$codes[idx, , drop = FALSE]
  n <- nrow(codes)
  tab <- .fs_pair_tables(kern)
  ll_fs <- matrix(0, n, n)
  ll_hs <- matrix(0, n, n)
  ll_u <- numeric(n)
  hits <- c(FS = 0L, HS = 0L)
  # Row blocks keep each index temporary at block x n. Values are gathered from
  # the marker tables, so the blocking does not affect any result bit.
  row_blocks <- split(seq_len(n), ceiling(seq_len(n) / min(n, 256L)))
  for (k in seq_len(kern$m)) {
    ck <- codes[, k]
    fs <- tab$fs[, k]
    hs <- tab$hs[, k]
    ff <- tab$ff[, k]
    hf <- tab$hf[, k]
    column <- 4L * (ck - 1L)
    for (rows in row_blocks) {
      cell <- outer(ck[rows], column, "+")
      hits[["FS"]] <- hits[["FS"]] + sum(ff[cell])
      ll_fs[rows, ] <- ll_fs[rows, ] + fs[cell]
      hits[["HS"]] <- hits[["HS"]] + sum(hf[cell])
      ll_hs[rows, ] <- ll_hs[rows, ] + hs[cell]
    }
    ll_u <- ll_u + kern$lp[k, ck]
  }
  list(llU = ll_u, llFS = ll_fs, llHS = ll_hs, floor_hits = hits)
}
.fs_counts <- function(codes, idx) {
  sub <- codes[idx, , drop = FALSE]
  m <- ncol(codes)
  out <- matrix(0, 4, m)
  for (c in 1:4) out[c, ] <- colSums(sub == c)
  out
}
# Each marker column is summed in one fixed order: four double products, then a
# sequential extended-precision column sum. No BLAS product is used, because a
# BLAS kernel can round the last columns of a block differently from the rest;
# the native split reads these values from a table keyed by the count pattern,
# so a value must not depend on its column position, the BLAS build or
# `options(matprod)`.
.fs_count_log_sum <- function(cnt, log_probability) {
  terms <- cnt * log_probability
  if (any(log_probability == -Inf, na.rm = TRUE)) {
    terms[cnt == 0 & is.infinite(log_probability) & log_probability < 0] <- 0
  }
  colSums(terms)
}
.fs_ll_hs <- function(kern, cnt) {
  m <- kern$m
  la <- matrix(0, m, 3)
  for (a in 1:3) la[, a] <- kern$lh[, a] + .fs_count_log_sum(cnt, kern$lgiEt[[a]])
  sum(.fs_logsumexp2(la))
}
.fs_ll_fs <- function(kern, cnt) {
  m <- kern$m
  la <- matrix(0, m, 9)
  for (a in 1:3) {
    for (b in 1:3) {
      la[, (a - 1L) * 3L + b] <- kern$lh[, a] + kern$lh[, b] + .fs_count_log_sum(
        cnt,
        kern$lTE[, a, b]
      )
    }
  }
  sum(.fs_logsumexp2(la))
}
.fs_log_a_family <- function(kern, cntf) {
  m <- kern$m
  out <- matrix(0, m, 3)
  for (a in 1:3) {
    la <- matrix(0, m, 3)
    for (b in 1:3) la[, b] <- kern$lh[, b] + .fs_count_log_sum(cntf, kern$lTE[, a, b])
    out[, a] <- .fs_logsumexp2(la)
  }
  out
}
.fs_ll_nested <- function(kern, log_a_list) {
  m <- kern$m
  acc <- matrix(0, m, 3)
  for (A in log_a_list) acc <- acc + A
  la <- matrix(0, m, 3)
  for (a in 1:3) la[, a] <- kern$lh[, a] + acc[, a]
  sum(.fs_logsumexp2(la))
}
.fs_single_ll <- function(kern) {
  m <- kern$m
  v <- numeric(kern$n)
  for (i in seq_len(kern$n)) v[i] <- sum(kern$lp[cbind(seq_len(m), kern$codes[i, ])])
  v
}
