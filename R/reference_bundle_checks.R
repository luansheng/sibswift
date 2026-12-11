# ============================================================================
# reference_bundle_checks.R — Parent and sibling bundle record checks
# ============================================================================
#
# Owns parent-record comparisons, parent candidate scoring rows, sibling
# bundle checks, bundle branch decisions and their status mapping. Candidate
# grids, 0P search, freeze decisions, bundle numerical models and the public
# workflow remain in their respective files.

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
  # Each candidate's index depends only on the two parents' genotype vectors:
  # encode once per individual, then reuse those encodings for the usage mask
  # and for each candidate at the point of scoring. The combination expression
  # is word for word the one used when `.candidate_from_cache()` is called on
  # its own. The combined result is used only by the current candidate and
  # discarded afterwards; the list keeps references to each individual's
  # encoding, so what stays resident is O(parents × markers), independent of
  # the number of candidate rows.
  sire_codes <- .parent_candidate_codes(
    candidates$table$sire_id, sire_pool, ncol(genotype)
  )
  dam_codes <- .parent_candidate_codes(
    candidates$table$dam_id, dam_pool, ncol(genotype)
  )
  parent_index_usage <- .parent_pair_usage( # nolint: object_usage_linter. # Optional codes validated by the callee.
    candidates$sire_genotypes,
    candidates$dam_genotypes,
    ncol(genotype),
    include_missing = TRUE,
    sire_codes = sire_codes,
    dam_codes = dam_codes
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
  n_marker <- dim(cache$contribution)[[1L]]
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
