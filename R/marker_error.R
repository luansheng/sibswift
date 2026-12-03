# Per-marker genotype error rate estimation from reference families.

#' Estimate per-marker genotype error rates from reference families
#'
#' Fits the per-call genotype error rate of every marker by maximum
#' likelihood over the registered reference families (genotyped parents plus
#' reference siblings accepted by the reference check), using the same latent
#' parent-pair model as assignment.
#' A first pass pools all markers to estimate a single global rate; a second
#' pass re-fits each marker with a Beta penalty centred on the global rate.
#' For assignment, ordinary markers use the pooled rate's approximate 95%
#' one-sided profile-likelihood upper bound; a marker receives its own
#' penalized rate only when it shows strong likelihood-ratio evidence of an
#' upward deviation. This two-part deployment rule prevents noisy
#' marker-wise estimates from becoming overconfident while still
#' down-weighting defective markers (assay failures, paralogous loci, null
#' alleles).
#'
#' The result is a named per-marker vector accepted directly by the
#' `error_rate` argument of [assign_families()] and [check_reference_records()].
#' Estimating the rate from the reference data replaces the guessed scalar
#' default with a self-calibrated value, and down-weights defective markers
#' instead of letting them contaminate every family score.
#'
#' Reference-sibling records are taken at face value. If mislabels are suspected, run an
#' initial reference check with a technical-replicate estimate or conservative
#' scalar rate, exclude reference siblings not supported by the reference check,
#' and then estimate marker rates;
#' otherwise a mislabelled reference sibling inflates the apparent error rate of every
#' marker.
#'
#' @param genotype Numeric matrix of dosages (individuals x markers, values
#'   0/1/2 or `NA`) containing at least all parent and reference-sibling rows.
#' @param parents Data frame with columns `family_id`, `sire_id`, `dam_id`.
#'   The ID columns must be character. Each `family_id` must be unique; a
#'   duplicate parent row is an error, not a second likelihood contribution.
#' @param ref_sibs Data frame with columns `individual_id`, `family_id`. Both ID
#'   columns must be character. `individual_id` must be unique; a duplicate
#'   reference-sibling row is an error, not a second likelihood contribution.
#'   Factor IDs are rejected rather than silently converted from factor codes.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies (the allele counted by dosage `2`), one value per marker, in
#'   `[0, 1]`. An unnamed scalar is broadcast to every marker; a named scalar
#'   is not broadcast and must name every marker or the call errors. This is
#'   not the `reference_allele` and not the folded minor-allele frequency. An
#'   exact `0` permits only dosage 0 and an exact `1` only dosage 2; a supplied
#'   value that contradicts the observed reference dosages stops with a message
#'   naming the affected markers. When `NULL`, frequencies are estimated from
#'   the reference rows (parents and reference siblings). After QC, subset by
#'   retained marker names.
#' @param prior_weight Strength of the shrinkage toward the pooled global
#'   rate, expressed as pseudo-observations of the Beta penalty. Larger
#'   values pull noisy per-marker estimates harder toward the global rate.
#' @param error_grid Increasing vector of candidate error rates in
#'   `(0, 0.5)`. The default spans 1e-5 to 0.2 on a log scale.
#' @return A list with elements:
#'   * `marker_error`: named per-marker deployment vector, ready for
#'     `error_rate =` in [assign_families()]. Ordinary markers equal
#'     `global_error_upper`; strongly supported suspect markers use their
#'     penalized estimate.
#'   * `global_error`: pooled maximum-likelihood rate.
#'   * `global_error_upper`: approximate 95% one-sided profile-likelihood
#'     upper bound used for ordinary markers.
#'   * `diagnostics`: data frame with one row per marker (`marker_id`,
#'     deployed `error_rate`, `penalized_error_rate`,
#'     `unpenalized_error_rate`, `deviation_loglik`, `n_informative`, and a
#'     `suspect` flag for markers whose own estimate beats the pooled rate by
#'     strong likelihood-ratio evidence).
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 80, n_offspring_per_family = 4,
#'   n_ref_sibs_per_family = 2, error_rate = 0.002, seed = 19
#' )
#' fit <- estimate_marker_error(sim$genotype, sim$parents, sim$ref_sibs)
#' head(fit$marker_error)
#' fit$global_error
#' @export
estimate_marker_error <- function(genotype, parents, ref_sibs,
                                       population_af = NULL,
                                       prior_weight = 50,
                                       error_grid = NULL) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_data_frame(parents)
  checkmate::assert_names(
    names(parents),
    must.include = c("family_id", "sire_id", "dam_id")
  )
  checkmate::assert_character(
    parents$family_id,
    any.missing = FALSE,
    .var.name = "parents$family_id"
  )
  checkmate::assert_character(
    parents$sire_id,
    .var.name = "parents$sire_id"
  )
  checkmate::assert_character(
    parents$dam_id,
    .var.name = "parents$dam_id"
  )
  if (any(!nzchar(parents$family_id))) {
    cli::cli_abort("`parents$family_id` must be nonblank.")
  }
  if (anyDuplicated(parents$family_id)) {
    cli::cli_abort(
      "`parents$family_id` must be unique; duplicate parent rows would be counted more than once."
    )
  }
  checkmate::assert_data_frame(ref_sibs)
  checkmate::assert_names(
    names(ref_sibs),
    must.include = c("individual_id", "family_id")
  )
  checkmate::assert_character(
    ref_sibs$individual_id,
    any.missing = FALSE,
    .var.name = "ref_sibs$individual_id"
  )
  checkmate::assert_character(
    ref_sibs$family_id,
    any.missing = FALSE,
    .var.name = "ref_sibs$family_id"
  )
  if (any(!nzchar(ref_sibs$individual_id)) ||
      any(!nzchar(ref_sibs$family_id))) {
    cli::cli_abort("Reference-sibling IDs and family IDs must be nonblank.")
  }
  if (anyDuplicated(ref_sibs$individual_id)) {
    cli::cli_abort(
      "`ref_sibs$individual_id` must be unique; duplicate reference-sibling rows would be counted more than once."
    )
  }
  checkmate::assert_number(prior_weight, lower = 1, finite = TRUE)
  if (is.null(error_grid)) {
    error_grid <- exp(seq(log(1e-5), log(0.2), length.out = 41L))
  }
  checkmate::assert_numeric(
    error_grid,
    lower = 1e-12, upper = 0.499, min.len = 3L, unique = TRUE, sorted = TRUE
  )
  if (is.null(rownames(genotype)) || is.null(colnames(genotype))) {
    cli::cli_abort("{.arg genotype} must have row and column names.")
  }
  reference_ids <- c(
    parents$sire_id,
    parents$dam_id,
    ref_sibs$individual_id
  )
  reference_ids <- unique(reference_ids[
    !is.na(reference_ids) & nzchar(reference_ids)
  ])
  missing_rows <- setdiff(reference_ids, rownames(genotype))
  if (length(missing_rows) > 0L) {
    cli::cli_abort(
      "Reference individuals absent from {.arg genotype}: {missing_rows}."
    )
  }
  unknown_ref_sib <- setdiff(ref_sibs$family_id, parents$family_id)
  if (length(unknown_ref_sib) > 0L) {
    cli::cli_abort(
      "Reference-sibling famil{?y/ies} not present in {.arg parents}: {unknown_ref_sib}."
    )
  }

  af <- .population_af(
    genotype[reference_ids, , drop = FALSE],
    population_af
  )
  if (!is.null(population_af)) {
    .marker_error_check_af(af, genotype, reference_ids)
  }
  marker_ids <- colnames(genotype)
  n_marker <- length(marker_ids)
  n_grid <- length(error_grid)

  loglik <- matrix(0, nrow = n_marker, ncol = n_grid)
  informative <- integer(n_marker)
  log_prior_sire <- log(.hwe_matrix(af))

  family_children <- split(ref_sibs$individual_id, ref_sibs$family_id)
  for (grid_index in seq_len(n_grid)) {
    rate <- error_grid[[grid_index]]
    emission <- .genotype_emission(rate)
    log_emission <- log(emission)
    transmission <- .transmission_array()
    child_obs_prob <- lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
    total <- .marker_error_pass(
      genotype = genotype,
      parents = parents,
      family_children = family_children,
      log_prior_sire = log_prior_sire,
      log_emission = log_emission,
      child_obs_prob = child_obs_prob,
      count_informative = grid_index == 1L
    )
    loglik[, grid_index] <- total$loglik
    if (grid_index == 1L) {
      informative <- total$informative
    }
  }

  pooled_loglik <- colSums(loglik)
  global_index <- which.max(pooled_loglik)
  global_error <- error_grid[[global_index]]
  profile_cutoff <- pooled_loglik[[global_index]] -
    stats::qchisq(0.90, df = 1L) / 2
  upper_candidates <- which(
    seq_len(n_grid) >= global_index & pooled_loglik >= profile_cutoff
  )
  global_upper_index <- max(upper_candidates)
  global_error_upper <- error_grid[[global_upper_index]]
  shape_one <- global_error * prior_weight
  shape_two <- (1 - global_error) * prior_weight
  penalty <- stats::dbeta(error_grid, shape_one, shape_two, log = TRUE)
  penalized_index <- max.col(sweep(loglik, 2L, penalty, "+"), ties.method = "first")
  raw_index <- max.col(loglik, ties.method = "first")

  penalized <- stats::setNames(error_grid[penalized_index], marker_ids)
  unpenalized <- stats::setNames(error_grid[raw_index], marker_ids)
  no_information <- informative == 0L
  penalized[no_information] <- global_error
  unpenalized[no_information] <- global_error

  # Evidence that a marker deviates upward from the pooled rate: likelihood
  # ratio of its own estimate against the global rate (chi-square 1 df,
  # 99.9% two-sided quantile halved to the log-likelihood scale).
  marker_rows <- seq_len(n_marker)
  deviation_lr <- loglik[cbind(marker_rows, raw_index)] -
    loglik[, global_index]
  suspect <- !no_information &
    unpenalized > global_error &
    deviation_lr >= stats::qchisq(0.999, df = 1L) / 2

  marker_error <- stats::setNames(
    rep(global_error_upper, n_marker),
    marker_ids
  )
  marker_error[suspect] <- pmax(
    global_error_upper,
    penalized[suspect]
  )

  diagnostics <- data.frame(
    marker_id = marker_ids,
    error_rate = unname(marker_error),
    penalized_error_rate = unname(penalized),
    unpenalized_error_rate = unname(unpenalized),
    deviation_loglik = deviation_lr,
    n_informative = informative,
    suspect = unname(suspect),
    stringsAsFactors = FALSE
  )

  list(
    marker_error = marker_error,
    global_error = global_error,
    global_error_upper = global_error_upper,
    diagnostics = diagnostics
  )
}

.marker_error_check_af <- function(af, genotype, reference_ids) {
  reference_geno <- genotype[reference_ids, , drop = FALSE]
  marker_ids <- colnames(genotype)
  zero_contradiction <- af == 0 &
    colSums(reference_geno > 0, na.rm = TRUE) > 0
  one_contradiction <- af == 1 &
    colSums(reference_geno < 2, na.rm = TRUE) > 0
  if (!any(zero_contradiction) && !any(one_contradiction)) {
    return(invisible(NULL))
  }
  bullets <- character(0)
  if (any(zero_contradiction)) {
    bad <- utils::head(marker_ids[zero_contradiction], 5L)
    bullets <- c(
      bullets,
      "x" = paste0(
        "`population_af = 0` allows only dosage 0, but non-zero reference ",
        "dosages occur at: ", paste(bad, collapse = ", "), "."
      )
    )
  }
  if (any(one_contradiction)) {
    bad <- utils::head(marker_ids[one_contradiction], 5L)
    bullets <- c(
      bullets,
      "x" = paste0(
        "`population_af = 1` allows only dosage 2, but reference dosages ",
        "below 2 occur at: ", paste(bad, collapse = ", "), "."
      )
    )
  }
  cli::cli_abort(c(
    "The supplied `population_af` contradicts the observed reference dosages.",
    bullets,
    "i" = "Check the dosage-allele orientation or remove these markers before estimation."
  ))
}

#' HWE genotype probabilities for a frequency vector
#'
#' @param allele_frequency Numeric vector of reference allele frequencies.
#' @return A markers x 3 matrix of genotype probabilities.
#' @keywords internal
.hwe_matrix <- function(allele_frequency) {
  cbind(
    (1 - allele_frequency)^2,
    2 * allele_frequency * (1 - allele_frequency),
    allele_frequency^2
  )
}

#' One likelihood pass over all reference families at a fixed error rate
#'
#' @param genotype Dosage matrix.
#' @param parents Parents data frame.
#' @param family_children Reference-sibling IDs split by family.
#' @param log_prior_sire Markers x 3 matrix of log HWE genotype priors.
#' @param log_emission 3 x 3 log emission matrix at the candidate rate.
#' @param child_obs_prob List over observed dosage of 3 x 3 matrices with
#'   the probability of the observation given the parental pair.
#' @param count_informative Whether to count informative observations.
#' @return List with per-marker `loglik` and `informative` counts.
#' @keywords internal
.marker_error_pass <- function(genotype, parents, family_children,
                                    log_prior_sire, log_emission,
                                    child_obs_prob, count_informative) {
  n_marker <- nrow(log_prior_sire)
  loglik <- numeric(n_marker)
  informative <- integer(n_marker)
  log_child <- lapply(child_obs_prob, log)

  base_state <- array(0, dim = c(n_marker, 3L, 3L))
  for (sire_geno in 1:3) {
    for (dam_geno in 1:3) {
      base_state[, sire_geno, dam_geno] <-
        log_prior_sire[, sire_geno] + log_prior_sire[, dam_geno]
    }
  }

  for (family_index in seq_len(nrow(parents))) {
    family_id <- parents$family_id[[family_index]]
    slab <- .family_error_slab(
      genotype = genotype,
      sire_id = parents$sire_id[[family_index]],
      dam_id = parents$dam_id[[family_index]],
      child_ids = family_children[[family_id]],
      base_state = base_state,
      log_emission = log_emission,
      log_child = log_child
    )
    observed_any <- slab$observed_any
    if (!any(observed_any)) {
      next
    }
    flat <- matrix(slab$state[observed_any, , , drop = FALSE], ncol = 9L)
    row_max <- flat[, 1L]
    for (column in 2:9) {
      row_max <- pmax(row_max, flat[, column])
    }
    loglik[observed_any] <- loglik[observed_any] +
      row_max + log(rowSums(exp(flat - row_max)))
    if (count_informative) {
      informative[observed_any] <- informative[observed_any] + 1L
    }
  }

  list(loglik = loglik, informative = informative)
}

#' Build one family's marker x parent-pair log state slab
#'
#' @param genotype Dosage matrix.
#' @param sire_id,dam_id Parent row names.
#' @param child_ids Reference-sibling row names for the family, possibly `NULL`.
#' @param base_state Markers x 3 x 3 array of log founder priors.
#' @param log_emission 3 x 3 log emission matrix.
#' @param log_child List over observed dosage of 3 x 3 log observation
#'   probability matrices given the parental pair.
#' @return List with the updated `state` slab and the `observed_any` mask.
#' @keywords internal
.family_error_slab <- function(genotype, sire_id, dam_id, child_ids,
                                    base_state, log_emission, log_child) {
  state <- base_state
  n_marker <- dim(base_state)[[1L]]
  observed_any <- rep(FALSE, n_marker)

  sire_obs <- if (.has_id(sire_id)) {
    genotype[sire_id, ]
  } else {
    rep(NA_real_, n_marker)
  }
  sire_known <- !is.na(sire_obs)
  if (any(sire_known)) {
    for (sire_geno in 1:3) {
      add <- log_emission[sire_geno, sire_obs[sire_known] + 1L]
      state[sire_known, sire_geno, ] <- state[sire_known, sire_geno, ] + add
    }
    observed_any <- observed_any | sire_known
  }
  dam_obs <- if (.has_id(dam_id)) {
    genotype[dam_id, ]
  } else {
    rep(NA_real_, n_marker)
  }
  dam_known <- !is.na(dam_obs)
  if (any(dam_known)) {
    for (dam_geno in 1:3) {
      add <- log_emission[dam_geno, dam_obs[dam_known] + 1L]
      state[dam_known, , dam_geno] <- state[dam_known, , dam_geno] + add
    }
    observed_any <- observed_any | dam_known
  }

  for (child_id in child_ids) {
    child_obs <- genotype[child_id, ]
    child_known <- !is.na(child_obs)
    if (!any(child_known)) {
      next
    }
    obs_code <- child_obs[child_known] + 1L
    for (sire_geno in 1:3) {
      for (dam_geno in 1:3) {
        value_by_obs <- c(
          log_child[[1L]][sire_geno, dam_geno],
          log_child[[2L]][sire_geno, dam_geno],
          log_child[[3L]][sire_geno, dam_geno]
        )
        state[child_known, sire_geno, dam_geno] <-
          state[child_known, sire_geno, dam_geno] + value_by_obs[obs_code]
      }
    }
    observed_any <- observed_any | child_known
  }

  list(state = state, observed_any = observed_any)
}
