testthat::skip_on_cran()
# ============================================================================
# test-ref_check-permutation.R — Opt-in application of unambiguous cross-family
# reference-sibling-label permutations (default: diagnose only, never rewrite)
# ============================================================================

.make_ref_sib_label_swap <- function(seed = 8117) {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = seed
  ))
  parents <- sim$parents
  parents$dam_id <- NA_character_
  ref_sibs <- sim$ref_sibs
  swap_families <- sort(unique(ref_sibs$family_id))[1:2]
  first <- which(ref_sibs$family_id == swap_families[[1L]])
  second <- which(ref_sibs$family_id == swap_families[[2L]])
  ref_sibs$family_id[c(first, second)] <-
    c(ref_sibs$family_id[second], ref_sibs$family_id[first])
  list(
    genotype = sim$genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    swap_families = swap_families,
    true_labels = sim$true_labels
  )
}

test_that("default mode diagnoses a reference-sibling-label swap without applying it", {
  case <- .make_ref_sib_label_swap()
  ref_check <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20
  ))
  rows <- ref_check$families[
    ref_check$families$family_id %in% case$swap_families, ,
    drop = FALSE
  ]

  expect_false(ref_check$permutation_applied)
  expect_null(ref_check$permutation_map)
  expect_null(ref_check$ref_sibs_original)
  expect_false(ref_check$params$apply_permutation)
  expect_true(all(
    rows$component_repair_options == "REF_SIB_LABEL_PERMUTATION"
  ))
  expect_false(any(rows$cross_family_component_ambiguity))
  expect_length(unique(rows$component_ambiguity_id), 1L)
  expect_false(any(rows$assignment_ready))
  expect_false(any(ref_check$checked_ref_sibs$family_id %in% case$swap_families))

  explicit_false <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20,
    apply_permutation = FALSE
  ))
  expect_identical(ref_check, explicit_false)
})

test_that("opt-in applies an unambiguous two-family reference-sibling-label permutation", {
  case <- .make_ref_sib_label_swap()
  ref_sibs_before <- case$ref_sibs
  applied <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20,
    apply_permutation = TRUE
  ))
  default <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20
  ))
  swap_families <- case$swap_families

  expect_true(applied$permutation_applied)
  expect_true(applied$params$apply_permutation)

  map <- applied$permutation_map
  swapped_ids <- case$ref_sibs$individual_id[
    case$ref_sibs$family_id %in% swap_families
  ]
  expect_equal(sort(map$individual_id), sort(swapped_ids))
  expect_equal(
    map$from_family,
    case$ref_sibs$family_id[match(map$individual_id, case$ref_sibs$individual_id)]
  )
  expect_true(all(map$from_family != map$to_family))
  expect_true(all(
    map$to_family[map$from_family == swap_families[[1L]]] == swap_families[[2L]]
  ))
  expect_true(all(
    map$to_family[map$from_family == swap_families[[2L]]] == swap_families[[1L]]
  ))
  expect_true(all(is.finite(map$suggested_family_log_bf)))
  expect_true(all(map$suggested_family_log_bf > map$recorded_family_log_bf))
  expect_true(all(map$effective_marker_count >= 20L))

  rows <- applied$families[
    applied$families$family_id %in% swap_families, ,
    drop = FALSE
  ]
  expect_true(all(rows$status == "PASS"))
  expect_true(all(rows$assignment_ready))

  relabelled <- applied$checked_ref_sibs[
    applied$checked_ref_sibs$individual_id %in% swapped_ids, ,
    drop = FALSE
  ]
  expect_equal(nrow(relabelled), length(swapped_ids))
  expect_equal(
    relabelled$family_id,
    map$to_family[match(relabelled$individual_id, map$individual_id)]
  )
  original <- applied$ref_sibs_original
  expect_s3_class(original, "sibswift_ref_sibs")
  expect_equal(
    original$family_id[match(swapped_ids, original$individual_id)],
    map$from_family[match(swapped_ids, map$individual_id)]
  )

  expect_identical(case$ref_sibs, ref_sibs_before)
  expect_identical(applied$contract$ref_sib_map, default$contract$ref_sib_map)
  expect_true(suppressMessages(.validate_reference_check(
    applied,
    case$genotype,
    case$parents,
    case$ref_sibs
  )))

  unaffected <- applied$families[
    !applied$families$family_id %in% swap_families, ,
    drop = FALSE
  ]
  expect_true(all(unaffected$assignment_ready))
})

test_that("apply_permutation is validated as a flag", {
  case <- .make_ref_sib_label_swap()
  expect_error(
    suppressMessages(check_reference_records(
      case$genotype,
      case$parents,
      case$ref_sibs,
      min_effective_markers = 20,
      apply_permutation = NA
    )),
    "apply_permutation"
  )
})

test_that("opt-in does not apply when reference-sibling and parent permutations are equivalent", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8113
  ))
  ref_sibs <- sim$ref_sibs
  ref_sibs$family_id[1:2] <- rev(ref_sibs$family_id[1:2])
  ref_check <- suppressMessages(check_reference_records(
    sim$genotype,
    sim$parents,
    ref_sibs,
    min_effective_markers = 20,
    apply_permutation = TRUE
  ))
  affected <- sim$parents$family_id[1:2]
  rows <- ref_check$families[ref_check$families$family_id %in% affected, , drop = FALSE]

  expect_false(ref_check$permutation_applied)
  expect_null(ref_check$permutation_map)
  expect_null(ref_check$ref_sibs_original)
  expect_true(all(
    rows$component_repair_options ==
      "REF_SIB_LABEL_PERMUTATION|PARENT_RECORD_PERMUTATION"
  ))
  expect_true(all(rows$cross_family_component_ambiguity))
  expect_true(all(rows$status == "AMBIGUOUS"))
  expect_false(any(rows$assignment_ready))
})

test_that("opt-in does not apply a three-family reference-sibling-only tangle", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 400,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8118
  ))
  parents <- sim$parents
  parents$dam_id <- NA_character_
  ref_sibs <- sim$ref_sibs
  families <- sort(unique(ref_sibs$family_id))
  ref_sibs$family_id <- vapply(
    ref_sibs$family_id,
    function(family) {
      if (family == families[[1L]]) {
        families[[2L]]
      } else if (family == families[[2L]]) {
        families[[3L]]
      } else {
        families[[1L]]
      }
    },
    character(1)
  )
  ref_check <- suppressMessages(check_reference_records(
    sim$genotype,
    parents,
    ref_sibs,
    min_effective_markers = 20,
    apply_permutation = TRUE
  ))

  expect_false(ref_check$permutation_applied)
  expect_null(ref_check$permutation_map)
  expect_true(all(
    ref_check$families$component_repair_options == "REF_SIB_LABEL_PERMUTATION"
  ))
  expect_false(any(ref_check$families$cross_family_component_ambiguity))
  expect_false(any(ref_check$families$assignment_ready))
})


test_that("a permutation-applied ref_check propagates checked labels to scoring", {
  case <- .make_ref_sib_label_swap()
  applied <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20,
    apply_permutation = TRUE
  ))
  result <- suppressMessages(assign_families(case$genotype, case$parents, case$ref_sibs, reference_check = applied,
                             control = list(min_effective_markers = 20)))

  expect_true(result$reference_check$permutation_applied)
  expect_true(result$params$permutation_applied_scoring)

  swap_test <- names(case$true_labels)[
    case$true_labels %in% case$swap_families &
      !names(case$true_labels) %in% case$ref_sibs$individual_id
  ]
  expect_length(swap_test, 6L)
  assignment <- result$assignment[
    match(swap_test, result$assignment$individual_id), ,
    drop = FALSE
  ]
  expect_equal(nrow(assignment), length(swap_test))
  expect_true(all(assignment$status == "ASSIGNED"))
  expect_identical(
    assignment$assigned_family,
    unname(case$true_labels[swap_test])
  )
})

test_that("a non-applied ref_check leaves scoring labels bitwise unchanged", {
  case <- .make_ref_sib_label_swap()
  ref_check <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20,
    apply_permutation = FALSE
  ))
  frozen <- suppressMessages(assign_families(case$genotype, case$parents, case$ref_sibs, reference_check = ref_check,
                             control = list(min_effective_markers = 20)))
  internal <- suppressMessages(assign_families(case$genotype, case$parents, case$ref_sibs, control = list(
                                 min_effective_markers = 20)))

  expect_false(frozen$params$permutation_applied_scoring)
  expect_false(internal$params$permutation_applied_scoring)
  expect_identical(frozen$assignment, internal$assignment)
  expect_identical(frozen$score_matrix, internal$score_matrix)
  expect_identical(
    frozen$conditional_score_matrix,
    internal$conditional_score_matrix
  )
  expect_identical(
    frozen$predictive_loglik_matrix,
    internal$predictive_loglik_matrix
  )
  expect_identical(frozen$topk, internal$topk)
})

test_that("a permutation-applied ref_check still rejects tampered raw reference siblings", {
  case <- .make_ref_sib_label_swap()
  applied <- suppressMessages(check_reference_records(
    case$genotype,
    case$parents,
    case$ref_sibs,
    min_effective_markers = 20,
    apply_permutation = TRUE
  ))
  tampered <- case$ref_sibs
  third_family <- setdiff(unique(tampered$family_id), case$swap_families)[[1L]]
  tampered$family_id[[1L]] <- third_family

  expect_error(
    suppressMessages(assign_families(case$genotype, case$parents, tampered, reference_check = applied,
                     control = list(min_effective_markers = 20))),
    "reference-sibling-family mapping does not match"
  )
})
