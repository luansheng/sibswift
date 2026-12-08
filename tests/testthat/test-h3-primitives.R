# Primitive proofs for H3 family-model construction: in-package daily subset.
#
# The extended development proof matrix does not run in daily tests. This file
# uses 64 single-marker tasks plus a few boundary states, comparing structural
# identity, `identical(num.eq = FALSE, single.NA = FALSE)` and raw bytes.
# Reference values always come from the real functions; no formulas are copied.
#
# This file does not read `benchmarks/`: `.Rbuildignore` excludes it from the
# source package, so it cannot be read from an installed build or under covr.
# The comparator and `h3_test_kernel()` therefore live in `helper-h3.R`, loaded
# automatically by testthat, and the three H3 test files share one criterion.

test_that("the three-layer comparison tells the discriminating cases apart", {
  negative_zero <- 1 / -Inf
  expect_false(is.null(h3_test_difference(0, negative_zero)))
  expect_false(is.null(h3_test_difference(1, 1 + .Machine$double.eps)))
  expect_false(is.null(h3_test_difference(NA_real_, NaN)))
  expect_false(is.null(h3_test_difference(
    as.numeric(matrix(1:4, 2L, 2L)),
    as.numeric(t(matrix(1:4, 2L, 2L)))
  )))
  expect_false(is.null(h3_test_difference(matrix(1, 1L, 1L), 1)))
  expect_null(h3_test_difference(c(1, 2, 3), c(1, 2, 3)))
})

test_that("P00/P06/P07/P08-P13 match the real single-marker functions", {
  h3_test_kernel()
  prior <- .hwe_probs(0.5)
  emission <- .genotype_emission(0.001)
  transmission <- .transmission_array()
  background <- as.numeric(prior %*% emission)
  static <- .static_ref_sib_fill(transmission, emission, background, 0.03)
  contamination <- 0.03
  # Negative zero is computed at run time: a `-0` in the constant pool gets
  # merged into +0.
  weights <- c(0.7, 0, 1 / -Inf, .Machine$double.eps / 2)
  ref_sibs <- c(0L, 1L, 2L, NA_integer_)

  for (sire in c(0L, 1L, 2L, NA_integer_)) {
    for (dam in c(0L, 1L, 2L, NA_integer_)) {
      parent <- list(sire_geno = sire, dam_geno = dam)
      for (k in seq_along(ref_sibs)) {
        ref_sib_geno <- matrix(ref_sibs[[k]], nrow = 1L,
                              dimnames = list(NULL, "m1"))
        ref_sib_table <- data.frame(family_id = "f1", weight = weights[[k]],
                                   stringsAsFactors = FALSE)
        ref_sib_index <- 1L

        expect_h3_same(
          .parent_observation(parent, "sire", 1L),
          .h3_primitive(1L, list(parent, "sire", 1L))[[1L]]
        )
        expect_h3_same(
          .parent_observation(parent, "dam", 1L),
          .h3_primitive(1L, list(parent, "dam", 1L))[[1L]]
        )

        base_real <- .family_marker_base(
          parent, 1L, prior, emission, background
        )
        base_cpp <- .h3_primitive(
          2L,
          list(sire, dam, prior, as.numeric(emission), background)
        )
        expect_h3_same(as.numeric(base_real$log_state), base_cpp[[1L]])
        expect_h3_same(base_real$log_background, base_cpp[[2L]])
        expect_h3_same(base_real$has_evidence, base_cpp[[3L]])

        state_static <- .family_marker_log_state(
          parent, "f1", 1L, prior, emission, transmission, ref_sib_table,
          ref_sib_geno, background, contamination,
          base = NULL, ref_sib_log_probability = static,
          ref_sib_index = ref_sib_index
        )
        state_cpp <- .h3_primitive(
          3L,
          list(as.numeric(base_real$log_state), base_real$log_background,
               base_real$has_evidence, as.numeric(static),
               as.numeric(ref_sib_geno[, 1L]), as.integer(ref_sib_index),
               weights[[k]], background)
        )
        expect_h3_same(as.numeric(state_static$log_state), state_cpp[[1L]])
        expect_h3_same(state_static$log_background, state_cpp[[2L]])
        expect_h3_same(state_static$has_evidence, state_cpp[[3L]])

        normalizer <- .log_sum_exp(state_static$log_state, "f1", "m1")
        expect_h3_same(
          normalizer,
          .h3_primitive(4L, list(as.numeric(state_static$log_state)))[[1L]]
        )
        posterior <- .normalize_log_state(state_static$log_state,
                                               "f1", "m1")
        expect_h3_same(
          as.numeric(posterior),
          .h3_primitive(5L, list(as.numeric(state_static$log_state),
                                      normalizer))
        )

        state_probability <- matrix(posterior, 3L, 3L)
        margins <- .h3_primitive(
          6L, list(as.numeric(state_probability))
        )
        expect_h3_same(as.numeric(rowSums(state_probability)), margins[[1L]])
        expect_h3_same(as.numeric(colSums(state_probability)), margins[[2L]])

        child <- vapply(seq_len(3L), function(genotype) {
          sum(state_probability * transmission[, , genotype])
        }, numeric(1))
        expect_h3_same(
          child,
          .h3_primitive(7L, list(as.numeric(state_probability),
                                      as.numeric(transmission)))
        )

        sire_margin <- as.numeric(rowSums(state_probability))
        dam_margin <- as.numeric(colSums(state_probability))
        paternal <- .partial_pc_resolved(
          sire_margin, prior, transmission, "sire"
        )
        maternal <- .partial_pc_resolved(
          dam_margin, prior, transmission, "dam"
        )
        expect_h3_same(
          paternal,
          .h3_primitive(8L, list(sire_margin, prior,
                                      as.numeric(transmission), 0L))
        )
        expect_h3_same(
          maternal,
          .h3_primitive(8L, list(dam_margin, prior,
                                      as.numeric(transmission), 1L))
        )

        expect_h3_same(
          .child_emission_product(child, emission),
          .h3_primitive(9L, list(child, as.numeric(emission)))
        )
        expect_h3_same(
          .child_emission_product(paternal, emission),
          .h3_primitive(9L, list(paternal, as.numeric(emission)))
        )
      }
    }
  }
})

test_that("P08 keeps R's NA-before-NaN max rule and reports non-finite", {
  h3_test_kernel()
  cases <- list(
    c(NA_real_, NaN, rep(0, 7)),
    c(NaN, rep(-1, 8)),
    rep(-Inf, 9),
    c(-Inf, -Inf, -Inf, -Inf, 0, -Inf, -Inf, -Inf, -Inf),
    c(rep(-700, 8), -1400)
  )
  for (state in cases) {
    reference <- tryCatch(.log_sum_exp(state, "f1", "m1"),
                          error = identity)
    kernel <- .h3_primitive(4L, list(state))
    if (inherits(reference, "error")) {
      expect_false(kernel[[2L]])
    } else {
      expect_true(kernel[[2L]])
      expect_h3_same(reference, kernel[[1L]])
    }
  }
})

# This item only checks that the kernel and R agree bitwise on margins and
# products. **It does not prove that P10/P13 can separate double from long
# double**: that needs separately constructed cases, with readings in
# `discrimination.csv` under `benchmarks/h3_proof_primitives.R`; this file does
# not repeat them.
test_that("P10 margins and the P13 product match rowSums/colSums", {
  h3_test_kernel()
  states <- list(
    matrix(c(1, 1e-17, 1e-17, 1e-17, 1, 1e-17, 1e-17, 1e-17, 1), 3L, 3L),
    matrix(c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9), 3L, 3L),
    matrix(rep(1 / 3, 9), 3L, 3L)
  )
  for (state in states) {
    margins <- .h3_primitive(6L, list(as.numeric(state)))
    expect_h3_same(as.numeric(rowSums(state)), margins[[1L]])
    expect_h3_same(as.numeric(colSums(state)), margins[[2L]])
  }
  child <- c(0.2, 0.3, 0.4)
  emission <- .genotype_emission(0.03)
  expect_h3_same(
    as.numeric(colSums(child * emission)),
    .h3_primitive(9L, list(child, as.numeric(emission)))
  )
})

# P00 boundary: the native entry accepts observed dosages 0/1/2 and the
# missing value NA. R's `as.integer()` truncation is not a dosing rule: values
# such as 2.9, -0.9, or INT_MIN must not be silently turned into a genotype.
# The kernel rejects every invalid dosage before it is converted to an index,
# while `which` outside sire/dam still returns NA without reading a genotype.
test_that("P00 keeps 0/1/2/NA and rejects every other dosage", {
  h3_test_kernel()
  valid <- list(0, 1, 2, NA_real_)
  for (value in valid) {
    parent <- list(sire_geno = c(value, 1), dam_geno = c(value, 1))
    for (side in c("sire", "dam", "other")) {
      expect_h3_same(
        .parent_observation(parent, side, 1L),
        .h3_primitive(1L, list(parent, side, 1L))[[1L]]
      )
    }
  }
  invalid <- list(
    -1, 1.5, 3, 2.9, -0.9, Inf, -Inf, NaN,
    2147483647.9, 2147483648, -2147483647.9, -2147483648
  )
  for (value in invalid) {
    parent <- list(sire_geno = c(value, 1), dam_geno = c(value, 1))
    for (side in c("sire", "dam")) {
      expect_error(
        .h3_primitive(1L, list(parent, side, 1L)),
        "dosage of 0, 1, or 2",
        info = paste("P00", side, value)
      )
    }
    expect_h3_same(NA_integer_, .h3_primitive(
      1L, list(parent, "other", 1L)
    )[[1L]])
  }
  # The whole parent record is missing: R cannot find the field, and the kernel
  # also returns NA.
  expect_h3_same(
    .parent_observation(NULL, "sire", 1L),
    .h3_primitive(1L, list(NULL, "sire", 1L))[[1L]]
  )
  # A marker out of bounds is **not** compared here: R reports "subscript out
  # of bounds" while the kernel returns NA by convention (the production kernel
  # does no validation and emits no messages). This is an intentional difference
  # recorded in the preregistration correction section; the M3 caller validates
  # against the marker count, and this test does not pretend the two sides
  # agree.
})

# The P14 threshold is passed in from R; no separate number is written here.
# When the difference exactly equals the threshold the result must be FALSE
# (strict `>`); with `has_evidence = FALSE` it short-circuits to FALSE even if
# the difference is NA; with `has_evidence = TRUE`, an NA difference while the
# other items stay under the threshold gives NA rather than FALSE.
test_that("P14 information masks mirror the evidence-state expression", {
  h3_test_kernel()
  threshold <- 64 * .Machine$double.eps
  background <- c(0.25, 0.5, 0.25)
  above <- c(0.25 + threshold, 0.5 - threshold, 0.25)
  cases <- list(
    list(evidence = TRUE, predictive = background,
         paternal = background, maternal = background),
    list(evidence = TRUE, predictive = above,
         paternal = background, maternal = background),
    list(evidence = TRUE, predictive = background,
         paternal = above, maternal = background),
    list(evidence = TRUE, predictive = background,
         paternal = background, maternal = above),
    list(evidence = TRUE, predictive = c(NA_real_, 0.5, 0.25),
         paternal = background, maternal = background),
    list(evidence = TRUE, predictive = c(NA_real_, 0.5, 0.25),
         paternal = c(NA_real_, 0.5, 0.25), maternal = background),
    list(evidence = FALSE, predictive = c(NA_real_, 0.5, 0.25),
         paternal = background, maternal = background)
  )
  for (case in cases) {
    reference_informative <- case$evidence && any(
      abs(case$predictive - background) > threshold
    )
    reference_relationship <- case$evidence && any(
      abs(case$predictive - case$paternal) > threshold |
        abs(case$predictive - case$maternal) > threshold
    )
    kernel <- .h3_primitive(
      10L,
      list(case$evidence, case$predictive, background,
           case$paternal, case$maternal, threshold)
    )
    expect_h3_same(reference_informative, kernel[[1L]])
    expect_h3_same(reference_relationship, kernel[[2L]])
  }
})

# The P15 recursion adds one double step at a time in the original marker order
# and cannot be merged into a single long-double total. The sequence has
# positive-negative cancellation, ±0 and large finite values; after `Inf - Inf`
# produces NaN, every later step carries it.
test_that("P15 record BF recurrence adds one double step at a time", {
  h3_test_kernel()
  cases <- list(
    list(initial = 0, normalizer = c(1, -1, 0.5, -0.5),
         log_background = c(0, 0, 0, 0)),
    list(initial = 1, normalizer = c(1e300, 1, 1, 1),
         log_background = c(1e300, 0, 0, 0)),
    list(initial = 0, normalizer = c(0.1, 0.2, 0.3, 0.4),
         log_background = c(0.4, 0.3, 0.2, 0.1)),
    list(initial = -0, normalizer = c(0, -0, 0, 1 / -Inf),
         log_background = c(0, 0, 0, 0)),
    list(initial = 0, normalizer = c(Inf, 1, 1),
         log_background = c(Inf, 0, 0))
  )
  for (case in cases) {
    reference <- numeric(length(case$normalizer))
    total <- case$initial
    for (i in seq_along(case$normalizer)) {
      total <- total + (case$normalizer[[i]] - case$log_background[[i]])
      reference[[i]] <- total
    }
    expect_h3_same(
      reference,
      .h3_primitive(
        11L,
        list(case$initial, case$normalizer, case$log_background)
      )
    )
  }
})

# P16 takes the P13 items outside the allowed set and runs the original
# `sum()`: when the allowed set is all TRUE the result is `+0`; when either
# parent has no observation the whole set is treated as allowed and the result
# is likewise 0.
test_that("P16 conflict probability sums the predictive mass outside the set", {
  h3_test_kernel()
  predictive <- c(0.2, 0.3, 0.5)
  grid <- array(FALSE, dim = c(3L, 3L, 3L))
  for (sire in 0:2) {
    for (dam in 0:2) {
      grid[sire + 1L, dam + 1L, ] <-
        as.logical(.compute_allowed_genotypes(sire, dam)[1L, ])
    }
  }
  full <- array(TRUE, dim = c(3L, 3L, 3L))
  empty <- array(FALSE, dim = c(3L, 3L, 3L))
  cases <- list(
    list(allowed = grid, sire = 0L, dam = 2L),
    list(allowed = full, sire = 1L, dam = 1L),
    list(allowed = empty, sire = 2L, dam = 0L),
    list(allowed = grid, sire = NA_integer_, dam = 1L),
    list(allowed = grid, sire = 1L, dam = NA_integer_),
    list(allowed = grid, sire = NA_integer_, dam = NA_integer_)
  )
  for (case in cases) {
    reference <- if (is.na(case$sire) || is.na(case$dam)) {
      sum(predictive[!rep(TRUE, 3L)])
    } else {
      sum(predictive[!case$allowed[case$sire + 1L, case$dam + 1L, ]])
    }
    expect_h3_same(
      reference,
      .h3_primitive(
        12L,
        list(predictive, as.logical(case$allowed), case$sire, case$dam)
      )
    )
  }
})

# The production call of P07 is "whole reference-sibling table + family subset index".
# Unordered, repeated or partial indices must all be bitwise identical; weights
# and the reference-sibling table correspond by row number in the whole table, not by
# position in the index.
test_that("P07 reference-sibling subset indices keep the table's row order and weights", {
  h3_test_kernel()
  prior <- c(0.25, 0.5, 0.25)
  emission <- .genotype_emission(0.2)
  transmission <- .transmission_array()
  background <- as.numeric(prior %*% emission)
  parent <- list(sire_geno = NA_integer_, dam_geno = NA_integer_)
  base <- .family_marker_base(parent, 1L, prior, emission, background)
  ref_sib_geno <- matrix(c(0L, 1L, 2L, NA_integer_), ncol = 1L,
                        dimnames = list(NULL, "m1"))
  static <- array(-(1:27) / 7, dim = c(3L, 3L, 3L))
  for (weight in list(rep(1, 4L), c(0.7, 1.5, 0, 0.25))) {
    ref_sib_table <- data.frame(family_id = rep("f1", 4L), weight = weight,
                               stringsAsFactors = FALSE)
    for (index in list(c(1L, 2L, 3L, 4L), c(4L, 3L, 2L, 1L),
                       c(2L, 4L, 1L, 3L), c(1L, 1L, 1L, 1L), c(3L))) {
      reference <- .family_marker_log_state(
        parent, "f1", 1L, prior, emission, transmission, ref_sib_table,
        ref_sib_geno, background, 0, base = base,
        ref_sib_log_probability = static, ref_sib_index = index
      )
      kernel <- .h3_primitive(
        3L,
        list(as.numeric(base$log_state), base$log_background,
             base$has_evidence, as.numeric(static),
             as.numeric(ref_sib_geno[, 1L]), as.integer(index), weight,
             background)
      )
      expect_h3_same(as.numeric(reference$log_state), kernel[[1L]])
      expect_h3_same(reference$log_background, kernel[[2L]])
      expect_h3_same(reference$has_evidence, kernel[[3L]])
    }
  }
})
