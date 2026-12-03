# Small utilities and fixtures shared by the in-package H3 tests.
#
# The extended development proof matrix is excluded from the source package, so
# installed-package tests and coverage runs cannot read it. Each in-package test
# therefore uses this minimal implementation and compares structural identity,
# `identical(num.eq = FALSE, single.NA = FALSE)` and raw bytes. These utilities
# serve routine regression only.

# Resolve the shared package-name helper from the test environment. This file
# is linted independently from helper-package.R, so the lookup keeps the
# dependency explicit without duplicating the helper.
h3_test_pkg_name <- function() {
  get("test_pkg_name", envir = environment(), mode = "function")()
}

# A normal installation always compiles this entry (`src/` registers the
# `.Call`, and `DESCRIPTION` does not make it optional). So this does not end in
# a skip: failing to compile means the build is broken and must go red.
h3_test_kernel <- function() {
  if (!is.loaded("h3_primitive_cpp", PACKAGE = h3_test_pkg_name())) {
    testthat::fail("the H3 kernel is not compiled in; the primitives are unproven")
  }
  invisible(TRUE)
}

h3_test_bytes <- function(x) {
  if (is.double(x)) {
    return(writeBin(as.vector(x), raw(), size = 8L))
  }
  if (is.integer(x)) {
    return(writeBin(as.vector(x), raw(), size = 4L))
  }
  if (is.logical(x)) {
    return(writeBin(as.integer(x), raw(), size = 4L))
  }
  serialize(x, NULL)
}

# Three-level comparison: returns NULL when they match, otherwise the text of
# the first difference found.
h3_test_difference <- function(reference, candidate) {
  if (typeof(reference) != typeof(candidate)) {
    return(paste0("type: ", typeof(reference), " vs ", typeof(candidate)))
  }
  if (!identical(attributes(reference), attributes(candidate))) {
    return("attributes differ")
  }
  if (length(reference) != length(candidate)) {
    return(paste0("length: ", length(reference), " vs ", length(candidate)))
  }
  # The cache snapshot is a list, and `as.numeric()` does not apply at this
  # level; lists are compared item by item recursively, with keys and blocks
  # following the same three-layer criterion.
  if (is.list(reference)) {
    for (position in seq_along(reference)) {
      difference <- h3_test_difference(
        reference[[position]], candidate[[position]]
      )
      if (!is.null(difference)) {
        return(paste0("element ", position, ": ", difference))
      }
    }
    return(NULL)
  }
  ref_values <- as.numeric(reference)
  cand_values <- as.numeric(candidate)
  if (!identical(ref_values, cand_values, num.eq = FALSE,
                 single.NA = FALSE)) {
    first <- which(!mapply(identical, ref_values, cand_values,
                           MoreArgs = list(num.eq = FALSE,
                                           single.NA = FALSE)))[1L]
    return(paste0("value at ", first, ": ",
                  sprintf("%.21g", ref_values[[first]]), " vs ",
                  sprintf("%.21g", cand_values[[first]])))
  }
  if (!identical(h3_test_bytes(reference), h3_test_bytes(candidate))) {
    return("raw bytes differ")
  }
  NULL
}

expect_h3_same <- function(reference, candidate) {
  difference <- h3_test_difference(reference, candidate)
  if (!is.null(difference)) {
    testthat::fail(difference)
  }
  testthat::succeed()
}

# The nine fields of the build output: the three-layer comparison walks each
# one. Field order is itself part of the contract, so compare names first and
# then contents.
h3_test_model_difference <- function(reference, candidate) {
  if (!identical(names(reference), names(candidate))) {
    return(paste0("field names: ", paste(names(reference), collapse = ","),
                  " vs ", paste(names(candidate), collapse = ",")))
  }
  for (name in names(reference)) {
    difference <- h3_test_difference(reference[[name]], candidate[[name]])
    if (!is.null(difference)) {
      return(paste0(name, ": ", difference))
    }
  }
  NULL
}

expect_h3_model_same <- function(reference, candidate) {
  difference <- h3_test_model_difference(reference, candidate)
  if (!is.null(difference)) {
    testthat::fail(difference)
  }
  testthat::succeed()
}

# Dispatch is static: the symbol is loaded and the build is floating-point
# safe. Numerical comparisons live in the tests, not in this predicate.
h3_test_qualified <- function() {
  isTRUE(.h3_compile_fp_safe()) &&
    is.loaded("h3_family_model_cpp", PACKAGE = h3_test_pkg_name())
}

# Standard target platforms must run the kernel. A missing symbol or an unsafe
# build is an acceptance failure, not a skip.
h3_test_require <- function() {
  if (!h3_test_qualified()) {
    testthat::fail(
      "the H3 kernel must be loaded and built with safe floating point"
    )
  }
  invisible(TRUE)
}

# T3 inputs are taken from the fixed cycling table that wraps when it runs out
# and do not call a random-number generator. The shape matches
# `benchmarks/h3_fixtures_model.R`, at a smaller size for routine regression.
h3_test_cycle <- function(table, position) {
  table[((position - 1L) %% length(table)) + 1L]
}

h3_test_fixture <- function(n_family = 2L, n_marker = 3L,
                            structure = "two_parent", n_ref_sib = 2L) {
  marker_ids <- paste0("m", seq_len(n_marker))
  family_ids <- paste0("F", seq_len(n_family))
  ref_sib_owner <- if (n_ref_sib > 0L) {
    ((seq_len(n_ref_sib) - 1L) %% n_family) + 1L
  } else {
    integer(0)
  }

  ids <- character(0)
  for (family in seq_len(n_family)) {
    ids <- c(ids, paste0("S", family), paste0("D", family))
    owned <- which(ref_sib_owner == family)
    if (length(owned) > 0L) {
      ids <- c(ids, paste0("A", owned))
    }
  }
  n_individual <- length(ids)
  doses <- outer(
    seq_len(n_individual), seq_len(n_marker),
    function(i, j) (i * 7 + j * 3) %% 3
  )
  storage.mode(doses) <- "integer"
  colnames(doses) <- marker_ids

  parent_entries <- lapply(seq_len(n_family), function(family) {
    sire <- paste0("S", family)
    dam <- paste0("D", family)
    entry <- list(
      family_id = family_ids[[family]],
      sire_id = sire,
      dam_id = dam,
      sire_geno = doses[match(sire, ids), ],
      dam_geno = doses[match(dam, ids), ]
    )
    switch(structure,
      "0P" = NULL,
      "sire_only" = entry[c("family_id", "sire_id", "sire_geno")],
      "dam_only" = entry[c("family_id", "dam_id", "dam_geno")],
      "two_parent" = entry
    )
  })
  names(parent_entries) <- family_ids

  # Place one missing value on the parent side: cover the branch where a
  # recorded parent has no observation at some marker.
  first <- parent_entries[[1L]]
  if (!is.null(first)) {
    side <- if (!is.null(first$sire_geno)) "sire_geno" else "dam_geno"
    parent_entries[[1L]][[side]][[1L]] <- NA_integer_
  }

  ref_sib_ids <- ids[grepl("^A", ids)]
  if (n_ref_sib > 0L) {
    ref_sib_table <- data.frame(
      family_id = family_ids[ref_sib_owner],
      individual_id = ref_sib_ids,
      weight = vapply(seq_len(n_ref_sib), function(a) {
        h3_test_cycle(c(0.7, 1, 0.25, 2, 0), a)
      }, numeric(1L)),
      stringsAsFactors = FALSE
    )
    ref_sib_geno <- doses[match(ref_sib_ids, ids), , drop = FALSE]
    rownames(ref_sib_geno) <- NULL
    for (a in seq_len(n_ref_sib)) {
      if (h3_test_cycle(c(TRUE, FALSE, FALSE, FALSE, TRUE), a)) {
        ref_sib_geno[a, ((a - 1L) %% n_marker) + 1L] <- NA_integer_
      }
    }
  } else {
    ref_sib_table <- data.frame(
      family_id = character(0),
      individual_id = character(0),
      weight = numeric(0),
      stringsAsFactors = FALSE
    )
    ref_sib_geno <- matrix(integer(0), nrow = 0L, ncol = n_marker)
  }
  attr(ref_sib_table, "geno") <- ref_sib_geno

  af_cycle <- c(0.2, 0.5, 0.05, 0.8, 0.35, 0.6, 0.1)
  error_cycle <- c(0.001, 0.01, 0.05)
  list(
    genotype = doses,
    family_ids = family_ids,
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    population_af = vapply(seq_len(n_marker), function(j) {
      h3_test_cycle(af_cycle, j)
    }, numeric(1L)),
    error_rate = vapply(seq_len(n_marker), function(j) {
      h3_test_cycle(error_cycle, j)
    }, numeric(1L)),
    ref_sib_contamination = 0.03
  )
}

h3_test_cache <- function() .static_cache_new()

# One build. `backend = NULL` means leave the option untouched, used to test the
# default value; each run clears the counter first so that "did this run use the
# kernel" is this call's own reading.
h3_test_build <- function(fixture, backend = NULL, cache = NULL,
                          family_ids = NULL, family_index = NULL,
                          return_log_state = TRUE,
                          return_conflict_probability = TRUE,
                          reset = TRUE) {
  if (!is.null(backend)) {
    old <- options(sibswift.h3_family_model = backend)
    on.exit(options(old), add = TRUE)
  }
  if (isTRUE(reset)) .h3_reset()
  model <- .build_family_models(
    genotype = fixture$genotype,
    parent_entries = fixture$parent_entries,
    ref_sib_table = fixture$ref_sib_table,
    family_ids = if (is.null(family_ids)) fixture$family_ids else family_ids,
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    ref_sib_contamination = fixture$ref_sib_contamination,
    return_log_state = return_log_state,
    static_cache = cache,
    static_family_axis = if (is.null(family_index)) NULL else fixture$family_ids,
    static_family_index = family_index,
    return_conflict_probability = return_conflict_probability
  )
  list(model = model, status = .h3_status())
}

# The third run needs one family's key to go stale: change its parent record so
# the cell "the cache is valid overall but an individual family must be
# recomputed" actually occurs. The `0P` structure has no record to change, so
# the caller changes the frequency instead.
h3_test_change_parent <- function(fixture, family_id) {
  entries <- fixture$parent_entries
  entry <- entries[[family_id]]
  if (is.null(entry)) {
    return(list(parent_entries = entries, changed = FALSE))
  }
  side <- if (!is.null(entry$sire_geno)) "sire_geno" else "dam_geno"
  value <- entry[[side]]
  last <- length(value)
  value[[last]] <- if (is.na(value[[last]])) 1L else (value[[last]] + 1L) %% 3L
  entry[[side]] <- value
  entries[[family_id]] <- entry
  list(parent_entries = entries, changed = TRUE)
}

# Change the allele frequency of one marker: the base block's global key and
# the reference-sibling table key change together, and the next build recomputes the whole
# block.
h3_test_change_frequency <- function(fixture) {
  af <- fixture$population_af
  last <- length(af)
  value <- af[[last]]
  af[[last]] <- if (value >= 0.5) value - 0.1 else value + 0.1
  af
}
