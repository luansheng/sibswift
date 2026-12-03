# ============================================================================
# test-candidate-parents.R — Unit tests for the candidate parents catalog
# ============================================================================

make_candidate_genotype <- function() {
  individuals <- c("SIRE1", "DAM1", "SIRE2", "DAM2", "D00714804", "REF_SIB1")
  markers <- paste0("SNP", seq_len(10))
  geno <- outer(seq_along(individuals), seq_along(markers), `+`) %% 3L
  storage.mode(geno) <- "integer"
  dimnames(geno) <- list(individuals, markers)
  geno
}

make_role_table <- function() {
  data.frame(
    sample_id = c("SIRE1", "DAM1", "SIRE2", "DAM2", "D00714804", "REF_SIB1"),
    family_id = c("FAM001", "FAM001", "FAM002", "FAM002", "FAM003", "FAM001"),
    role = c("SIRE", "DAM", "SIRE", "DAM", "SIRE", "REF_SIB"),
    type = rep("genotyped", 6L),
    stringsAsFactors = FALSE
  )
}

parent_role_table <- function(role_table) {
  role_table[role_table$role %in% c("SIRE", "DAM"), ]
}

test_that("catalog includes role-table individuals absent from registered crosses", {
  geno <- make_candidate_genotype()
  parents <- make_registered_parents(geno)
  role_table <- make_role_table()

  candidates <- .build_candidate_parents(
    parents = parents,
    role_table = parent_role_table(role_table),
    genotype = geno
  )

  expect_s3_class(candidates, "sibswift_candidate_parents")
  expect_true("D00714804" %in% candidates$parent_id)
  expect_false("REF_SIB1" %in% candidates$parent_id)
  expect_identical(candidates$role[candidates$parent_id == "D00714804"], "SIRE")
  expect_setequal(
    candidates$parent_id,
    c("SIRE1", "DAM1", "SIRE2", "DAM2", "D00714804")
  )
})

test_that("catalog geno attribute aligns with parent_id order and markers", {
  geno <- make_candidate_genotype()
  candidates <- .build_candidate_parents(
    parents = make_registered_parents(geno),
    role_table = parent_role_table(make_role_table()),
    genotype = geno
  )

  candidate_geno <- attr(candidates, "geno")
  expect_identical(rownames(candidate_geno), candidates$parent_id)
  expect_identical(colnames(candidate_geno), colnames(geno))
  expect_identical(candidate_geno, geno[candidates$parent_id, , drop = FALSE])
})

test_that("builder deduplicates parents reused across registered crosses", {
  geno <- make_candidate_genotype()
  parents <- make_parents_object(geno, data.frame(
    family_id = c("FAM001", "FAM002"),
    sire_id = c("SIRE1", "SIRE1"),
    dam_id = c("DAM1", "DAM2"),
    stringsAsFactors = FALSE
  ))

  candidates <- .build_candidate_parents(parents = parents, genotype = geno)

  expect_identical(candidates$parent_id, c("SIRE1", "DAM1", "DAM2"))
  expect_identical(candidates$role, c("SIRE", "DAM", "DAM"))
})

test_that("builder unions role table and registered parents in stable order", {
  geno <- make_candidate_genotype()
  parents <- make_parents_object(geno, data.frame(
    family_id = "FAM001",
    sire_id = "SIRE1",
    dam_id = "DAM1",
    stringsAsFactors = FALSE
  ))
  role_table <- data.frame(
    sample_id = c("D00714804", "DAM1"),
    role = c("SIRE", "DAM"),
    stringsAsFactors = FALSE
  )

  candidates <- .build_candidate_parents(
    parents = parents,
    role_table = role_table,
    genotype = geno
  )

  expect_identical(candidates$parent_id, c("D00714804", "DAM1", "SIRE1"))
  expect_identical(candidates$role, c("SIRE", "DAM", "SIRE"))
})

test_that("builder rejects duplicated role-table IDs", {
  geno <- make_candidate_genotype()
  role_table <- data.frame(
    sample_id = c("SIRE1", "SIRE1"),
    role = c("SIRE", "SIRE"),
    stringsAsFactors = FALSE
  )

  expect_error(
    .build_candidate_parents(role_table = role_table, genotype = geno),
    "unique individual IDs"
  )
})

test_that("builder rejects candidate IDs missing from the genotype matrix", {
  geno <- make_candidate_genotype()
  role_table <- data.frame(
    sample_id = c("SIRE1", "GHOST"),
    role = c("SIRE", "DAM"),
    stringsAsFactors = FALSE
  )

  expect_error(
    .build_candidate_parents(role_table = role_table, genotype = geno),
    "not found in genotype matrix"
  )

  parents <- make_parents_object(geno, data.frame(
    family_id = "FAM001",
    sire_id = "SIRE1",
    dam_id = "DAM1",
    stringsAsFactors = FALSE
  ))
  parents$FAM001$dam_id <- "GHOST"
  expect_error(
    .build_candidate_parents(parents = parents, genotype = geno),
    "not found in genotype matrix"
  )
})

test_that("builder rejects roles outside SIRE/DAM", {
  geno <- make_candidate_genotype()
  role_table <- data.frame(
    sample_id = c("SIRE1", "REF_SIB1"),
    role = c("SIRE", "REF_SIB"),
    stringsAsFactors = FALSE
  )

  expect_error(
    .build_candidate_parents(role_table = role_table, genotype = geno),
    "SIRE.*DAM"
  )
})

test_that("builder aborts on role conflict instead of resolving silently", {
  geno <- make_candidate_genotype()
  parents <- make_parents_object(geno, data.frame(
    family_id = "FAM001",
    sire_id = "SIRE1",
    dam_id = "DAM1",
    stringsAsFactors = FALSE
  ))
  role_table <- data.frame(
    sample_id = "SIRE1",
    role = "DAM",
    stringsAsFactors = FALSE
  )

  expect_error(
    .build_candidate_parents(
      parents = parents,
      role_table = role_table,
      genotype = geno
    ),
    "Conflicting roles"
  )
})

test_that("builder requires at least one catalog source", {
  geno <- make_candidate_genotype()

  expect_error(
    .build_candidate_parents(genotype = geno),
    "parents.*role_table"
  )
})

test_that("validator rejects geno attribute with wrong marker count", {
  geno <- make_candidate_genotype()
  candidates <- .build_candidate_parents(
    role_table = parent_role_table(make_role_table()),
    genotype = geno
  )

  attr(candidates, "geno") <- attr(candidates, "geno")[, seq_len(5), drop = FALSE]
  expect_error(
    .validate_candidate_parents(candidates, n_markers = ncol(geno)),
    "one column per genotype marker"
  )
})

test_that("validator rejects geno attribute without marker column names", {
  geno <- make_candidate_genotype()
  candidates <- .build_candidate_parents(
    role_table = parent_role_table(make_role_table()),
    genotype = geno
  )

  unnamed <- attr(candidates, "geno")
  colnames(unnamed) <- NULL
  attr(candidates, "geno") <- unnamed
  expect_error(
    .validate_candidate_parents(candidates, n_markers = ncol(geno)),
    "marker IDs as column names"
  )

  named <- attr(candidates, "geno") <- geno[candidates$parent_id, , drop = FALSE]
  expect_silent(.validate_candidate_parents(candidates, n_markers = ncol(geno)))
})

test_that("validator rejects NA, empty and duplicated marker column names", {
  geno <- make_candidate_genotype()
  candidates <- .build_candidate_parents(
    role_table = parent_role_table(make_role_table()),
    genotype = geno
  )
  n_markers <- ncol(geno)

  # Change only the column names; everything else (row names, values, shape)
  # stays valid: the failure must come from the column-name rule itself
  with_marker_names <- function(marker_names) {
    broken <- candidates
    broken_geno <- attr(candidates, "geno")
    colnames(broken_geno) <- marker_names
    attr(broken, "geno") <- broken_geno
    broken
  }

  expect_silent(.validate_candidate_parents(candidates, n_markers = n_markers))

  na_names <- colnames(geno)
  na_names[3L] <- NA_character_
  expect_error(
    .validate_candidate_parents(with_marker_names(na_names), n_markers = n_markers),
    "marker IDs as column names"
  )

  empty_names <- colnames(geno)
  empty_names[3L] <- ""
  expect_error(
    .validate_candidate_parents(with_marker_names(empty_names), n_markers = n_markers),
    "marker IDs as column names"
  )

  dup_names <- colnames(geno)
  dup_names[3L] <- dup_names[2L]
  expect_error(
    .validate_candidate_parents(with_marker_names(dup_names), n_markers = n_markers),
    "marker IDs as column names"
  )

  expect_error(
    .validate_candidate_parents(with_marker_names(NULL), n_markers = n_markers),
    "marker IDs as column names"
  )
})

test_that("read_candidate_parents round-trips a role table CSV", {
  geno <- make_candidate_genotype()
  role_table <- make_role_table()

  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  write.csv(role_table, tmp, row.names = FALSE)

  candidates <- read_candidate_parents(tmp, geno)

  expect_s3_class(candidates, "sibswift_candidate_parents")
  expect_identical(candidates$parent_id, c("SIRE1", "DAM1", "SIRE2", "DAM2", "D00714804"))
  expect_identical(candidates$role, c("SIRE", "DAM", "SIRE", "DAM", "SIRE"))
  expect_identical(attr(candidates, "geno"), geno[candidates$parent_id, , drop = FALSE])

  rebuilt <- .build_candidate_parents(
    role_table = parent_role_table(role_table),
    genotype = geno
  )
  expect_identical(candidates, rebuilt)
})

test_that("read_candidate_parents accepts alternative ID column names", {
  geno <- make_candidate_genotype()
  role_table <- parent_role_table(make_role_table())

  for (id_col in c("sample_id", "individual_id", "id")) {
    dat <- role_table
    names(dat)[names(dat) == "sample_id"] <- id_col
    tmp <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp), add = TRUE)
    write.csv(dat, tmp, row.names = FALSE)

    candidates <- read_candidate_parents(tmp, geno)
    expect_identical(candidates$parent_id, parent_role_table(role_table)$sample_id)
  }
})

test_that("read_candidate_parents filters by the roles argument", {
  geno <- make_candidate_genotype()
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  write.csv(make_role_table(), tmp, row.names = FALSE)

  dams <- read_candidate_parents(tmp, geno, roles = "DAM")
  expect_identical(dams$parent_id, c("DAM1", "DAM2"))

  expect_error(
    read_candidate_parents(tmp, geno, roles = "REF_SIB"),
    "subset"
  )
})

test_that("read_candidate_parents rejects missing columns and unknown IDs", {
  geno <- make_candidate_genotype()

  no_role <- tempfile(fileext = ".csv")
  on.exit(unlink(no_role), add = TRUE)
  write.csv(data.frame(sample_id = "SIRE1"), no_role, row.names = FALSE)
  expect_error(
    read_candidate_parents(no_role, geno),
    "missing required columns"
  )

  ghost <- tempfile(fileext = ".csv")
  on.exit(unlink(ghost), add = TRUE)
  write.csv(
    data.frame(sample_id = "GHOST", role = "SIRE"),
    ghost,
    row.names = FALSE
  )
  expect_error(
    read_candidate_parents(ghost, geno),
    "not found in genotype matrix"
  )
})

test_that("candidate construction excludes unavailable registered parents", {
  geno <- make_candidate_genotype()
  parents <- make_parents_object(geno, data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("SIRE1", "SIRE2"),
    dam_id = c("DAM1", "DAM2"),
    stringsAsFactors = FALSE
  ))
  parents[[2L]]$dam_id <- NA_character_
  parents[[2L]]$dam_geno[] <- NA_real_

  candidates <- .build_candidate_parents(parents = parents, genotype = geno)
  expect_identical(candidates$parent_id, c("SIRE1", "DAM1", "SIRE2"))
  expect_false(anyNA(candidates$parent_id))
  expect_identical(rownames(attr(candidates, "geno")), candidates$parent_id)

  normalized <- .normalize_parents(parents, geno)
  expect_null(normalized[[2L]]$dam_geno)
  normalized_candidates <- .build_candidate_parents(parents = normalized, genotype = geno)
  expect_identical(normalized_candidates, candidates)
})
