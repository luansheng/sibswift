.ped_recon_fixture <- function() {
  membership <- data.frame(
    individual_id = c("001", "B", "C", "D", "E", "F", "G"),
    fs_group_id = c("FSG-0001", "FSG-0001", "FSG-0002", "FSG-0002", "", "", ""),
    fs_status = c("FS", "FS", "FS", "FS", "NOT_ASSERTED", "UNRESOLVED", "NOT_ASSERTED"),
    reason = c(
      "CONFIRMED_FS", "CONFIRMED_FS", "CONFIRMED_FS", "CONFIRMED_FS",
      "SINGLETON_WITHIN_BLOCK", "AMBIGUOUS", "NO_SELECTED_BLOCK"
    ),
    hs_group_id = c("HSG-0001", "HSG-0001", "HSG-0001", "HSG-0001", "HSG-0001", "", ""),
    hs_status = c("HS", "HS", "HS", "HS", "HS", "UNRESOLVED", "NOT_ASSERTED"),
    stringsAsFactors = FALSE
  )
  structure(list(
    schema_version = 1L,
    package_version = "0.6.0",
    membership = membership,
    fs_groups = data.frame(
      fs_group_id = c("FSG-0001", "FSG-0002"), n_members = c(2L, 2L),
      stringsAsFactors = FALSE
    ),
    hs_groups = data.frame(
      hs_group_id = "HSG-0001", n_members = 5L,
      stringsAsFactors = FALSE
    ),
    family_partition = data.frame(
      individual_id = c("001", "B", "C", "D", "E", "F", "G"),
      inferred_family_id = c(
        "FAM-000001", "FAM-000001", "FAM-000002", "FAM-000002",
        "FAM-000003", NA_character_, "FAM-000004"
      ),
      family_sample_size = c(2L, 2L, 2L, 2L, 1L, NA_integer_, 1L),
      evidence_status = c(
        "model_accepted_FS", "model_accepted_FS", "model_accepted_FS",
        "model_accepted_FS", "singleton_in_block", "unresolved", "singleton_unplaced"
      ),
      internal_block_id = c(
        "BLK-000001", "BLK-000001", "BLK-000001", "BLK-000001",
        "BLK-000001", NA_character_, NA_character_
      ),
      stringsAsFactors = FALSE
    ),
    pairs = NULL,
    diagnostics = list(),
    params = list()
  ), class = "sibswift_fs_reconstruction")
}

.pedigree_reference_fixture <- function(permutation = FALSE) {
  original_family <- c("F1", "F1", "F2")
  effective_family <- c("F2", "F2", "F1")
  structure(list(
    ref_sibs = data.frame(
      individual_id = c("R001", "R2", "R3"),
      recorded_family = if (permutation) effective_family else original_family,
      status = c("CONFIRMED", "MISASSIGNED", "CONFIRMED"),
      stringsAsFactors = FALSE
    ),
    parents = data.frame(
      family_id = c("F1", "F2"), status = c("SUPPORTED", "CONTRADICTED"),
      stringsAsFactors = FALSE
    ),
    families = data.frame(
      family_id = c("F1", "F2"), status = c("PASS", "EXCLUDED"),
      assignment_ready = c(TRUE, FALSE), stringsAsFactors = FALSE
    ),
    checked_ref_sibs = data.frame(
      individual_id = "R001", family_id = "F1", weight = 1,
      stringsAsFactors = FALSE
    ),
    checked_parents = data.frame(
      family_id = "F1", sire_id = "S1", dam_id = "D1",
      stringsAsFactors = FALSE
    ),
    permutation_applied = permutation,
    contract = list(
      ref_sib_map = data.frame(
        individual_id = c("R001", "R2", "R3"), family_id = original_family,
        weight = c(1, 1, 1), stringsAsFactors = FALSE
      ),
      parent_map = data.frame(
        family_id = c("F1", "F2"), sire_id = c("S1", "S2"),
        dam_id = c("D1", NA_character_), stringsAsFactors = FALSE
      ),
      permutation_applied = permutation
    )
  ), class = "sibswift_reference_check")
}

.ped_empty_ref_fixture <- function() {
  structure(list(
    ref_sibs = data.frame(
      individual_id = character(), recorded_family = character(), status = character(),
      stringsAsFactors = FALSE
    ),
    parents = data.frame(
      family_id = character(), status = character(), stringsAsFactors = FALSE
    ),
    families = data.frame(
      family_id = character(), status = character(), assignment_ready = logical(),
      stringsAsFactors = FALSE
    ),
    permutation_applied = FALSE,
    contract = list(
      ref_sib_map = data.frame(
        individual_id = character(), family_id = character(), weight = numeric(),
        stringsAsFactors = FALSE
      ),
      parent_map = data.frame(
        family_id = character(), sire_id = character(), dam_id = character(),
        stringsAsFactors = FALSE
      ),
      permutation_applied = FALSE
    )
  ), class = "sibswift_reference_check")
}

.pedigree_discovery_fixture <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      sim <- suppressMessages(simulate_sibship_data(
        n_families = 2, n_snps = 80, n_offspring_per_family = 3,
        n_ref_sibs_per_family = 2, n_unknown = 0, seed = 11
      ))
      parent_ids <- c(sim$parents$sire_id, sim$parents$dam_id)
      candidates <- .build_candidate_parents(
        role_table = data.frame(
          sample_id = parent_ids,
          role = rep(c("SIRE", "DAM"), each = nrow(sim$parents)),
          stringsAsFactors = FALSE
        ),
        genotype = sim$genotype
      )
      test_id <- grep("_OFF", rownames(sim$genotype), value = TRUE)[1]
      cached <<- discover_parent_pairs(
        sim$genotype, candidates, test_ids = test_id,
        population_af = stats::setNames(rep(0.5, ncol(sim$genotype)), colnames(sim$genotype)),
        min_effective_markers = 10, backend = "R", n_cores = 1L
      )
    }
    cached
  }
})

.ped_ref_run_fixture <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      sim <- suppressMessages(simulate_sibship_data(
        n_families = 2, n_snps = 60, n_offspring_per_family = 3,
        n_ref_sibs_per_family = 2, n_unknown = 0, seed = 11
      ))
      cached <<- list(
        sim = sim,
        fit = suppressMessages(check_reference_records(
          sim$genotype, sim$parents, sim$ref_sibs,
          min_effective_markers = 10, n_cores = 1L
        ))
      )
    }
    cached
  }
})

test_that("reconstruction without singleton families exports deterministic short FS parents", {
  fit <- .ped_recon_fixture()
  ped <- as_pedigree(fit, include_singleton_families = FALSE)

  expect_s3_class(ped, c("sibswift_pedigree", "data.frame"))
  expect_identical(names(ped)[1:8], c(
    "individual_id", "parent1_id", "parent2_id", "parent1_role", "parent2_role",
    "source_group_id", "pedigree_source", "evidence_status"
  ))
  expect_identical(ped$individual_id, fit$membership$individual_id)
  expect_identical(ped$individual_id[1], "001")
  is_fs <- ped$fs_status == "FS"
  expect_true(all(!is.na(ped$parent1_id[is_fs])))
  expect_true(all(ped$parent1_role[is_fs] == "UNKNOWN"))
  expect_true(all(ped$parent2_role[is_fs] == "UNKNOWN"))
  expect_true(all(is.na(ped$parent1_id[!is_fs])))
  expect_true(all(is.na(ped$parent2_id[!is_fs])))
  expect_true(all(is.na(ped$parent1_role[!is_fs])))
  expect_true(all(is.na(ped$source_group_id[!is_fs])))
  expect_identical(ped$evidence_status, ped$fs_status)
  expect_identical(attr(ped, "anonymous_prefix"), "P")
  expect_identical(validate_result_object(ped), ped)

  singleton <- ped$individual_id == "E"
  expect_identical(ped$hs_status[singleton], "HS")
  expect_identical(ped$source_hs_group_id[singleton], "HSG-0001")
  expect_true(is.na(ped$parent1_id[singleton]) && is.na(ped$parent2_id[singleton]))
  unresolved <- ped$individual_id == "F"
  expect_true(all(is.na(ped[unresolved, c("parent1_id", "parent2_id", "source_hs_group_id")])))

  first <- ped$parent1_id[ped$source_group_id %in% "FSG-0001"]
  second <- ped$parent1_id[ped$source_group_id %in% "FSG-0002"]
  expect_identical(unique(first), "P000001")
  expect_identical(unique(second), "P000003")
  expect_identical(unique(ped$parent2_id[is_fs]), c("P000002", "P000004"))
  expect_identical(
    sort(unique(na.omit(c(ped$parent1_id, ped$parent2_id)))),
    paste0("P", sprintf("%06d", 1:4))
  )
  expect_true(all(nchar(na.omit(c(ped$parent1_id, ped$parent2_id))) <= 15L))
  expect_identical(ped, as_pedigree(fit, include_singleton_families = FALSE))
})

test_that("anonymous parent prefixes are optional, short and collision checked", {
  fit <- .ped_recon_fixture()
  ped_a <- as_pedigree(fit, prefix = "A", include_singleton_families = FALSE)
  ped_b <- as_pedigree(fit, prefix = "B", include_singleton_families = FALSE)

  parents_a <- sort(unique(na.omit(c(ped_a$parent1_id, ped_a$parent2_id))))
  parents_b <- sort(unique(na.omit(c(ped_b$parent1_id, ped_b$parent2_id))))
  expect_identical(parents_a, paste0("A", sprintf("%06d", 1:4)))
  expect_identical(parents_b, paste0("B", sprintf("%06d", 1:4)))
  expect_length(intersect(parents_a, parents_b), 0L)
  expect_error(as_pedigree(fit, prefix = ""), "prefix")
  expect_error(as_pedigree(fit, prefix = "bad-hyphen"), "prefix")
  expect_error(as_pedigree(fit, prefix = "1234567890"), "prefix")

  collided <- fit
  collided$membership$individual_id[2] <- "P000001"
  collided$family_partition$individual_id[2] <- "P000001"
  expect_error(as_pedigree(collided), "collide")
  expect_no_error(as_pedigree(collided, prefix = "Q"))
  expect_no_error(as_pedigree(collided, prefix = "Q", include_singleton_families = FALSE))
  for (reserved in c("0", "*", "NA", "", " ")) {
    invalid <- fit
    invalid$membership$individual_id[1] <- reserved
    invalid$family_partition$individual_id[1] <- reserved
    expect_error(as_pedigree(invalid))
  }
})

test_that("candidate discovery requires explicit provisional export", {
  fit <- .pedigree_discovery_fixture()
  expect_error(as_pedigree(fit), "allow_provisional = TRUE")
  expect_error(as_pedigree(fit, allow_provisional = NA), "allow_provisional")

  ped <- as_pedigree(fit, allow_provisional = TRUE)
  expect_identical(ped$individual_id, fit$discovery$individual_id)
  expect_identical(ped$evidence_status, fit$discovery$discovery_status)
  expect_identical(ped$source_group_id, fit$discovery$candidate_id)
  expect_true(all(ped$pedigree_source == "CANDIDATE"))
  is_candidate <- ped$evidence_status == "CANDIDATE"
  expect_identical(ped$parent1_id[is_candidate], fit$discovery$sire_id[is_candidate])
  expect_identical(ped$parent2_id[is_candidate], fit$discovery$dam_id[is_candidate])
  expect_true(all(ped$parent1_role[is_candidate] == "SIRE"))
  expect_true(all(ped$parent2_role[is_candidate] == "DAM"))
  expect_identical(validate_result_object(ped), ped)
})

test_that("flagged candidates retain source status without exporting parent links", {
  fit <- .pedigree_discovery_fixture()
  flagged <- fit$discovery$discovery_status == "CANDIDATE"
  fit$discovery$clean_new_mating_candidate[flagged] <- FALSE
  fit$discovery$conflict_flag[flagged] <- TRUE
  fit$discovery$review_reason[flagged] <- "CONFLICT_EXCESS"
  selected <- match(fit$discovery$candidate_id, fit$candidates$candidate_id)
  fit$candidates$n_candidate_support[selected[flagged]] <- 0L
  fit$candidates$supporting_individual_ids[selected[flagged]] <- list(character(0))
  fit$discovery$n_candidate_support[flagged] <- 0L
  fit$discovery$cohort_supported[flagged] <- FALSE

  ped <- as_pedigree(fit, allow_provisional = TRUE)
  expect_identical(ped$evidence_status, fit$discovery$discovery_status)
  expect_true(all(is.na(ped$parent1_id[flagged])))
  expect_true(all(is.na(ped$parent2_id[flagged])))
  expect_identical(validate_result_object(fit), fit)
})

test_that("UNCERTAIN discovery retains its source key but not its leading parents", {
  fit <- .pedigree_discovery_fixture()
  fit$discovery$discovery_status[] <- "UNCERTAIN"
  fit$discovery$clean_new_mating_candidate[] <- FALSE
  selected <- match(fit$discovery$candidate_id, fit$candidates$candidate_id)
  fit$candidates$n_candidate_support[selected] <- 0L
  fit$candidates$supporting_individual_ids[selected] <- list(character(0))
  validate_result_object(fit)

  ped <- as_pedigree(fit, allow_provisional = TRUE)
  expect_true(all(ped$evidence_status == "UNCERTAIN"))
  expect_true(all(is.na(ped$parent1_id)) && all(is.na(ped$parent2_id)))
  expect_true(all(is.na(ped$parent1_role)) && all(is.na(ped$parent2_role)))
  expect_identical(ped$source_group_id, fit$discovery$candidate_id)
})

test_that("reference conversion uses original maps and preserves one-sided missing parents", {
  fit <- .pedigree_reference_fixture()
  ped <- as_pedigree(fit)

  expect_identical(ped$individual_id, fit$contract$ref_sib_map$individual_id)
  expect_identical(ped$parent1_id, c("S1", "S1", "S2"))
  expect_identical(ped$parent2_id, c("D1", "D1", NA_character_))
  expect_identical(ped$parent1_role, c("SIRE", "SIRE", "SIRE"))
  expect_identical(ped$parent2_role, c("DAM", "DAM", NA_character_))
  expect_identical(ped$ref_sib_status, fit$ref_sibs$status)
  expect_identical(ped$parent_record_status, c("SUPPORTED", "SUPPORTED", "CONTRADICTED"))
  expect_identical(ped$assignment_ready, c(TRUE, TRUE, FALSE))
  expect_true(all(ped$audit_scope == "ORIGINAL_AUDIT"))
  expect_identical(validate_result_object(ped), ped)

  filtered <- fit
  filtered$checked_ref_sibs <- filtered$checked_ref_sibs[0, , drop = FALSE]
  filtered$checked_parents <- filtered$checked_parents[0, , drop = FALSE]
  expect_identical(as_pedigree(filtered), ped)
})

test_that("permutation exports original relationships without effective audit conclusions", {
  original <- as_pedigree(.pedigree_reference_fixture(FALSE))
  permuted <- as_pedigree(.pedigree_reference_fixture(TRUE))

  expect_identical(
    permuted[c("individual_id", "parent1_id", "parent2_id", "source_group_id")],
    original[c("individual_id", "parent1_id", "parent2_id", "source_group_id")]
  )
  expect_true(all(permuted$audit_scope == "ORIGINAL_RELATIONSHIPS_ONLY"))
  expect_true(all(is.na(permuted$ref_sib_status)))
  expect_true(all(is.na(permuted$parent_record_status)))
  expect_true(all(is.na(permuted$family_check_status)))
  expect_true(all(is.na(permuted$assignment_ready)))
  expect_identical(validate_result_object(permuted), permuted)
})

test_that("a real reference check converts end to end", {
  fixture <- .ped_ref_run_fixture()
  ped <- as_pedigree(fixture$fit)

  expect_identical(ped$individual_id, fixture$sim$ref_sibs$individual_id)
  expect_identical(ped$source_group_id, fixture$sim$ref_sibs$family_id)
  expected_sire <- fixture$fit$contract$parent_map$sire_id[match(
    ped$source_group_id, fixture$fit$contract$parent_map$family_id
  )]
  expect_identical(ped$parent1_id, expected_sire)
  expect_true(all(ped$ref_sib_status == "CONFIRMED"))
  expect_true(all(ped$parent_record_status == "SUPPORTED"))
})

test_that("empty reference maps retain typed pedigree columns and CSV headers", {
  ped <- as_pedigree(.ped_empty_ref_fixture())
  expect_s3_class(ped, "sibswift_pedigree")
  expect_identical(nrow(ped), 0L)
  expect_true(all(vapply(ped[setdiff(names(ped), "assignment_ready")], is.character, logical(1))))
  expect_type(ped$assignment_ready, "logical")
  expect_identical(validate_result_object(ped), ped)

  directory <- withr::local_tempdir()
  write_result_tables(ped, directory)
  exported <- data.table::fread(
    file.path(directory, "individual_pedigree.csv"), colClasses = "character"
  )
  expect_identical(nrow(exported), 0L)
  expect_identical(names(exported), names(ped))
})

test_that("pedigree validation rejects inconsistent identifiers and parent links", {
  ped <- as_pedigree(.ped_recon_fixture())

  invalid <- ped
  invalid$individual_id[2] <- invalid$individual_id[1]
  expect_error(validate_result_object(invalid), "individual_id")

  invalid <- ped
  invalid$parent1_id[1] <- NA_character_
  expect_error(validate_result_object(invalid), "parent1")

  invalid <- ped
  invalid$parent1_id[1] <- invalid$individual_id[1]
  expect_error(validate_result_object(invalid), "own parent")

  invalid <- ped
  invalid$parent2_id[1] <- invalid$parent1_id[1]
  expect_error(validate_result_object(invalid), "must not repeat")

  invalid <- ped
  invalid$parent1_id[1] <- "0"
  expect_error(validate_result_object(invalid), "parent1")

  invalid <- ped
  attr(invalid, "source_result_class") <- NULL
  expect_error(validate_result_object(invalid), "source_result_class")

  invalid <- as_pedigree(.pedigree_reference_fixture(TRUE))
  invalid$ref_sib_status[1] <- "CONFIRMED"
  expect_error(validate_result_object(invalid), "audit_scope")
  expect_error(as_pedigree(list()), "No individual-pedigree conversion")
})

test_that("pedigree CSV uses zero only for parent IDs and round-trips explicit values", {
  ped <- as_pedigree(.ped_recon_fixture())
  directory <- withr::local_tempdir()
  paths <- write_result_tables(ped, directory)

  expect_identical(names(paths), "individual_pedigree.csv")
  expect_identical(list.files(directory), "individual_pedigree.csv")
  exported <- data.table::fread(
    unname(paths), colClasses = "character", na.strings = c("", "NA")
  )
  expect_identical(exported$individual_id[1], "001")
  for (column in c("parent1_id", "parent2_id")) {
    expected_zero <- is.na(ped[[column]])
    expect_true(all(exported[[column]][expected_zero] == "0"))
    exported[[column]][expected_zero] <- NA_character_
  }
  for (column in names(ped)) {
    expect_identical(exported[[column]], ped[[column]])
  }
  expect_error(write_result_tables(ped, directory), "overwrite = FALSE")

  invalid <- ped
  invalid$parent1_id[1] <- invalid$individual_id[1]
  other_directory <- withr::local_tempdir()
  expect_error(write_result_tables(invalid, other_directory), "own parent")
  expect_false(file.exists(file.path(other_directory, "individual_pedigree.csv")))
})

test_that("the result dictionary covers every pedigree source column", {
  dictionary <- result_dictionary()
  pedigree_dictionary <- dictionary[
    dictionary$result_class == "sibswift_pedigree" &
      dictionary$table == "individual_pedigree", ,
    drop = FALSE
  ]
  objects <- list(
    as_pedigree(.ped_recon_fixture()),
    as_pedigree(.pedigree_discovery_fixture(), allow_provisional = TRUE),
    as_pedigree(.pedigree_reference_fixture())
  )
  for (ped in objects) {
    expect_true(all(names(ped) %in% pedigree_dictionary$column))
  }
  expect_true(all(c(
    "source_hs_group_id", "ref_sib_status", "parent_record_status",
    "family_check_status", "assignment_ready"
  ) %in% pedigree_dictionary$column))
  parent_na <- pedigree_dictionary$na_meaning[
    pedigree_dictionary$column == "parent1_id"
  ]
  expect_match(parent_na, "0 in the parent columns", fixed = TRUE)
})


test_that("as_pedigree defaults to include_singleton_families = TRUE and supports legacy mode", {
  fit <- .ped_recon_fixture()
  ped <- as_pedigree(fit)
  expect_identical(attr(ped, "family_source"), "family_partition")
  expect_identical(ped, as_pedigree(fit, include_singleton_families = TRUE))
  expect_identical(ped$individual_id, fit$membership$individual_id)
  expect_identical(validate_result_object(ped), ped)

  # Six non-unresolved individuals (2+2+1+1 across 4 units) get parents.
  has_parent <- !is.na(ped$source_group_id)
  expect_identical(sum(has_parent), 6L)
  expect_true(all(is.na(ped$parent1_id[!has_parent])))
  expect_true(all(is.na(ped$source_hs_group_id[!has_parent & ped$hs_status != "HS"])))
  expect_true(all(ped$parent1_role[has_parent] == "UNKNOWN"))
  # Singletons E and G have their own distinct anonymous parents.
  e_idx <- match("E", ped$individual_id)
  g_idx <- match("G", ped$individual_id)
  expect_false(ped$parent1_id[e_idx] %in% ped$parent1_id[g_idx])
  expect_identical(ped$evidence_status[e_idx], "singleton_in_block")
  expect_identical(ped$evidence_status[g_idx], "singleton_unplaced")
  # Default mode exported by include_singleton_families = TRUE differs from include_singleton_families = FALSE on E.
  legacy <- as_pedigree(fit, include_singleton_families = FALSE)
  expect_true(is.na(legacy$parent1_id[e_idx]))
  expect_false(is.na(ped$parent1_id[e_idx]))
  expect_error(as_pedigree(fit, include_singleton_families = NA), "include_singleton_families")
  expect_error(as_pedigree(fit, include_singleton_families = "yes"), "include_singleton_families")
})

test_that("as_pedigree family_source attribute and partition validator are strict", {
  fit <- .ped_recon_fixture()
  ped <- as_pedigree(fit)
  invalid <- ped
  attr(invalid, "family_source") <- NA_character_
  expect_error(validate_result_object(invalid), "family_source")
  invalid <- ped
  attr(invalid, "family_source") <- c("family_partition", "fs_status")
  expect_error(validate_result_object(invalid), "family_source")
  invalid <- ped
  attr(invalid, "family_source") <- "other"
  expect_error(validate_result_object(invalid), "family_source")
  invalid <- ped
  attr(invalid, "family_source") <- "fs_status"
  expect_error(validate_result_object(invalid), "reconstruction_")

  # Missing attribute defaults to fs_status; partition content then fails.
  no_attr <- ped
  attr(no_attr, "family_source") <- NULL
  expect_error(validate_result_object(no_attr), "reconstruction_")

  # Corrupt partition-mode pedigrees.
  bad <- ped
  bad$source_group_id[1] <- "FAM-000002"
  bad$parent1_id[1] <- bad$parent1_id[3]
  bad$parent2_id[1] <- bad$parent2_id[3]
  expect_error(validate_result_object(bad))

  bad <- ped
  bad$parent1_id[5] <- bad$parent1_id[1]
  expect_error(validate_result_object(bad), "reconstruction_parents")

  # Legacy mode object validates without attribute.
  legacy <- as_pedigree(fit, include_singleton_families = FALSE)
  attr(legacy, "family_source") <- NULL
  expect_identical(validate_result_object(legacy), legacy)
})

test_that("partition pedigree rejects anonymous parents on unresolved rows", {
  fit <- .ped_recon_fixture()
  ped <- as_pedigree(fit)
  u_row <- which(ped$evidence_status == "unresolved")[1L]
  ped$parent1_id[u_row] <- "Q000001"
  ped$parent2_id[u_row] <- "Q000002"
  ped$parent1_role[u_row] <- "UNKNOWN"
  ped$parent2_role[u_row] <- "UNKNOWN"
  expect_error(validate_result_object(ped), "reconstruction_parents")
})

test_that("as_pedigree rejects extra ... arguments across result classes", {
  recon <- as_pedigree(.ped_recon_fixture(), include_singleton_families = FALSE)
  expect_false(is.null(recon))
  expect_error(
    as_pedigree(.ped_recon_fixture(), allow_provisional = TRUE),
    "Unsupported argument"
  )
  expect_error(
    as_pedigree(.ped_recon_fixture(), foo = 123),
    "Unsupported argument"
  )
  disc <- .pedigree_discovery_fixture()
  expect_error(
    as_pedigree(disc, allow_provisional = TRUE, include_singleton_families = TRUE),
    "Unsupported argument"
  )
  ref <- .pedigree_reference_fixture()
  expect_error(as_pedigree(ref, prefix = "Q"), "Unsupported argument")
})
