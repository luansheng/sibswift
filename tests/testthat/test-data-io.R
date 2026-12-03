# ============================================================================
# test-data-io.R — Unit tests for sibswift data input helpers
# ============================================================================

test_that("read_genotype returns a valid genotype matrix", {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)

  write.csv(
    data.frame(
      id = c("IND1", "IND2"),
      SNP1 = c(0, 1),
      SNP2 = c(2, NA)
    ),
    tmp,
    row.names = FALSE
  )

  geno <- read_genotype(tmp)

  expect_true(is.matrix(geno))
  expect_identical(storage.mode(geno), "integer")
  expect_identical(rownames(geno), c("IND1", "IND2"))
  expect_identical(colnames(geno), c("SNP1", "SNP2"))
})

test_that("read_genotype rejects duplicate individual IDs", {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)

  write.csv(
    data.frame(
      id = c("IND1", "IND1"),
      SNP1 = c(0, 1),
      SNP2 = c(2, 1)
    ),
    tmp,
    row.names = FALSE
  )

  expect_error(
    read_genotype(tmp),
    "unique, non-missing individual IDs"
  )
})

test_that("read_genotype does not recode logical columns as dosage", {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(c("id,M1,M2", "A,TRUE,FALSE", "B,FALSE,TRUE"), tmp)

  expect_warning(
    geno <- read_genotype(tmp),
    "Non-standard values will be treated as missing"
  )
  expect_identical(
    geno,
    matrix(
      NA_integer_, 2L, 2L,
      dimnames = list(c("A", "B"), c("M1", "M2"))
    )
  )
  expect_error(read_genotype(tmp, strict = TRUE), "invalid original tokens")
})

test_that("default and strict readers apply the same identifier rules", {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(c("sample, M2 ,M1", " 001 , 0 , 2 ", "001,1,NA"), tmp)

  default <- read_genotype(tmp)
  strict <- read_genotype(tmp, strict = TRUE)
  expect_identical(default, strict)
  expect_identical(rownames(default), c(" 001 ", "001"))
  expect_identical(colnames(default), c(" M2 ", "M1"))

  for (lines in list(
    c("id,NA,M2", "A,0,1"),
    c("id,,M2", "A,0,1"),
    c("id,M1", "NA,0", "A,1")
  )) {
    writeLines(lines, tmp)
    expect_error(read_genotype(tmp), "unique, non-missing")
    expect_error(read_genotype(tmp, strict = TRUE), "unique, non-missing")
  }
})

test_that("empty and header-only genotype files fail with clear errors", {
  empty <- tempfile(fileext = ".csv")
  on.exit(unlink(empty), add = TRUE)
  file.create(empty)
  expect_error(read_genotype(empty), "empty")
  expect_error(read_genotype(empty, strict = TRUE), "empty")

  header_only <- tempfile(fileext = ".csv")
  on.exit(unlink(header_only), add = TRUE)
  writeLines("id,M1", header_only)
  expect_error(read_genotype(header_only), "no sample rows")
  expect_error(read_genotype(header_only, strict = TRUE), "no sample rows")
})

test_that("NaN is rejected consistently by assign and reconstruct", {
  genotype <- matrix(
    c(0, 1, 2, NA),
    2L,
    dimnames = list(c("A", "B"), c("M1", "M2"))
  )
  genotype[1L, 1L] <- NaN
  expect_error(.validate_genotype_matrix(genotype), "must not contain NaN")

  legal <- matrix(
    c(0, 1, 2, NA_real_),
    2L,
    dimnames = list(c("A", "B"), c("M1", "M2"))
  )
  expect_no_error(.validate_genotype_matrix(legal))

  sim <- simulate_sibship_data(
    n_families = 1L, n_snps = 10L,
    n_offspring_per_family = 1L, n_ref_sibs_per_family = 1L,
    n_unknown = 0L, seed = 1L
  )
  bad <- sim$genotype
  bad[1L, 1L] <- NaN
  for (backend in c("R", "cpp")) {
    expect_error(
      assign_families(bad, sim$parents, sim$ref_sibs, backend = backend),
      "must not contain NaN",
      info = paste("assign backend", backend)
    )
  }

  fs <- matrix(
    rep(c(0L, 2L), each = 20L), 2L,
    dimnames = list(c("A", "B"), paste0("M", seq_len(20L)))
  )
  fs[1L, 1L] <- NaN
  expect_error(
    reconstruct_sibships(fs, verbose = FALSE),
    "must not contain NaN"
  )
})

test_that("read_parents returns a valid sibswift_parents object", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 50,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0
  )

  con <- textConnection(
    utils::capture.output(write.csv(sim$parents, row.names = FALSE))
  )
  on.exit(close(con), add = TRUE)

  parents <- read_parents(con, sim$genotype)

  expect_s3_class(parents, "sibswift_parents")
  expect_identical(names(parents), sim$parents$family_id)
  expect_true(all(vapply(parents, `[[`, character(1), "family_id") == names(parents)))
})

test_that("read_parents rejects duplicate family IDs", {
  sim <- simulate_sibship_data(
    n_families = 2,
    n_snps = 20,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0
  )

  parents_df <- sim$parents
  parents_df$family_id[2] <- parents_df$family_id[1]
  con <- textConnection(
    utils::capture.output(write.csv(parents_df, row.names = FALSE))
  )
  on.exit(close(con), add = TRUE)

  expect_error(
    read_parents(con, sim$genotype),
    "unique, non-missing `family_id`"
  )
})

test_that("read_ref_sibs returns a valid sibswift_ref_sibs object", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 50,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0
  )

  con <- textConnection(
    utils::capture.output(write.csv(sim$ref_sibs, row.names = FALSE))
  )
  on.exit(close(con), add = TRUE)

  ref_sibs <- read_ref_sibs(con, sim$genotype)

  expect_s3_class(ref_sibs, "sibswift_ref_sibs")
  expect_identical(rownames(attr(ref_sibs, "geno")), ref_sibs$individual_id)
  expect_identical(colnames(attr(ref_sibs, "geno")), colnames(sim$genotype))
})

test_that("read_ref_sibs rejects duplicate reference-sibling IDs", {
  sim <- simulate_sibship_data(
    n_families = 2,
    n_snps = 20,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0
  )

  ref_sibs_df <- sim$ref_sibs
  ref_sibs_df$individual_id[2] <- ref_sibs_df$individual_id[1]
  con <- textConnection(
    utils::capture.output(write.csv(ref_sibs_df, row.names = FALSE))
  )
  on.exit(close(con), add = TRUE)

  expect_error(
    read_ref_sibs(con, sim$genotype),
    "unique, non-missing `individual_id`"
  )
})

test_that("reference-sibling objects enforce weight and genotype-order invariants", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 20,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0
  ))
  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)

  negative <- ref_sibs
  negative$weight[[1]] <- -1
  expect_error(.validate_ref_sibs_object(negative), "not >= 0")

  zero <- ref_sibs
  zero$weight[] <- 0
  expect_error(.validate_ref_sibs_object(zero), "at least one positive")

  non_finite <- ref_sibs
  non_finite$weight[[1]] <- Inf
  expect_error(.validate_ref_sibs_object(non_finite), "finite")

  misordered <- ref_sibs
  attr(misordered, "geno") <- attr(ref_sibs, "geno")[rev(seq_len(nrow(ref_sibs))), , drop = FALSE]
  expect_error(.validate_ref_sibs_object(misordered), "same order")
})

test_that("simulation creates complete held-out unknown families and LD blocks", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 12,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 6,
    n_unknown_families = 2,
    ld_block_size = 3,
    missing_rate = 0,
    error_rate = 0,
    seed = 90
  ))

  expect_equal(length(unique(sim$unknown_family_labels)), 2L)
  unknown_counts <- table(sim$unknown_family_labels)
  expect_identical(names(unknown_counts), c("HELDOUT001", "HELDOUT002"))
  expect_identical(as.integer(unknown_counts), c(3L, 3L))
  expect_equal(length(unique(sim$marker_blocks)), 4L)
  for (block in unique(sim$marker_blocks)) {
    marker <- names(sim$marker_blocks)[sim$marker_blocks == block]
    expect_true(all(vapply(marker[-1L], function(current) {
      identical(sim$genotype[, current], sim$genotype[, marker[[1L]]])
    }, logical(1))))
  }
})

test_that("simulation records shared parents and injected reference errors", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 5,
    n_snps = 40,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    n_duplicate_pairs = 1,
    n_shared_sire_families = 1,
    n_shared_dam_families = 1,
    ref_sib_mislabel_rate = 0.2,
    parent_error_rate = 0.4,
    missing_rate = 0,
    error_rate = 0,
    seed = 91
  ))

  expect_equal(sim$true_parents$sire_id[[1L]], sim$true_parents$sire_id[[2L]])
  expect_equal(sim$true_parents$dam_id[[1L]], sim$true_parents$dam_id[[2L]])
  expect_equal(sim$true_parents$sire_id[[1L]], sim$true_parents$sire_id[[3L]])
  expect_equal(sim$true_parents$dam_id[[1L]], sim$true_parents$dam_id[[4L]])
  expect_true(any(sim$ref_sibs$family_id != sim$true_ref_sib_labels[sim$ref_sibs$individual_id]))
  expect_true(any(sim$parents$sire_id != sim$true_parents$sire_id))
})

test_that("read_genotype preserves IDs and masks fractional dosages before integer storage", {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  data.table::fwrite(data.frame(
    id = c("001", "002", "003"),
    SNP1 = c(0.5, 1.9, 0),
    SNP2 = c(2.9, -0.5, 2)
  ), tmp)

  expect_warning(
    geno <- read_genotype(tmp),
    "Non-standard values will be treated as missing"
  )
  expect_identical(rownames(geno), c("001", "002", "003"))
  expect_true(all(is.na(geno[1:2, ])))
  expect_identical(geno[3L, ], c(SNP1 = 0L, SNP2 = 2L))
})

test_that("file readers preserve leading-zero identifiers", {
  genotype <- matrix(
    c(0, 1, 2, 1, 0, 2),
    nrow = 3,
    dimnames = list(c("001", "002", "003"), c("M1", "M2"))
  )
  parents_file <- tempfile(fileext = ".csv")
  ref_sibs_file <- tempfile(fileext = ".csv")
  candidates_file <- tempfile(fileext = ".csv")
  on.exit(unlink(c(parents_file, ref_sibs_file, candidates_file)), add = TRUE)
  data.table::fwrite(data.frame(family_id = "010", sire_id = "001", dam_id = "002"), parents_file)
  data.table::fwrite(data.frame(individual_id = "003", family_id = "010"), ref_sibs_file)
  data.table::fwrite(data.frame(
    sample_id = c("001", "002"),
    role = c("SIRE", "DAM")
  ), candidates_file)

  parents <- read_parents(parents_file, genotype)
  ref_sibs <- read_ref_sibs(ref_sibs_file, genotype)
  candidates <- read_candidate_parents(candidates_file, genotype)
  expect_identical(names(parents), "010")
  expect_identical(parents[[1L]]$sire_id, "001")
  expect_identical(parents[[1L]]$dam_id, "002")
  expect_identical(ref_sibs$individual_id, "003")
  expect_identical(candidates$parent_id, c("001", "002"))
})

test_that("read_parents supports missing parents through the assignment round-trip", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 50,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 19
  ))
  sim$parents$dam_id[[1L]] <- NA_character_
  sim$parents[2L, c("sire_id", "dam_id")] <- NA_character_
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  data.table::fwrite(sim$parents, tmp)

  parents <- read_parents(tmp, sim$genotype)
  expect_identical(parents[[1L]]$dam_id, NA_character_)
  expect_identical(parents[[2L]]$sire_id, NA_character_)
  expect_identical(parents[[2L]]$dam_id, NA_character_)
  expect_true(all(is.na(parents[[1L]]$dam_geno)))
  expect_identical(names(parents[[1L]]$dam_geno), colnames(sim$genotype))

  result <- suppressMessages(assign_families(sim$genotype, parents, sim$ref_sibs, test_ids = grep("_OFF",
                               rownames(sim$genotype), value = TRUE), backend = "R", control = list(
                               min_effective_markers = 5L)))
  expect_s3_class(result, "sibswift_result")
  expect_identical(nrow(result$assignment), 4L)
})

test_that("reference-sibling and candidate objects reject invalid attached dosages", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 20,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0
  ))
  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)
  attr(ref_sibs, "geno")[1L, 1L] <- 99
  expect_error(.validate_ref_sibs_object(ref_sibs), "dosage encoding")

  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c(sim$parents$sire_id[[1L]], sim$parents$dam_id[[1L]]),
      role = c("SIRE", "DAM")
    ),
    genotype = sim$genotype
  )
  attr(candidates, "geno")[1L, 1L] <- 0.5
  expect_error(.validate_candidate_parents(candidates), "dosage encoding")

  empty_ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)
  attr(empty_ref_sibs, "geno") <- attr(empty_ref_sibs, "geno")[FALSE, , drop = FALSE]
  expect_error(.validate_ref_sibs_object(empty_ref_sibs), "one row per reference-sibling record")

  empty_candidates <- candidates
  attr(empty_candidates, "geno") <- attr(empty_candidates, "geno")[FALSE, , drop = FALSE]
  expect_error(.validate_candidate_parents(empty_candidates), "one row per candidate-parent record")
})

test_that("empty reference-sibling tables retain a valid zero-row object", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 20,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0
  ))
  empty <- .empty_ref_sib_object(sim$genotype)
  expect_silent(.validate_ref_sibs_object(empty))

  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  data.table::fwrite(
    data.frame(individual_id = character(), family_id = character()),
    tmp
  )
  ref_sibs <- read_ref_sibs(tmp, sim$genotype)
  expect_s3_class(ref_sibs, "sibswift_ref_sibs")
  expect_identical(nrow(ref_sibs), 0L)
  expect_identical(dim(attr(ref_sibs, "geno")), c(0L, ncol(sim$genotype)))
})
