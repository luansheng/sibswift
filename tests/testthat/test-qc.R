# ============================================================================
# test-qc.R — Unit tests for sibswift quality control
# ============================================================================

test_that("qc_filter removes high-missing SNPs", {
  geno <- matrix(c(
    0, 1, NA, 2,
    1, NA, NA, 0,
    2, 1, NA, 1,
    0, 0, NA, 2,
    1, 1, NA, 0
  ), nrow = 5, byrow = TRUE)
  rownames(geno) <- paste0("IND", 1:5)
  colnames(geno) <- paste0("SNP", 1:4)

  # SNP3 has 100% missing
  result <- qc_filter(geno, max_snp_missing = 0.5,
                      min_maf = 0, verbose = FALSE)
  expect_false("SNP3" %in% colnames(result$genotype))
  expect_true("SNP3" %in% result$removed_snps)
})

test_that("qc_filter removes low-MAF SNPs", {
  # Create a SNP that's nearly monomorphic
  geno <- matrix(c(
    0, 0, 1,
    0, 0, 2,
    0, 0, 0,
    0, 0, 1,
    0, 0, 2
  ), nrow = 5, byrow = TRUE)
  rownames(geno) <- paste0("IND", 1:5)
  colnames(geno) <- paste0("SNP", 1:3)

  # SNP1 has MAF=0 (monomorphic)
  result <- qc_filter(geno, max_snp_missing = 1.0,
                      min_maf = 0.05, verbose = FALSE)
  expect_false("SNP1" %in% colnames(result$genotype))
})

test_that("qc_filter removes high-missing individuals", {
  geno <- matrix(c(
    0,  1,  2,  1,
    NA, NA, NA, NA,  # 100% missing
    1,  0,  2,  1,
    2,  NA, 1,  0
  ), nrow = 4, byrow = TRUE)
  rownames(geno) <- paste0("IND", 1:4)
  colnames(geno) <- paste0("SNP", 1:4)

  result <- qc_filter(geno, max_snp_missing = 1.0,
                      max_ind_missing = 0.5,
                      min_maf = 0, verbose = FALSE)
  expect_false("IND2" %in% rownames(result$genotype))
  expect_true("IND2" %in% result$removed_inds)
})

test_that("qc_filter retains one deterministic marker per supplied LD block", {
  genotype <- rbind(
    I1 = c(0, 0, 0, 0),
    I2 = c(1, 1, 0, 1),
    I3 = c(2, 2, 2, 2),
    I4 = c(1, NA, 2, 1)
  )
  colnames(genotype) <- c("M1", "M2", "M3", "M4")
  storage.mode(genotype) <- "numeric"
  blocks <- c(M4 = "B2", M3 = "B2", M2 = "B1", M1 = "B1")

  result <- qc_filter(
    genotype,
    max_snp_missing = 1,
    max_ind_missing = 1,
    min_maf = 0,
    marker_blocks = blocks,
    verbose = FALSE
  )

  expect_identical(colnames(result$genotype), c("M1", "M3"))
  expect_identical(result$selected_block_markers$block_id, c("B1", "B2"))
  expect_equal(result$summary$n_snp_removed_block, 2L)
  expect_equal(result$summary$n_blocks_after, 2L)
})

test_that("qc_filter rejects malformed marker-block mappings", {
  genotype <- matrix(
    c(0, 1, 1, 2),
    nrow = 2,
    dimnames = list(c("I1", "I2"), c("M1", "M2"))
  )

  expect_error(
    qc_filter(genotype, marker_blocks = "B1", verbose = FALSE),
    "one atomic block ID"
  )
  expect_error(
    qc_filter(
      genotype,
      marker_blocks = c(X = "B1", Y = "B2"),
      verbose = FALSE
    ),
    "match genotype marker IDs"
  )
})

test_that("qc_filter rejects removal of every individual", {
  genotype <- matrix(
    c(
      0, NA, 1,
      NA, 1, 2,
      2, 0, NA
    ),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("I1", "I2", "I3"), c("M1", "M2", "M3"))
  )
  expect_error(
    qc_filter(
      genotype,
      max_snp_missing = 1,
      max_ind_missing = 0,
      min_maf = 0,
      verbose = FALSE
    ),
    "No individuals remain"
  )
})
