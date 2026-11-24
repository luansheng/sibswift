test_that("non-ASCII identifiers survive the reader-to-reconstruction path", {
  skip_if_not(l10n_info()[["UTF-8"]])

  tf <- tempfile(fileext = ".csv")
  con <- file(tf, "wb")
  writeBin(charToRaw("id,M1,M2\néA,0,2\nB,0,2\n"), con)
  close(con)

  legacy <- read_genotype(tf, strict = FALSE)
  strict <- read_genotype(tf, strict = TRUE)
  expect_identical(Encoding(rownames(legacy))[1L], "UTF-8")
  expect_identical(Encoding(rownames(strict))[1L], "UTF-8")
  expect_no_error(suppressWarnings(sibswift_reconstruct_sibs(legacy, verbose = FALSE)))
  expect_no_error(suppressWarnings(sibswift_reconstruct_sibs(strict, verbose = FALSE)))

  # Latin-1 bytes: the legacy file format must be converted, not rejected.
  latin <- tempfile(fileext = ".csv")
  con <- file(latin, "wb")
  writeBin(c(charToRaw("id,M\n"), as.raw(0xE9), charToRaw("A,0\nB,1\n")), con)
  close(con)
  for (mode in c(FALSE, TRUE)) {
    g <- read_genotype(latin, strict = mode)
    expect_identical(enc2utf8(rownames(g)[1L]), "éA")
    expect_identical(Encoding(rownames(g))[1L], "UTF-8")
  }
})

test_that("strict whitespace-quote and RFC-4180 fields parse without poisoning the next read", {
  whitespace <- tempfile(fileext = ".csv")
  writeLines(c("subject, \"M1\"", "A, 0"), whitespace)
  expect_identical(colnames(read_genotype(whitespace, strict = TRUE)), "M1")
  expect_identical(colnames(read_genotype(whitespace, strict = FALSE)), "M1")

  doubled <- tempfile(fileext = ".csv")
  writeLines(c("sample, \"M\"\"Q\"", "A, 0"), doubled)
  expect_identical(colnames(read_genotype(doubled, strict = TRUE)), "M\"Q")
  expect_identical(colnames(read_genotype(doubled, strict = FALSE)), "M\"\"Q")

  rfc <- tempfile(fileext = ".csv")
  writeLines(c("id,M", "\"a,b", "c\",0"), rfc)
  rfc_geno <- read_genotype(rfc, strict = TRUE)
  expect_identical(rownames(rfc_geno), "a,b\nc")

  # A parser repair warning must not leave data.table's fread session dirty.
  valid <- tempfile(fileext = ".csv")
  writeLines(c("id,M", "A,0", "B,1"), valid)
  expect_no_error(read_genotype(valid, strict = TRUE))
})

test_that("non-UTF-8 genotype tokens warn and mask in legacy mode and fail in strict mode", {
  path <- tempfile(fileext = ".csv")
  con <- file(path, "wb")
  writeBin(c(charToRaw("id,M\n001,"), as.raw(0xE9), charToRaw("\n002,0\n")), con)
  close(con)

  expect_warning(geno <- read_genotype(path, strict = FALSE), "Non-standard values")
  expect_true(is.na(geno[1L, 1L]))
  expect_identical(geno[2L, 1L], 0L)
  expect_error(read_genotype(path, strict = TRUE), "invalid original tokens")
})
