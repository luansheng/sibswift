.strict_genotype_fixture <- function(text, extension = ".csv") {
  path <- tempfile(fileext = extension)
  withr::defer(unlink(path), envir = parent.frame())
  writeBin(charToRaw(text), path)
  path
}

.capture_genotype_warnings <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}

test_that("both modes preserve dosage matrices for CSV and TSV with either header setting", {
  for (strict in c(FALSE, TRUE)) {
    for (sep in c(",", "\t")) {
      for (header in c(FALSE, TRUE)) {
        rows <- c(paste(c("002", "0", "NA"), collapse = sep), paste(c("001", "1", "2"), collapse = sep))
        if (header) rows <- c(paste(c("sample", "M2", "M1"), collapse = sep), rows)
        path <- .strict_genotype_fixture(paste0(paste(rows, collapse = "\n"), "\n"))
        expect_no_warning(geno <- read_genotype(path, sep = sep, header = header, strict = strict))
        markers <- if (header) c("M2", "M1") else c("V2", "V3")
        expected <- matrix(c(0L, 1L, NA_integer_, 2L), 2L, 2L,
                           dimnames = list(c("002", "001"), markers))
        expect_identical(geno, expected)
      }
    }
  }
})

test_that("canonical missing forms do not generate invalid-token warnings", {
  for (strict in c(FALSE, TRUE)) {
    path <- .strict_genotype_fixture("sample,M1,M2,M3\n001,NA,\"\",   \n002,\" NA \",,\t\n")
    expect_no_warning(geno <- read_genotype(path, strict = strict))
    expect_identical(geno, matrix(NA_integer_, 2L, 3L,
                                 dimnames = list(c("001", "002"), c("M1", "M2", "M3"))))
    path <- .strict_genotype_fixture("sample,M1\n00007,NA")
    expect_no_warning(geno <- read_genotype(path, strict = strict))
    expect_identical(geno, matrix(NA_integer_, 1L, 1L, dimnames = list("00007", "M1")))
    path <- .strict_genotype_fixture("sample,M1,M2\nA,NA,0\nB,NA,NA\n")
    expect_no_warning(geno <- read_genotype(path, strict = strict))
    expect_identical(geno, matrix(c(NA_integer_, NA_integer_, 0L, NA_integer_), 2L,
                                 dimnames = list(c("A", "B"), c("M1", "M2"))))
  }
})

test_that("strict tokens preserve identifiers and whitespace without dosage coercion", {
  path <- .strict_genotype_fixture("sample, M2 ,M1\n 001 , 0 ,\" 2 \"\n001, 1 , NA \n")
  expect_no_warning(geno <- read_genotype(path, strict = TRUE))
  expect_identical(geno, matrix(c(0L, 1L, 2L, NA_integer_), 2L,
                               dimnames = list(c(" 001 ", "001"), c(" M2 ", "M1"))))
  path <- .strict_genotype_fixture("subject,\"M,2\",\"M\"\"1\"\r\n\"A,B\",0,1\r\n\"A\"\"B\",2,NA")
  expect_no_warning(geno <- read_genotype(path, strict = TRUE))
  expect_identical(geno, matrix(c(0L, 2L, 1L, NA_integer_), 2L,
                               dimnames = list(c("A,B", 'A"B'), c("M,2", 'M"1'))))
})

test_that("strict illegal mixed-column values identify their original locations", {
  for (token in c("AA", "1x", "NaN", "Inf", "-9", "9", "0.5", "1.0", "1e0", "na")) {
    path <- .strict_genotype_fixture(paste0("subject,M1,M2\n001,0,1\n002,2,", token, "\n"))
    error <- tryCatch(read_genotype(path, strict = TRUE), error = identity)
    expect_s3_class(error, "error")
    message <- conditionMessage(error)
    for (text in c("invalid original tokens", "002", "M2", token, "row 2", "column 2")) {
      expect_match(message, text, fixed = TRUE)
    }
  }
  path <- .strict_genotype_fixture(paste0("id,M\nA,", strrep("X", 5000L), "\n"))
  error <- tryCatch(read_genotype(path, strict = TRUE), error = identity)
  expect_s3_class(error, "error")
  expect_lt(nchar(conditionMessage(error), type = "bytes"), 1600L)
})

test_that("default mode warns on failed text conversion and masks before integer storage", {
  path <- .strict_genotype_fixture("id,M1,M2\n001,AA,0.5\n002,1x,9\n003,0,2\n")
  result <- .capture_genotype_warnings(read_genotype(path))
  expect_length(result$warnings, 1L)
  for (text in c("Non-standard values will be treated as missing", "AA", "001", "M1", "1x", "002", "0.5")) {
    expect_match(result$warnings, text, fixed = TRUE)
  }
  expect_identical(result$value, matrix(c(NA_integer_, NA_integer_, 0L, NA_integer_, NA_integer_, 2L), 3L,
                                       dimnames = list(c("001", "002", "003"), c("M1", "M2"))))
  path <- .strict_genotype_fixture("id,M1\n001,AA\n")
  expect_warning(geno <- read_genotype(path), "Non-standard values will be treated as missing")
  expect_identical(geno[1L, 1L], NA_integer_)
  for (token in c("NaN", "Inf", "-9", "9", "0.5")) {
    path <- .strict_genotype_fixture(paste0("id,M\n001,", token, "\n"))
    expect_warning(geno <- read_genotype(path), "Non-standard values will be treated as missing")
    expect_identical(geno[1L, 1L], NA_integer_)
  }
})

test_that("legacy numeric text and separators retain their successful behavior", {
  path <- .strict_genotype_fixture("id|M1|M2\n001|1.0|1e0\n002|0|2\n")
  expect_no_warning(geno <- read_genotype(path, sep = "|"))
  expect_identical(geno, matrix(c(1L, 0L, 1L, 2L), 2L,
                               dimnames = list(c("001", "002"), c("M1", "M2"))))
  path <- .strict_genotype_fixture("id,M\n\"A,B\",0\n")
  expect_no_warning(geno <- read_genotype(path))
  expect_identical(rownames(geno), "A,B")
})

test_that("strict identifiers and record shapes are not repaired", {
  invalid <- list(
    "id,M\nA,0\nA,1\n", "id,M,M\nA,0,1\n", "id,M\n,0\n", "id,M\n   ,0\n",
    "id,\nA,0\n", "id,   \nA,0\n", "id,M\n", "id\nA\n", "",
    "id,M1,M2\nA,0,1\nB,2\n", "id,M\nA,0\nB,1,2\n", "id,M\nA,0\n\n",
    "id,M\n\"A,0\n", "id,M\nA,\"0\n", "id,M\nA\"B,0\n", "id,M\nA,\"0\"x\n"
  )
  for (text in invalid) {
    path <- .strict_genotype_fixture(text)
    expect_error(read_genotype(path, strict = TRUE))
  }
  path <- .strict_genotype_fixture("")
  writeBin(c(charToRaw("id,M\nA,0"), as.raw(0), charToRaw("\n")), path)
  expect_error(read_genotype(path, strict = TRUE), "NUL byte")
})

test_that("strict UTF-8 BOM handling matches the field decoder with either header setting", {
  for (header in c(TRUE, FALSE)) {
    text <- if (header) '"subject",M\n"001",0\n' else '"001",0\n'
    path <- .strict_genotype_fixture("")
    writeBin(c(as.raw(c(239L, 187L, 191L)), charToRaw(text)), path)
    expect_no_warning(geno <- read_genotype(path, header = header, strict = TRUE))
    expect_identical(geno, matrix(0L, 1L, 1L, dimnames = list("001", if (header) "M" else "V2")))
  }
})

test_that("strict mode rejects unsupported formats while checking its flag", {
  path <- .strict_genotype_fixture("id,M\n001,0\n")
  for (sep in c("|", ";", "auto", " ")) {
    expect_error(read_genotype(path, sep = sep, strict = TRUE), "only comma or tab")
  }
  for (strict in list(NA, 1L, "TRUE", c(TRUE, FALSE))) {
    expect_error(read_genotype(path, strict = strict), "strict")
  }
  compressed <- .strict_genotype_fixture("id,M\n001,0\n", extension = ".csv.gz")
  expect_error(read_genotype(compressed, strict = TRUE), "uncompressed CSV or TSV")
  writeBin(as.raw(c(31L, 139L, 8L, 0L, 0L)), path)
  expect_error(read_genotype(path, strict = TRUE), "uncompressed CSV or TSV")
})

test_that("strict TSV quote decoding and CSV CRLF survive chunk boundaries", {
  header <- "subject\tM\n"
  prefix <- strrep("A", 1048576L - nchar(header, type = "bytes") - 2L)
  path <- .strict_genotype_fixture(paste0(header, '"', prefix, '""B\tC"\t1\n'))
  expect_no_warning(geno <- read_genotype(path, sep = "\t", strict = TRUE))
  expect_identical(geno[1L, 1L], 1L)
  expect_identical(rownames(geno), paste0(prefix, '"B\tC'))

  header <- "subject,M\r\n"
  id <- strrep("B", 1048576L - nchar(header, type = "bytes") - 3L)
  path <- .strict_genotype_fixture(paste0(header, id, ",0\r\nshort,2\r\n"))
  expect_no_warning(geno <- read_genotype(path, strict = TRUE))
  expect_identical(geno, matrix(c(0L, 2L), 2L, dimnames = list(c(id, "short"), "M")))
})
