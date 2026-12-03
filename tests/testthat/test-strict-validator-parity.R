testthat::skip_on_cran()
helper_validator_file <- function(bytes, sep = ",") {
  path <- tempfile(fileext = ".csv")
  con <- file(path, "wb")
  writeBin(bytes, con)
  close(con)
  path
}

helper_validator_run <- function(fun, bytes, sep = ",") {
  tryCatch(fun(helper_validator_file(bytes, sep), sep), error = function(e) conditionMessage(e))
}

test_that("compiled strict byte validator matches the R oracle", {
  run <- helper_validator_run
  cases <- list(
    list(text = "id,M\nA,0\nB,1\n"),
    list(text = "id,M\n\"A,B\",0\n \"C,D\",1\n"),
    list(text = "id,M\n\"a,b\nc\",0\n"),
    list(text = "id,M\nA,0\nB\n"),
    list(text = "id,M\nA,\"0\n"),
    list(text = "id,M\nA,B\"C\n"),
    list(text = "id,M\nA,0\r\nB,1\r\n"),
    list(text = "id,M\nA,0"),
    list(text = "id,M\nA,0\n\n"),
    list(text = "id\tM\nA\t0\n", sep = "\t"),
    list(text = "id,M\nA,0\n B,1\n"),
    list(text = "id,M\nA, 0 \nB,1\n"),
    list(text = "id,M\nA,B\rC\n"),
    list(text = "id,M\nA,\"B\"x\n"),
    list(text = "id,M\nA,\"B\"  ,1\n"),
    list(text = "id,M\n\"A,B\",0\n\"C,D\" ,1\n"),
    list(text = "id,M\nA,0\n\n\nB,1\n"),
    list(text = "\"id\",\"M\"\n\"A\",0\n")
  )
  for (case in cases) {
    bytes <- charToRaw(case$text)
    sep <- if (is.null(case$sep)) "," else case$sep
    expect_identical(
      run(.validate_genotype_delimited_file, bytes, sep),
      run(.validate_genotype_delimited_file_r, bytes, sep)
    )
  }

  bom <- c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw("id,M\nA,0\n"))
  expect_identical(
    run(.validate_genotype_delimited_file, bom),
    run(.validate_genotype_delimited_file_r, bom)
  )
  gzip <- as.raw(c(0x1F, 0x8B, 0x08, 0x00))
  expect_identical(
    run(.validate_genotype_delimited_file, gzip),
    run(.validate_genotype_delimited_file_r, gzip)
  )
  expect_identical(
    run(.validate_genotype_delimited_file, raw(0)),
    run(.validate_genotype_delimited_file_r, raw(0))
  )
  expect_identical(
    run(.validate_genotype_delimited_file, charToRaw("id,M\nA,0\n")),
    list(records = 2L, fields = 2L)
  )
})

test_that("forced R and unavailable compiled routes are explicit", {
  path <- helper_validator_file(charToRaw("id,M\n\"A,B\",0\n\"C,D\",1\n"))
  withr::local_options(sibswift.strict_validator = "r")
  expect_identical(.strict_validator_backend(), "r")
  expect_identical(
    .validate_genotype_delimited_file(path, ","),
    .validate_genotype_delimited_file_r(path, ",")
  )
  expect_identical(.validate_genotype_delimited_file(path, ","), list(records = 3L, fields = 2L))

  local_mocked_bindings(.strict_validator_available = function() FALSE, .package = "sibswift")
  withr::local_options(sibswift.strict_validator = "auto")
  expect_identical(.strict_validator_backend(), "r")
  expect_identical(
    .validate_genotype_delimited_file(path, ","),
    .validate_genotype_delimited_file_r(path, ",")
  )
  withr::local_options(sibswift.strict_validator = "compiled")
  expect_error(.strict_validator_backend(), "not available")

  withr::local_options(sibswift.strict_validator = "bogus")
  expect_error(.strict_validator_backend(), "auto.*compiled.*r")
})

test_that("a native validator error is not retried on the R route", {
  skip_if_not(.strict_validator_available(), "compiled validator unavailable in this build")
  r_calls <- 0L
  env <- new.env(parent = asNamespace("sibswift"))
  env$.Call <- function(...) stop("native validator failed")
  env$.validate_genotype_delimited_file_r <- function(...) {
    r_calls <<- r_calls + 1L
    stop("R route must not run after a native error")
  }
  fun <- .validate_genotype_delimited_file
  environment(fun) <- env
  path <- helper_validator_file(charToRaw("id,M\nA,0\n"))
  expect_error(fun(path, ","), "native validator failed")
  expect_identical(r_calls, 0L)
})

test_that("strict validators agree across the 1 MiB chunk boundary", {
  # The prefix ends six bytes before the first 1 MiB boundary; the quoted
  # field then opens before the boundary and closes after it, so both
  # validators must carry the quoted state across the chunk read.
  prefix <- paste0("id,M\n", strrep("AA,0\n", 209713L))
  text <- paste0(prefix, "\"B", strrep("x", 20L), ",C\",0\nD,1\n")
  bytes <- charToRaw(text)
  reference <- helper_validator_run(.validate_genotype_delimited_file_r, bytes)
  default_route <- helper_validator_run(.validate_genotype_delimited_file, bytes)
  expect_identical(default_route, reference)
  expect_identical(default_route$fields, 2L)
  expect_identical(default_route$records, 209716L)
  withr::local_options(sibswift.strict_validator = "r")
  expect_identical(
    helper_validator_run(.validate_genotype_delimited_file, bytes),
    reference
  )
})

test_that("the pure R strict reader runs in a fresh base-only session", {
  path <- helper_validator_file(charToRaw("id,M1,M2\nA,0,2\nB,1,1\n"))
  code <- sprintf(
    paste(
      ".libPaths(%s)",
      "library(sibswift)",
      "options(sibswift.strict_validator = \"r\")",
      "x <- read_genotype(%s, strict = TRUE)",
      "cat(paste(as.integer(x), collapse = \",\"), \"\\n\", sep = \"\")",
      "cat(\"data.table attached: \", \"package:data.table\" %%in%% search(), \"\\n\", sep = \"\")",
      sep = "\n"
    ),
    paste(deparse(.libPaths()), collapse = " "), deparse(path)
  )
  script <- tempfile(fileext = ".R")
  writeLines(code, script)
  output <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", script),
    stdout = TRUE, stderr = TRUE
  ))
  expect_true(any(grepl("^0,1,2,1$", output)))
  expect_true(any(grepl("^data.table attached: FALSE$", output)))
})
