test_that("strict reading works in a fresh base-only process without attaching utils", {
  directory <- withr::local_tempdir()
  package_path <- normalizePath(getNamespaceInfo(asNamespace("sibswift"), "path"), winslash = "/")
  expected <- matrix(c(0L, 1L, NA_integer_, 2L), 2L,
                     dimnames = list(c("002", "001"), c("M2", "M1")))
  headerless <- expected
  colnames(headerless) <- c("V2", "V3")
  cases <- list(
    list(text = "sample,M2,M1\n002,0,NA\n001,1,2", sep = ",", header = TRUE, expected = expected),
    list(text = "id\tM2\tM1\r\n002\t0\tNA\r\n001\t1\t2\r\n", sep = "\t", header = TRUE,
         expected = expected),
    list(text = "002,0,NA\r\n001,1,2\r\n", sep = ",", header = FALSE, expected = headerless),
    list(text = "002\t0\tNA\n001\t1\t2", sep = "\t", header = FALSE, expected = headerless),
    list(text = 'sample,"M""Q","M,2"\r\n"A""B",0,2\r\n"C,D",NA,1', sep = ",", header = TRUE,
         expected = matrix(c(0L, NA_integer_, 2L, 1L), 2L,
                           dimnames = list(c('A"B', "C,D"), c('M"Q', "M,2")))),
    list(text = "label,M\n00007,NA", sep = ",", header = TRUE,
         expected = matrix(NA_integer_, 1L, 1L, dimnames = list("00007", "M")))
  )
  config_path <- file.path(directory, "config.rds")
  output_path <- file.path(directory, "result.rds")
  log_path <- file.path(directory, "child.log")
  script_path <- file.path(directory, "child.R")
  saveRDS(list(package_path = package_path, library_paths = .libPaths(), cases = cases), config_path)
  writeLines(c(
    "args <- commandArgs(trailingOnly = TRUE)",
    "config <- readRDS(args[1L])",
    "stopifnot(identical(Sys.getenv('R_DEFAULT_PACKAGES'), 'base'), !'package:utils' %in% search())",
    ".libPaths(unique(c(dirname(config$package_path), config$library_paths)))",
    "library(sibswift, lib.loc = dirname(config$package_path))",
    "stopifnot(identical(normalizePath(find.package('sibswift'), winslash = '/'), config$package_path))",
    "before <- search()",
    "stopifnot(!'package:utils' %in% before)",
    "values <- lapply(seq_along(config$cases), function(i) {",
    "  case <- config$cases[[i]]",
    "  path <- file.path(dirname(args[1L]), paste0('input-', i, '.txt'))",
    "  writeBin(charToRaw(case$text), path)",
    "  value <- read_genotype(path, sep = case$sep, header = case$header, strict = TRUE)",
    "  stopifnot(identical(value, case$expected), !'package:utils' %in% search())",
    "  value",
    "})",
    "saveRDS(list(package_path = find.package('sibswift'), before = before, after = search(),",
    "             default_packages = Sys.getenv('R_DEFAULT_PACKAGES'), values = values), args[2L])"
  ), script_path)
  status <- withr::with_envvar(c(R_DEFAULT_PACKAGES = "base"), {
    system2(file.path(R.home("bin"), "Rscript"),
            c("--vanilla", shQuote(script_path), shQuote(config_path), shQuote(output_path)),
            stdout = log_path, stderr = log_path)
  })
  expect_identical(status, 0L, info = paste(readLines(log_path, warn = FALSE), collapse = "\n"))
  if (identical(status, 0L)) {
    result <- readRDS(output_path)
    expect_identical(normalizePath(result$package_path, winslash = "/"), package_path)
    expect_identical(result$default_packages, "base")
    expect_false("package:utils" %in% result$before)
    expect_false("package:utils" %in% result$after)
    expect_length(result$values, length(cases))
    for (i in seq_along(cases)) expect_identical(result$values[[i]], cases[[i]]$expected)
  }
})
