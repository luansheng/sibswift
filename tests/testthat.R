library(testthat)

# CRAN's check farm limits child processes and time. Run a representative core
# subset there; the complete suite runs locally with NOT_CRAN=true.
on_cran <- !identical(Sys.getenv("NOT_CRAN"), "true") && !interactive()
if (on_cran) {
  core <- paste(
    "api-names", "assign", "compiled-kernels", "data-io", "fs-kernel",
    "fs-reconstruction", "fs-search", "h3-model", "marker-error",
    "parent-pair-discovery-contract", "parent-pair-discovery-input",
    "pedigree-export", "preflight", "qc", "result-contract",
    "result-validation", "scoring",
    sep = "|"
  )
  test_check("sibswift", filter = core)
} else {
  test_check("sibswift")
}
