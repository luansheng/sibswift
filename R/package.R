# Package identity -----------------------------------------------------------
#
# The package name is resolved from the namespace rather than repeated in every
# runtime lookup. Build metadata (DESCRIPTION, NAMESPACE, test_check()) must
# still name the package literally; these helpers cover the code paths that can
# resolve it at run time.
#
# When this file is sourced into a plain environment, fall back to reading
# `DESCRIPTION` from the package root.

.pkg_name <- function() {
  env <- environment(.pkg_name)
  if (isNamespace(env)) {
    name <- getNamespaceName(env)
    if (length(name) == 1L && nzchar(name)) {
      return(unname(name))
    }
  }
  description <- file.path("..", "DESCRIPTION")
  if (file.exists(description)) {
    name <- read.dcf(description)[1L, "Package"]
    if (length(name) == 1L && !is.na(name) && nzchar(name)) {
      return(unname(name))
    }
  }
  stop("cannot resolve the package name", call. = FALSE)
}

.pkg_ns <- function() {
  asNamespace(.pkg_name())
}

# Output structure version for both public result classes. It describes the
# result contract, not the maturity of the genetic model.
.sibswift_schema_version <- 1L

.pkg_version <- function() {
  as.character(utils::packageVersion(.pkg_name()))
}

.pkg_opt <- function(name) {
  paste0(.pkg_name(), ".", name)
}

# User-facing brand string. Only this constant needs to change when the package
# is renamed; code messages and plot titles interpolate it.
.brand <- function() "sibswift"
