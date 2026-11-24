# Native acceleration status -------------------------------------------------
#
# The native kernels are optional and intentionally narrow.  These helpers do
# not participate in admission: they only describe an already-made admission
# verdict so a caller can see why the R implementation was retained.  A missing
# external tool or an unsupported compiler must never make the public analysis
# fail; the R implementation remains the correctness path.

.native_tool_names <- c("sha256sum", "strings", "objdump")

.native_tool_status <- function() {
  found <- vapply(
    .native_tool_names,
    function(tool) nzchar(Sys.which(tool)),
    logical(1)
  )
  list(found = found, missing = names(found)[!found])
}

.candidate_native_status <- function() {
  option <- getOption(.pkg_opt("candidate_kernel"), "auto")
  admitted <- tryCatch(
    suppressMessages(suppressWarnings(.cand_kernel_admit(batch = TRUE))),
    error = function(e) NULL
  )
  reason <- if (is.null(admitted)) {
    if (identical(option, "R")) {
      "disabled by `options(sibswift.candidate_kernel = 'R')`"
    } else {
      .cand_kernel_state$warned
    }
  } else {
    NULL
  }
  list(option = option, qualified = !is.null(admitted), reason = reason)
}

.h3_native_status <- function() {
  option <- getOption(.pkg_opt("h3_family_model"), "r")
  entry <- tryCatch(.h3_admission(), error = function(e) NULL)
  verdict <- if (is.null(entry)) {
    list(qualified = FALSE, reasons = "H3 admission record is unavailable")
  } else {
    tryCatch(
      .h3_qualify(entry, .cand_kernel_fp_env()),
      error = function(e) list(qualified = FALSE, reasons = conditionMessage(e))
    )
  }
  list(
    option = option,
    qualified = isTRUE(verdict$qualified),
    reasons = verdict$reasons
  )
}

.assign_native_status <- function() {
  list(
    compile_fp_safe = .sibswift_compile_fp_safe(),
    external_tools = .native_tool_status(),
    candidate = .candidate_native_status(),
    h3 = .h3_native_status()
  )
}
