.fs_split_info <- function() {
  tryCatch(.Call("fs_split_info_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
}

.fs_split_capability <- function(info = .fs_split_info()) {
  capability <- .fs_capability_check(info)
  fail <- function(reason) {
    list(eligible = FALSE, reason = reason, info = info, certified = FALSE,
         pointer = NULL, capability = capability)
  }
  if (!isTRUE(capability$eligible)) return(fail(capability$reason))
  pointer <- tryCatch(
    getNativeSymbolInfo("fs_split_cpp", PACKAGE = "sibswift")$address,
    error = function(e) NULL
  )
  if (is.null(pointer)) return(fail("native_symbol_unavailable"))
  certified <- .fs_profile_certified(info)
  list(
    eligible = TRUE,
    reason = if (certified) "certified_profile" else "symbol_and_build_ready",
    info = info,
    certified = certified,
    pointer = pointer,
    capability = capability
  )
}

.fs_split_pointer <- function(.symbol = "fs_split_cpp") {
  if (!identical(.symbol, "fs_split_cpp")) {
    return(tryCatch(getNativeSymbolInfo(.symbol, PACKAGE = "sibswift")$address,
                    error = function(e) NULL))
  }
  status <- .fs_fused_state$split_status
  if (is.null(status) || !isTRUE(status$eligible)) return(NULL)
  status$pointer
}

.fs_split_request_shape_valid <- function(f, cnt1, max_size) {
  size <- length(f)
  if (isFALSE(all(c(
    size >= 4L, size <= 16L, length(max_size) == 1L,
    is.finite(max_size), size <= max_size,
    is.numeric(f)
  )))) {
    return(FALSE)
  }
  all(c(
    isFALSE(anyNA(f)), all(f == as.integer(f)),
    anyDuplicated(f) == 0L, all(f >= 1L & f <= length(cnt1))
  ))
}

.fs_split_kern_valid <- function(kern) {
  all(c(
    identical(kern$e, .001), identical(kern$delta, .001),
    identical(kern$floor_bits, 996),
    is.matrix(kern$lh), typeof(kern$lh) == "double",
    identical(dim(kern$lh), c(as.integer(kern$m), 3L)),
    kern$m >= 1L, kern$m <= 100000L, all(is.finite(kern$lh)),
    identical(dim(kern$lTE), c(4L, 3L, 3L)),
    all(is.finite(kern$lTE))
  ))
}

.fs_split_code_row <- function(kern, cnt) {
  if (isFALSE(all(c(
    is.matrix(cnt), isFALSE(is.object(cnt)), is.numeric(cnt)
  )))) {
    return(NULL)
  }
  if (isFALSE(all(c(
    identical(dim(cnt), c(4L, as.integer(kern$m))),
    isFALSE(anyNA(cnt)), isFALSE(any(cnt != 0 & cnt != 1)),
    isFALSE(any(colSums(cnt) != 1))
  )))) {
    return(NULL)
  }
  max.col(t(cnt), ties.method = "first")
}

.fs_split_inputs <- function(kern, f, other_fams, cnt1, stirling, nb, max_size) {
  if (!.fs_split_request_shape_valid(f, cnt1, max_size)) return(NULL)
  if (!.fs_split_kern_valid(kern)) return(NULL)
  size <- length(f)
  codes <- matrix(0L, size, kern$m)
  for (i in seq_along(f)) {
    row <- .fs_split_code_row(kern, cnt1[[f[i]]])
    if (is.null(row)) return(NULL)
    codes[i, ] <- row
  }
  log_a_of <- function(g) .fs_log_a_family(kern, Reduce(`+`, cnt1[g]))
  la_other <- lapply(other_fams, log_a_of)
  acc_other <- if (length(la_other)) Reduce(`+`, la_other) else matrix(0, kern$m, 3L)
  if (!all(is.finite(acc_other))) return(NULL)
  # Four counts in 0..16 use a fixed base-17 key, independent of family labels.
  # Preserve the installed crossprod rounding for each of the nine emission terms.
  index <- 0:(17L^4L - 1L)
  counts <- vapply(0:3, function(j) (index %/% 17L^j) %% 17L, numeric(length(index)))
  counts <- t(counts)
  dots <- matrix(0, length(index), 9L)
  for (a in 1:3) for (b in 1:3) {
    dots[, (a - 1L) * 3L + b] <- .fs_count_log_sum(counts, kern$lTE[, a, b])
  }
  list(codes = codes, lh = kern$lh, other = acc_other, dots = dots,
    price = .fs_block_bits(stirling, nb, length(other_fams) + 2L))
}

.fs_best_binary_split <- function(kern, f, other_fams, cnt1, stirling, nb, max_size = 16L) {
  cpp_required <- .fs_cpp_required()
  pointer <- tryCatch(.fs_split_pointer(), error = function(e) NULL)
  if (is.null(pointer) && cpp_required) {
    cli::cli_abort(c(
      "Native split scoring is required by `control$backend = \"cpp\"` but was not admitted.",
      "i" = "Use `control$backend = \"R\"` for the pure-R reference path."
    ))
  }
  if (!is.null(pointer)) {
    input <- tryCatch(.fs_split_inputs(kern, f, other_fams, cnt1, stirling, nb, max_size), error = function(e) NULL)
    if (is.null(input) && cpp_required) {
      cli::cli_abort(c(
        "The split candidate is outside the native split input contract.",
        "i" = "No pure-R retry is performed when `control$backend = \"cpp\"`."
      ))
    }
    if (!is.null(input)) {
      .fs_count_call("split")
      # Registered string entry, not a raw pointer: the pointer is still used
      # for admission/status, but the call itself must match the registration
      # table checked by `R CMD check`.
      result <- .Call(
        "fs_split_cpp",
        input$codes, input$lh, input$other, input$dots,
        as.double(input$price), FALSE,
        PACKAGE = .pkg_name()
      )
      if (is.null(result)) {
        cli::cli_abort(c(
          "Native split scoring returned no result after native dispatch.",
          "i" = "No pure-R retry is performed after a native computation failure.",
          "i" = "Use `control$backend = \"R\"` to request the pure-R path explicitly."
        ))
      }
      if (is.na(result$mask)) return(NULL)
      rest <- f[-1L]
      selected <- bitwAnd(result$mask, 2^(seq_along(rest) - 1L)) > 0L
      return(list(g1 = sort(c(f[1L], rest[selected])), g2 = rest[!selected], ll = result$ll,
        bits = -result$ll + input$price))
    }
  }
  .fs_best_binary_split_r(kern, f, other_fams, cnt1, stirling, nb, max_size)
}
