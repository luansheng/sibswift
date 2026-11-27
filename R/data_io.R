# ============================================================================
# data_io.R — Data input helpers for sibswift
# ============================================================================

#' @import cli
#' @import checkmate
#' @importFrom data.table fread
#' @useDynLib sibswift, .registration = TRUE
NULL

#' Validate genotype matrix contract
#'
#' Check that a genotype matrix satisfies the sibswift object contract:
#' unique sample IDs, unique marker IDs, and dosage encoding 0/1/2/NA.
#' `NA` is the missing call; `NaN` is rejected.
#'
#' @param genotype A genotype matrix.
#' @param arg Argument name used in error messages.
#' @return The input matrix, invisibly.
#' @keywords internal
.validate_genotype_matrix <- function(genotype, arg = "genotype") {
  checkmate::assert_matrix(genotype,
    mode = "numeric", min.rows = 1,
    min.cols = 1
  )

  if (any(is.nan(genotype))) {
    cli::cli_abort(c(
      "{.arg {arg}} must not contain NaN.",
      "i" = "Use NA for a missing genotype call."
    ))
  }

  sample_ids <- rownames(genotype)
  marker_ids <- colnames(genotype)

  if (is.null(sample_ids) || anyNA(sample_ids) || any(sample_ids == "") || anyDuplicated(sample_ids)) {
    cli::cli_abort(c(
      "{.arg {arg}} must have unique, non-missing row names.",
      "x" = "Sample IDs are required for all downstream alignment steps."
    ))
  }

  if (is.null(marker_ids) || anyNA(marker_ids) || any(marker_ids == "") || anyDuplicated(marker_ids)) {
    cli::cli_abort(c(
      "{.arg {arg}} must have unique, non-missing column names.",
      "x" = "Marker IDs are required for all downstream alignment steps."
    ))
  }

  valid_vals <- is.na(genotype) | genotype %in% c(0L, 1L, 2L)
  if (!all(valid_vals)) {
    cli::cli_abort(c(
      "{.arg {arg}} must use dosage encoding 0/1/2/NA.",
      "x" = "Found genotype values outside the supported encoding."
    ))
  }

  invisible(genotype)
}

# One individual's genotype vector with marker names retained. A base matrix
# row extraction drops names when the matrix has exactly one marker; parent
# genotype vectors must keep the marker axis even for a valid single-marker
# input.
.genotype_row <- function(genotype, individual_id) {
  value <- genotype[individual_id, , drop = TRUE]
  stats::setNames(unname(value), colnames(genotype))
}

#' Validate parent identifiers and family naming
#'
#' @param family A single parent entry.
#' @param family_name Expected family name from `names(parents)`.
#' @return The input family entry, invisibly.
#' @keywords internal
.validate_parent_ids <- function(family, family_name) {
  required_fields <- c("family_id", "sire_id", "dam_id", "sire_geno", "dam_geno")

  if (!all(required_fields %in% names(family))) {
    cli::cli_abort(c(
      "Each `parents` entry must contain the required fields.",
      "x" = sprintf("Family %s is missing one or more required fields.", family_name)
    ))
  }

  if (!identical(as.character(family$family_id), family_name)) {
    cli::cli_abort(c(
      "`names(parents)` must match each entry's `family_id`.",
      "x" = sprintf("Found mismatch for family %s.", family_name)
    ))
  }

  valid_id <- function(id) {
    length(id) == 1L && (is.na(id) || checkmate::test_string(id))
  }
  if (!valid_id(family$sire_id) || !valid_id(family$dam_id)) {
    cli::cli_abort("Each `parents` entry must contain scalar `sire_id` and `dam_id` strings or missing IDs.")
  }
  if (.has_id(family$sire_id) && .has_id(family$dam_id) &&
      identical(as.character(family$sire_id), as.character(family$dam_id))) {
    cli::cli_abort("A sire and dam cannot be the same individual.")
  }

  invisible(family)
}

#' Validate parent genotype vector types and lengths
#'
#' @param family A single parent entry.
#' @param family_name Expected family name from `names(parents)`.
#' @return The input family entry, invisibly.
#' @keywords internal
.validate_parent_geno_vectors <- function(family, family_name) {
  valid_vector <- function(geno, id) {
    if (is.null(geno)) {
      return(!.has_id(id))
    }
    is.atomic(geno) && !is.matrix(geno)
  }
  if (!valid_vector(family$sire_geno, family$sire_id) ||
      !valid_vector(family$dam_geno, family$dam_id)) {
    cli::cli_abort("Parent genotypes must be atomic vectors, or NULL only for an unavailable parent.")
  }

  if (!is.null(family$sire_geno) && !is.null(family$dam_geno) &&
      !identical(length(family$sire_geno), length(family$dam_geno))) {
    cli::cli_abort(c(
      "Parent genotype lengths must match within each family.",
      "x" = sprintf("Family %s has incompatible sire/dam genotype lengths.", family_name)
    ))
  }

  invalid_sire <- !is.na(family$sire_geno) & !family$sire_geno %in% c(0, 1, 2)
  invalid_dam <- !is.na(family$dam_geno) & !family$dam_geno %in% c(0, 1, 2)
  if (any(invalid_sire) || any(invalid_dam)) {
    cli::cli_abort("Parent genotype vectors must use dosage encoding 0/1/2/NA.")
  }

  invisible(family)
}

#' Validate parent marker names
#'
#' @param family A single parent entry.
#' @param family_name Expected family name from `names(parents)`.
#' @return The input family entry, invisibly.
#' @keywords internal
.validate_parent_marker_names <- function(family, family_name) {
  invalid_sire_markers <- if (is.null(family$sire_geno)) {
    .has_id(family$sire_id)
  } else {
    markers <- names(family$sire_geno)
    is.null(markers) || anyDuplicated(markers) || anyNA(markers)
  }
  invalid_dam_markers <- if (is.null(family$dam_geno)) {
    .has_id(family$dam_id)
  } else {
    markers <- names(family$dam_geno)
    is.null(markers) || anyDuplicated(markers) || anyNA(markers)
  }

  if (invalid_sire_markers || invalid_dam_markers) {
    cli::cli_abort(c(
      "Parent genotype vectors must carry unique marker names.",
      "x" = sprintf(
        "Family %s is missing marker names on `sire_geno` or `dam_geno`.",
        family_name
      )
    ))
  }

  invisible(family)
}

#' Validate parent genotype vectors
#'
#' @param family A single parent entry.
#' @param family_name Expected family name from `names(parents)`.
#' @return The input family entry, invisibly.
#' @keywords internal
.validate_parent_genotypes <- function(family, family_name) {
  .validate_parent_geno_vectors(family, family_name)
  .validate_parent_marker_names(family, family_name)

  invisible(family)
}

#' Validate a single parent entry
#'
#' Check that one family entry in an `sibswift_parents` object satisfies the
#' required field, naming, and marker constraints.
#'
#' @param family A single parent entry.
#' @param family_name Expected family name from `names(parents)`.
#' @return The input family entry, invisibly.
#' @keywords internal
.validate_parent_entry <- function(family, family_name) {
  .validate_parent_ids(family, family_name)
  .validate_parent_genotypes(family, family_name)
  .require_parent_id(family$sire_id, family$sire_geno, "sire_geno")
  .require_parent_id(family$dam_id, family$dam_geno, "dam_geno")

  invisible(family)
}

#' Validate parents object contract
#'
#' Check that a parent list contains the required fields, stable family names,
#' and marker-named parent genotype vectors.
#'
#' @param parents An `sibswift_parents` object or compatible named list.
#' @return The input parents object, invisibly.
#' @keywords internal
.validate_parents_object <- function(parents) {
  checkmate::assert_list(parents, min.len = 1)

  parent_names <- names(parents)
  if (is.null(parent_names) || anyNA(parent_names) || any(parent_names == "") || anyDuplicated(parent_names)) {
    cli::cli_abort(c(
      "`parents` must be a named list with unique family IDs.",
      "x" = "Use `names(parents) <- family_id`."
    ))
  }

  for (ii in seq_along(parents)) {
    .validate_parent_entry(parents[[ii]], parent_names[[ii]])
  }

  invisible(parents)
}

#' Align parent genotype vectors to genotype markers
#'
#' Reorder each family's `sire_geno` and `dam_geno` vectors to the supplied
#' marker order after checking that all markers are present.
#'
#' @param parents An `sibswift_parents` object or compatible named list.
#' @param marker_ids Character vector of marker IDs defining the target order.
#' @return A parents object aligned to `marker_ids`.
#' @keywords internal
.align_parents_to_markers <- function(parents, marker_ids) {
  .validate_parents_object(parents)

  aligned <- lapply(seq_along(parents), function(ii) {
    family <- parents[[ii]]
    missing_geno <- stats::setNames(rep(NA_real_, length(marker_ids)), marker_ids)
    if (is.null(family$sire_geno)) family$sire_geno <- missing_geno
    if (is.null(family$dam_geno)) family$dam_geno <- missing_geno

    missing_sire <- setdiff(marker_ids, names(family$sire_geno))
    missing_dam <- setdiff(marker_ids, names(family$dam_geno))

    if (length(missing_sire) > 0 || length(missing_dam) > 0) {
      cli::cli_abort(c(
        "Parent genotypes must contain all genotype markers.",
        "x" = sprintf(
          "Family %s is missing marker names required for alignment.",
          names(parents)[[ii]]
        )
      ))
    }

    family$sire_geno <- family$sire_geno[marker_ids]
    family$dam_geno <- family$dam_geno[marker_ids]
    family
  })

  names(aligned) <- names(parents)
  structure(aligned, class = class(parents))
}

#' Validate reference-sibling object contract
#'
#' Check that a reference-sibling object has required columns, stable IDs, and an
#' aligned genotype matrix in `attr(ref_sibs, "geno")`.
#'
#' @param ref_sibs An `sibswift_ref_sibs` object.
#' @param family_ids Optional candidate family IDs used to validate reference-sibling
#'   family membership.
#' @return The input reference-sibling object, invisibly.
#' @keywords internal
.validate_ref_sibs_object <- function(ref_sibs, family_ids = NULL) {
  checkmate::assert_class(ref_sibs, "sibswift_ref_sibs")

  required_cols <- c("individual_id", "family_id")
  if (!all(required_cols %in% names(ref_sibs))) {
    cli::cli_abort(c(
      "`ref_sibs` must contain required columns.",
      "x" = "Required columns: {.field {required_cols}}"
    ))
  }

  if (anyNA(ref_sibs$individual_id) || any(ref_sibs$individual_id == "") || anyDuplicated(ref_sibs$individual_id)) {
    cli::cli_abort("`ref_sibs$individual_id` must be unique and non-missing.")
  }

  if (anyNA(ref_sibs$family_id) || any(ref_sibs$family_id == "")) {
    cli::cli_abort("`ref_sibs$family_id` must be non-missing.")
  }

  if (!"weight" %in% names(ref_sibs)) {
    cli::cli_abort("`ref_sibs` must contain a numeric `weight` column.")
  }
  .validate_ref_sib_weights(ref_sibs$weight)

  if (!is.null(family_ids) && !all(ref_sibs$family_id %in% family_ids)) {
    missing_families <- unique(setdiff(ref_sibs$family_id, family_ids))
    cli::cli_abort(c(
      "Reference sibling family IDs must exist in the candidate family set.",
      "x" = sprintf("Unknown reference-sibling families: %s", paste(missing_families, collapse = ", "))
    ))
  }

  ref_sib_geno <- attr(ref_sibs, "geno")
  if (!is.matrix(ref_sib_geno)) {
    cli::cli_abort("`ref_sibs` must carry a genotype matrix in `attr(ref_sibs, \"geno\")`.")
  }
  if (!identical(nrow(ref_sib_geno), nrow(ref_sibs))) {
    cli::cli_abort("`attr(ref_sibs, \"geno\")` must have one row per reference-sibling record.")
  }
  if (nrow(ref_sib_geno) > 0L) {
    .validate_genotype_matrix(ref_sib_geno, arg = "attr(ref_sibs, \"geno\")")
    if (is.null(rownames(ref_sib_geno)) || anyDuplicated(rownames(ref_sib_geno)) || anyNA(rownames(ref_sib_geno))) {
      cli::cli_abort("`attr(ref_sibs, \"geno\")` must have unique row names matching `individual_id`.")
    }
    if (!identical(rownames(ref_sib_geno), as.character(ref_sibs$individual_id))) {
      cli::cli_abort("`attr(ref_sibs, \"geno\")` rows must be in the same order as `ref_sibs$individual_id`.")
    }
  } else {
    .validate_marker_column_names(colnames(ref_sib_geno))
  }

  invisible(ref_sibs)
}

#' Align reference-sibling genotype matrix to genotype markers
#'
#' Reorder the reference-sibling genotype submatrix to the supplied marker order after
#' checking that all required reference-sibling IDs and marker IDs are present.
#'
#' @param ref_sibs An `sibswift_ref_sibs` object.
#' @param marker_ids Character vector of marker IDs defining the target order.
#' @return A reference-sibling object aligned to `marker_ids`.
#' @keywords internal
.align_ref_sibs_to_markers <- function(ref_sibs, marker_ids) {
  ref_sib_geno <- attr(ref_sibs, "geno")

  missing_ref_sib_ids <- setdiff(ref_sibs$individual_id, rownames(ref_sib_geno))
  if (length(missing_ref_sib_ids) > 0) {
    cli::cli_abort(c(
      "Reference-sibling genotype matrix must contain all reference-sibling individuals.",
      "x" = sprintf("Missing reference-sibling IDs: %s", paste(missing_ref_sib_ids, collapse = ", "))
    ))
  }

  if (is.null(colnames(ref_sib_geno)) || anyDuplicated(colnames(ref_sib_geno)) || anyNA(colnames(ref_sib_geno))) {
    cli::cli_abort("`attr(ref_sibs, \"geno\")` must have unique marker names.")
  }

  missing_markers <- setdiff(marker_ids, colnames(ref_sib_geno))
  if (length(missing_markers) > 0) {
    cli::cli_abort(c(
      "Reference-sibling genotype matrix must contain all genotype markers.",
      "x" = sprintf("Missing markers: %s", paste(missing_markers, collapse = ", "))
    ))
  }

  attr(ref_sibs, "geno") <- ref_sib_geno[ref_sibs$individual_id, marker_ids, drop = FALSE]
  ref_sibs
}

# Pure-R truth oracle for the compiled byte validator. This is also the
# production strict-reader route when the compiled validator is unavailable.
.validate_genotype_delimited_file_r <- function(file, sep) { # nolint: object_length_linter. # fixed portability name.
  sep_code <- .strict_reader_sep(file, sep)
  con <- base::file(file, open = "rb")
  on.exit(close(con))
  st <- .strict_reader_state()
  offset <- 0L
  repeat {
    raw <- readBin(con, "raw", n = 1048576L)
    if (!length(raw)) break
    chunk <- .strict_reader_bytes(raw, offset)
    offset <- chunk$offset
    if (chunk$skip) next
    st <- .strict_reader_scan(st, chunk$bytes, sep_code, offset)
    st$previous <- utils::tail(chunk$bytes, 1L)
    offset <- offset + length(chunk$bytes)
  }
  .strict_reader_finish(st)
}

.strict_reader_abort <- function(fmt, ...) {
  message <- sprintf(fmt, ...) # nolint: object_usage_linter. # read by cli glue on the next line.
  cli::cli_abort("{message}")
}

.strict_reader_sep <- function(file, sep) {
  if (!sep %in% c(",", "\t")) {
    .strict_reader_abort("Strict genotype reading supports only comma or tab separators.")
  }
  if (grepl("\\.(gz|bz2|xz|zip|zst|zstd|7z)$", file, ignore.case = TRUE)) {
    .strict_reader_abort("Strict genotype reading requires an ordinary uncompressed CSV or TSV text file.")
  }
  utf8ToInt(sep)
}

.strict_reader_state <- function() {
  list(
    state = "plain", field_text = FALSE, active = FALSE, fields = 1L,
    records = 0L, expected = NULL, previous = 0L
  )
}

.strict_reader_bytes <- function(raw, offset) {
  bytes <- as.integer(raw)
  initial <- offset == 0L
  if (initial && identical(utils::head(bytes, 3L), c(239L, 187L, 191L))) {
    bytes <- bytes[-seq_len(3L)]
    offset <- 3L
    if (!length(bytes)) {
      return(list(bytes = bytes, offset = offset, skip = TRUE))
    }
  }
  if (initial) {
    signatures <- list(
      c(31L, 139L), c(66L, 90L, 104L), c(253L, 55L, 122L, 88L, 90L, 0L),
      c(80L, 75L, 3L, 4L), c(40L, 181L, 47L, 253L), c(55L, 122L, 188L, 175L, 39L, 28L)
    )
    compressed <- vapply(signatures, function(sig) identical(utils::head(bytes, length(sig)), sig), logical(1))
    if (any(compressed)) {
      .strict_reader_abort("Strict genotype reading requires an ordinary uncompressed CSV or TSV text file.")
    }
  }
  if (any(bytes == 0L)) {
    .strict_reader_abort(
      "Malformed genotype delimited file: NUL byte at byte %.0f",
      offset + which(bytes == 0L)[1L]
    )
  }
  list(bytes = bytes, offset = offset, skip = FALSE)
}

.strict_reader_rows <- function(st, widths) {
  if (!length(widths)) {
    return(st)
  }
  if (is.null(st$expected)) {
    st$expected <- widths[1L]
  }
  bad <- which(widths != st$expected)
  if (length(bad)) {
    .strict_reader_abort(
      "Malformed genotype delimited file record %d: %d fields, expected %d",
      st$records + bad[1L], widths[bad[1L]], st$expected
    )
  }
  st$records <- st$records + length(widths)
  st
}

.strict_reader_plain <- function(st, bytes, sep_code) {
  prev <- c(st$previous, bytes[-length(bytes)])
  ends <- which(bytes == 13L | (bytes == 10L & prev != 13L))
  delimiters <- which(bytes == sep_code)
  counts <- tabulate(findInterval(delimiters, ends) + 1L, nbins = length(ends) + 1L)
  if (length(ends)) {
    widths <- counts[seq_along(ends)] + 1L
    widths[1L] <- counts[1L] + st$fields
    st <- .strict_reader_rows(st, widths)
    st$fields <- utils::tail(counts, 1L) + 1L
  } else {
    st$fields <- st$fields + counts[1L]
  }
  separators <- which(bytes %in% c(sep_code, 10L, 13L))
  start <- if (length(separators)) utils::tail(separators, 1L) + 1L else 1L
  text <- if (start <= length(bytes)) {
    any(!bytes[start:length(bytes)] %in% c(9L, 11L, 12L, 32L))
  } else {
    FALSE
  }
  st$field_text <- if (length(separators)) text else st$field_text || text
  st$active <- !utils::tail(bytes, 1L) %in% c(10L, 13L)
  st
}

.strict_reader_quoted <- function(st, bytes, sep_code, offset) {
  for (i in seq_along(bytes)) {
    ch <- bytes[i]
    separator <- ch %in% c(sep_code, 10L, 13L)
    white <- ch %in% c(9L, 11L, 12L, 32L)
    if (st$state == "quoted") {
      if (ch == 34L) st$state <- "after_quote"
      st$active <- TRUE
    } else if (st$state == "after_quote" && ch == 34L) {
      st$state <- "quoted"
      st$active <- TRUE
    } else if (separator) {
      if (ch == sep_code) {
        st$fields <- st$fields + 1L
        st$active <- TRUE
      } else if (!(ch == 10L && st$previous == 13L)) {
        st <- .strict_reader_rows(st, st$fields)
        st$fields <- 1L
        st$active <- FALSE
      }
      st$state <- "plain"
      st$field_text <- FALSE
    } else if (st$state %in% c("after_quote", "closed")) {
      if (!white) {
        .strict_reader_abort("Malformed genotype delimited file: text after closing quote at byte %d", offset + i)
      }
      st$state <- "closed"
      st$active <- TRUE
    } else if (ch == 34L) {
      if (st$field_text) {
        .strict_reader_abort("Malformed genotype delimited file: quote inside unquoted field at byte %d", offset + i)
      }
      st$state <- "quoted"
      st$active <- TRUE
    } else {
      st$field_text <- st$field_text || !white
      st$active <- TRUE
    }
    st$previous <- ch
  }
  st
}

.strict_reader_scan <- function(st, bytes, sep_code, offset) {
  if (!any(bytes == 34L) && st$state == "plain") {
    .strict_reader_plain(st, bytes, sep_code)
  } else if (!any(bytes == 34L) && st$state == "quoted") {
    st$active <- TRUE
    st
  } else {
    .strict_reader_quoted(st, bytes, sep_code, offset)
  }
}

.strict_reader_finish <- function(st) {
  if (st$state == "quoted") {
    .strict_reader_abort("Malformed genotype delimited file: unterminated quoted field")
  }
  if (st$active) {
    st <- .strict_reader_rows(st, st$fields)
  }
  if (!st$records) {
    .strict_reader_abort("Genotype delimited file has no header or data")
  }
  list(records = st$records, fields = st$expected)
}

.strict_validator_available <- function() {
  is.loaded("sibswift_validate_chunk", PACKAGE = "sibswift")
}

# The backend is chosen once per file. "auto" uses the compiled validator when
# this build registers it and the pure R route otherwise. A native computation
# error aborts the read; it never falls back to R after partial compiled work.
.strict_validator_backend <- function() {
  requested <- getOption("sibswift.strict_validator", "auto")
  if (!is.character(requested) || length(requested) != 1L || is.na(requested) ||
      !requested %in% c("auto", "compiled", "r")) {
    cli::cli_abort('`options(sibswift.strict_validator)` must be "auto", "compiled" or "r".')
  }
  if (identical(requested, "r")) {
    return("r")
  }
  available <- .strict_validator_available()
  if (identical(requested, "compiled") && !available) {
    cli::cli_abort("The compiled strict genotype validator is not available in this build.")
  }
  if (available) "compiled" else "r"
}

# Validate record structure in bounded raw chunks; fread remains the field decoder.
.validate_genotype_delimited_file <- function(file, sep) { # nolint: object_length_linter. # fixed portability name.
  if (identical(.strict_validator_backend(), "r")) {
    return(.validate_genotype_delimited_file_r(file, sep))
  }
  sep_code <- .strict_reader_sep(file, sep)
  con <- base::file(file, open = "rb")
  on.exit(close(con))
  st <- .strict_reader_state()
  offset <- 0L
  state_code <- function(x) switch(x, plain = 0L, quoted = 1L, after_quote = 2L, closed = 3L)
  state_name <- c("plain", "quoted", "after_quote", "closed")
  repeat {
    raw <- readBin(con, "raw", n = 1048576L)
    if (!length(raw)) break
    chunk <- .strict_reader_bytes(raw, offset)
    offset <- chunk$offset
    if (chunk$skip) next
    res <- .Call(
      "sibswift_validate_chunk", chunk$bytes, as.integer(sep_code),
      state_code(st$state), as.integer(st$field_text), as.integer(st$active),
      as.integer(st$fields), as.integer(st$records),
      as.integer(if (is.null(st$expected)) 0L else st$expected),
      as.integer(st$previous)
    )
    if (res[8L] != 0L) {
      if (res[8L] == 1L) {
        .strict_reader_abort(
          "Malformed genotype delimited file record %d: %d fields, expected %d",
          res[10L], res[11L], res[12L]
        )
      }
      if (res[8L] == 2L) {
        .strict_reader_abort(
          "Malformed genotype delimited file: text after closing quote at byte %d",
          offset + res[9L]
        )
      }
      .strict_reader_abort(
        "Malformed genotype delimited file: quote inside unquoted field at byte %d",
        offset + res[9L]
      )
    }
    st$state <- state_name[res[1L] + 1L]
    st$field_text <- res[2L] == 1L
    st$active <- res[3L] == 1L
    st$fields <- res[4L]
    st$records <- res[5L]
    st$expected <- if (res[6L] == 0L) NULL else res[6L]
    st$previous <- res[7L]
    offset <- offset + length(chunk$bytes)
  }
  .strict_reader_finish(st)
}


.genotype_token_details <- function(tokens, invalid, ids, markers) {
  positions <- utils::head(which(invalid, arr.ind = TRUE), 3L)
  quote <- function(x) encodeString(substr(as.character(x), 1L, 80L), quote = '"')
  paste(vapply(seq_len(nrow(positions)), function(i) {
    row <- positions[i, 1L]
    col <- positions[i, 2L]
    sprintf("individual %s (row %d), marker %s (column %d), token %s",
            quote(ids[row]), row, quote(markers[col]), col, quote(tokens[row, col]))
  }, character(1)), collapse = "; ")
}

# Normalize bytes read from delimited files or supplied matrices to UTF-8.
# fread returns non-ASCII UTF-8 bytes with Encoding "unknown" when the locale
# does not force a mark; base order(method = "radix") and regex trimws reject
# such strings. Valid UTF-8 is marked in place; otherwise the bytes are treated
# as Latin-1, the legacy fallback for genotype files.
.sibswift_utf8 <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  x <- as.character(x)
  if (!length(x)) {
    return(x)
  }
  latin <- !is.na(x) & Encoding(x) == "latin1"
  if (any(latin)) {
    x[latin] <- iconv(x[latin], from = "latin1", to = "UTF-8")
    Encoding(x[latin]) <- "UTF-8"
  }
  non_ascii <- !is.na(x) & grepl("[^\\x01-\\x7F]", x, perl = TRUE, useBytes = TRUE)
  need <- !is.na(x) & Encoding(x) %in% c("unknown", "bytes") & non_ascii
  if (!any(need)) {
    return(x)
  }
  idx <- which(need)
  valid <- validUTF8(x[idx])
  ok <- !is.na(valid) & valid
  if (any(ok)) {
    Encoding(x[idx[ok]]) <- "UTF-8"
  }
  bad <- idx[!ok]
  if (length(bad)) {
    converted <- iconv(x[bad], from = "latin1", to = "UTF-8")
    if (anyNA(converted)) {
      cli::cli_abort("Sample and marker names must be valid UTF-8 or Latin-1 text.")
    }
    x[bad] <- converted
    Encoding(x[bad]) <- "UTF-8"
  }
  x
}

.read_genotype_header <- function(file, sep) {
  header <- tryCatch(
    data.table::fread(
      file, sep = sep, header = FALSE, nrows = 1L,
      colClasses = "character", stringsAsFactors = FALSE, na.strings = NULL,
      strip.white = FALSE, check.names = FALSE, data.table = FALSE,
      showProgress = FALSE
    ),
    error = function(e) {
      cli::cli_abort("Cannot parse genotype header: {substr(conditionMessage(e), 1L, 240L)}")
    }
  )
  if (nrow(header) != 1L || ncol(header) < 1L) {
    cli::cli_abort("Genotype file does not contain a readable header row.")
  }
  unname(.strict_unquote(as.character(header[1L, ])))
}

.read_genotype_fields <- function(file, sep, header, strict) {
  if (strict) {
    return(.read_genotype_strict_fields(file, sep, header))
  }
  .read_genotype_default_fields(file, sep, header)
}

.read_genotype_strict_fields <- function(file, sep, header) {
  shape <- .validate_genotype_delimited_file(file, sep)
  parser_warnings <- character()
  parsed <- withCallingHandlers(
    tryCatch(
      data.table::fread(file, sep = sep, header = FALSE, skip = 0L, data.table = FALSE,
                        colClasses = "character", na.strings = NULL, strip.white = FALSE,
                        fill = FALSE, blank.lines.skip = FALSE, check.names = FALSE, showProgress = FALSE),
      error = function(e) e
    ),
    warning = function(w) {
      parser_warnings <<- c(parser_warnings, substr(conditionMessage(w), 1L, 240L))
      invokeRestart("muffleWarning")
    }
  )
  if (inherits(parsed, "error") || length(parser_warnings)) {
    # fread cannot parse some valid RFC-4180 quoted fields (for example a
    # field containing both a separator and an embedded newline). Fall back to
    # base R only for those inputs; the byte validator still fixes the record
    # shape. Aborting inside the warning handler would leave data.table's
    # global fread session dirty for the next file.
    fallback <- .strict_genotype_fallback(file, sep, shape)
    if (is.null(fallback)) {
      if (inherits(parsed, "error")) {
        cli::cli_abort("Cannot parse strict genotype input: {substr(conditionMessage(parsed), 1L, 240L)}")
      }
      cli::cli_abort("Strict genotype parser warning: {parser_warnings[[1L]]}")
    }
    dat <- fallback
  } else {
    dat <- parsed
  }
  if (nrow(dat) != shape$records || ncol(dat) != shape$fields) {
    cli::cli_abort("Strict genotype parser dimensions disagree with validated records.")
  }
  if (ncol(dat) < 2L) {
    cli::cli_abort("Genotype input requires at least one sample and one marker.")
  }
  if (nrow(dat) <= as.integer(header)) {
    cli::cli_abort("Genotype file contains no sample rows.")
  }
  dat[] <- lapply(dat, .sibswift_utf8)
  # fread only recognizes an opening quote at the field start. The validator
  # also treats whitespace followed by a quote as an opening quote, so strip
  # that whitespace and the outer quotes here; inner whitespace in unquoted
  # fields is preserved. Doubled escapes are decoded once below.
  dat[] <- lapply(dat, .strict_unquote)
  dat[] <- lapply(dat, function(x) gsub('""', '"', x, fixed = TRUE))
  markers <- if (header) unname(as.character(dat[1L, -1L, drop = FALSE])) else names(dat)[-1L]
  if (header) dat <- dat[-1L, , drop = FALSE]
  list(ids = dat[[1L]], markers = markers, tokens = as.matrix(dat[, -1L, drop = FALSE]), values = NULL)
}

.read_genotype_default_fields <- function(file, sep, header) {
  # Let fread type the genotype columns and force only the ID column to
  # character. A separate one-row read retains the header text even when a
  # field is blank or literally "NA"; fread's typed read would otherwise
  # repair the name to V2 or turn it into a missing value.
  header_fields <- if (header) .read_genotype_header(file, sep) else NULL
  dat <- data.table::fread(file, sep = sep, header = header,
                          stringsAsFactors = FALSE, check.names = FALSE,
                          colClasses = list(character = 1L),
                          na.strings = c("", "NA"), strip.white = FALSE,
                          data.table = FALSE)
  chr <- vapply(dat[, -1L, drop = FALSE], is.character, logical(1))
  logical_cols <- vapply(dat[, -1L, drop = FALSE], is.logical, logical(1))
  ids <- .sibswift_utf8(dat[[1L]])
  markers <- if (header) {
    .sibswift_utf8(header_fields[-1L])
  } else {
    .sibswift_utf8(names(dat)[-1L])
  }
  if (header && length(markers) != ncol(dat) - 1L) {
    cli::cli_abort("Genotype header and data rows do not have the same number of fields.")
  }
  if (any(chr) || any(logical_cols)) {
    # A typed read cannot recover the original token text (and invalid bytes
    # can abort numeric coercion). Re-read as character for the diagnostic
    # warning; valid files stay on the fast typed path.
    return(.read_genotype_chars(file, sep, header, markers = markers))
  }
  geno <- as.matrix(dat[, -1L, drop = FALSE])
  suppressWarnings(storage.mode(geno) <- "double")
  invalid <- !is.na(geno) & !geno %in% c(0, 1, 2)
  if (any(invalid) || any(is.nan(geno), na.rm = TRUE)) {
    return(.read_genotype_chars(file, sep, header, markers = markers))
  }
  list(ids = ids, markers = markers, tokens = NULL, values = geno)
}

.read_genotype_chars <- function(file, sep, header, markers = NULL) {
  char_dat <- data.table::fread(file, sep = sep, header = header,
                               stringsAsFactors = FALSE, check.names = FALSE,
                               colClasses = "character", data.table = FALSE, strip.white = FALSE)
  char_dat[] <- lapply(char_dat, .sibswift_utf8)
  if (is.null(markers)) {
    markers <- .sibswift_utf8(names(char_dat)[-1L])
  }
  list(
    ids = char_dat[[1L]], markers = markers,
    tokens = as.matrix(char_dat[, -1L, drop = FALSE]), values = NULL
  )
}

# The byte validator accepts whitespace before an opening quote; fread leaves
# such a field literal. Strip the outer whitespace and quote pair, preserving
# the inner bytes so the single doubled-escape pass below remains correct.
.strict_unquote <- function(x) {
  rx <- "^(?s)[ \\t\\v\\f]*\"(.*)\"[ \\t\\v\\f]*$"
  hit <- grepl(rx, x, perl = TRUE)
  if (any(hit)) {
    x[hit] <- sub(rx, "\\1", x[hit], perl = TRUE)
  }
  x
}

# Base R fallback for strict files that fread repairs or rejects. The validated
# record/field counts are the contract; anything else is still an error.
.strict_genotype_fallback <- function(file, sep, shape) {
  if (nchar(sep) != 1L) {
    return(NULL)
  }
  alt <- tryCatch(
    utils::read.table(file,
      header = FALSE, sep = sep, quote = "\"", comment.char = "",
      colClasses = "character", strip.white = TRUE, stringsAsFactors = FALSE,
      check.names = FALSE, fill = FALSE, blank.lines.skip = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(alt) || nrow(alt) != shape$records || ncol(alt) != shape$fields) {
    return(NULL)
  }
  alt
}

.validate_genotype_identifiers <- function(ids, markers) {
  if (length(ids) == 0L) {
    cli::cli_abort("Genotype file contains no sample rows.")
  }
  if (length(markers) == 0L) {
    cli::cli_abort("Genotype file contains no marker columns.")
  }
  blank_ids <- is.na(ids) |
    !nzchar(trimws(ids, whitespace = "[\\h\\v]"))
  blank_markers <- is.na(markers) |
    !nzchar(trimws(markers, whitespace = "[\\h\\v]"))
  reserved_ids <- !is.na(ids) &
    trimws(ids, whitespace = "[\\h\\v]") == "NA"
  reserved_markers <- !is.na(markers) &
    trimws(markers, whitespace = "[\\h\\v]") == "NA"
  if (any(blank_ids) || any(reserved_ids) || anyDuplicated(ids)) {
    cli::cli_abort(paste0(
      "Genotype file must contain unique, non-missing individual IDs in the ",
      "first column; blank or literal NA IDs are not allowed."
    ))
  }
  if (is.null(markers) || any(blank_markers) || any(reserved_markers) ||
      anyDuplicated(markers)) {
    cli::cli_abort(
      "Genotype file must contain unique, non-missing marker names; blank or literal NA header fields are not allowed."
    )
  }
  invisible(NULL)
}

.genotype_values <- function(tokens, values, ids, markers, strict) {
  if (is.null(tokens)) {
    invalid <- !is.na(values) & !values %in% c(0, 1, 2)
    if (any(invalid)) {
      raw <- matrix(as.character(values), nrow(values), ncol(values))
      details <- .genotype_token_details(raw, invalid, ids, markers)
      cli::cli_warn(c(
        "Genotype matrix contains values other than 0, 1, 2, or NA.",
        "i" = "Non-standard values will be treated as missing.",
        "x" = details
      ))
      values[invalid] <- NA_real_
    }
    return(as.integer(values))
  }

  normalized <- matrix(trimws(tokens, whitespace = "[\\h\\v]"), nrow(tokens), ncol(tokens))
  missing <- is.na(normalized) | normalized %in% c("", "NA")
  if (strict) {
    invalid <- !missing & !normalized %in% c("0", "1", "2")
    if (any(invalid)) {
      # The details string is interpolated by cli glue on the next line.
      details <- .genotype_token_details(tokens, invalid, ids, markers) # nolint: object_usage_linter.
      cli::cli_abort(c("Genotype input contains invalid original tokens in strict mode.", "x" = "{details}"))
    }
    return(match(normalized, c("0", "1", "2")) - 1L)
  }

  values <- rep(NA_real_, length(normalized))
  # Report failed parses and invalid dosages once, with their original fields.
  values[!missing] <- withCallingHandlers(as.numeric(normalized[!missing]), warning = function(w) {
    invokeRestart("muffleWarning")
  })
  invalid <- !missing & (is.na(values) | !values %in% c(0L, 1L, 2L))
  if (any(invalid)) {
    details <- .genotype_token_details(tokens, invalid, ids, markers)
    cli::cli_warn(c(
      "Genotype matrix contains values other than 0, 1, 2, or NA.",
      "i" = "Non-standard values will be treated as missing.",
      "x" = "{details}"
    ))
    values[invalid] <- NA_real_
  }
  as.integer(values)
}

#' Read genotype dosage matrix
#'
#' Read a genotype matrix in dosage format (0/1/2, NA for missing).
#' Rows are individuals, columns are SNP markers.
#'
#' @param file Path to a CSV/TSV file. First column is individual ID,
#'   remaining columns are SNP dosage values (0, 1, 2, or NA).
#' @param sep Field separator (default: comma).
#' @param header Logical; does the file contain a header row? Default TRUE.
#' @param strict Scalar logical. If `TRUE`, reject invalid original genotype
#'   strings and malformed input. If `FALSE` (default), warn and replace invalid
#'   values with missing values, retaining legacy numeric-text acceptance.
#' @return An integer dosage matrix with rownames = individual IDs and
#'   colnames = marker names. Values are `0L`, `1L`, `2L`, or `NA_integer_`.
#' @details
#' Both modes accept uppercase `NA` and empty or whitespace-only genotype fields
#' as missing. Surrounding genotype whitespace is allowed. The default mode also
#' accepts numeric text such as `1.0` or `1e0`; nonmissing text such as `AA`,
#' logical `TRUE`/`FALSE`, fractional dosages, and out-of-range values produce a
#' bounded warning that identifies original values and their individual/marker
#' positions. Logical values are never recoded as 1/0 dosage; the default mode
#' stores them as missing after the warning, and strict mode rejects them.
#'
#' Strict mode accepts only the literal dosage strings `0`, `1`, and `2`, plus
#' the missing forms above. It supports ordinary uncompressed CSV/TSV files with
#' `sep = ","` or `sep = "\t"`, quoted fields, CRLF, and no final newline.
#' An initial UTF-8 byte-order mark is recognized as encoding metadata.
#' The first column's header can have any label.
#'
#' Sample and marker identifiers are preserved as text in both modes. The
#' default reader does not trim surrounding whitespace from identifiers and does
#' not generate `V2`, `V3`, ... names for blank header fields. Blank identifiers,
#' a literal header/ID `NA`, and duplicate identifiers are errors in both modes.
#' With `header = FALSE`, marker names retain the generated `V2`, `V3`, ...
#' convention. Both modes remove outer quote pairs from header fields. The
#' default reader preserves doubled quote escapes, while strict mode decodes them.
#' Reconstruction preserves matrix IDs as supplied without decoding them again.
#' This does not harmonize other table readers.
#' An empty file and a header without any sample row are errors in both modes.
#' Malformed quoting, ragged records,
#' embedded NUL bytes and parser repair/truncation warnings are strict-mode
#' errors.
#'
#' Strict record checking uses the compiled byte validator when the build
#' provides it and an equivalent pure R validator otherwise. Set
#' `options(sibswift.strict_validator = "r")` to force the pure R route for
#' diagnosis, or `"compiled"` to require the compiled route. A native
#' validation error aborts the read; it is not retried in R.
#'
#' All-missing rows or markers and single-sample files may be read; downstream
#' eligibility is a separate check. Strict reading cannot recover original text
#' already lost by an earlier import. Non-ASCII identifiers are normalized to
#' UTF-8; byte sequences that are not valid UTF-8 are treated as Latin-1, so
#' legacy files remain readable. Legacy formats remain available with
#' `strict = FALSE`.
#' @family data-io
#' @examples
#' # Create a temporary genotype file
#' tmp <- tempfile(fileext = ".csv")
#' geno_data <- data.frame(
#'   id = c("IND1", "IND2"),
#'   SNP1 = c(0, 1),
#'   SNP2 = c(2, 1)
#' )
#' write.csv(geno_data, tmp, row.names = FALSE)
#' geno <- read_genotype(tmp)
#' unlink(tmp)
#' @export
read_genotype <- function(file, sep = ",", header = TRUE, strict = FALSE) {
  checkmate::assert_string(file)
  checkmate::assert_file_exists(file)
  checkmate::assert_string(sep)
  checkmate::assert_flag(header)
  checkmate::assert_flag(strict)

  size <- file.info(file)$size
  if (is.null(size) || is.na(size) || size == 0) {
    cli::cli_abort("Genotype file is empty; expected a header and at least one sample row.")
  }

  cli::cli_alert_info("Reading genotype file: {.file {file}}")
  fields <- .read_genotype_fields(file, sep, header, strict)
  ids <- fields$ids
  markers <- fields$markers
  .validate_genotype_identifiers(ids, markers)
  values <- .genotype_values(
    tokens = fields$tokens,
    values = fields$values,
    ids = ids,
    markers = markers,
    strict = strict
  )
  geno <- matrix(values, nrow = length(ids), ncol = length(markers), dimnames = list(ids, markers))
  storage.mode(geno) <- "integer"
  .validate_genotype_matrix(geno)

  cli::cli_alert_success("Read {nrow(geno)} individual{?s} x {ncol(geno)} marker{?s}")
  geno
}

#' Read parents table
#'
#' Read a table of candidate families with parent genotypes.
#'
#' @param file Path to a CSV/TSV file with columns: family_id, sire_id,
#'   dam_id. A missing sire or dam ID denotes an unavailable parent.
#' @param genotype_matrix A genotype matrix (from \code{read_genotype()}) that
#'   includes every available sire and dam genotype.
#' @param sep Field separator (default: comma).
#' @return A list of class \code{sibswift_parents}, where each element is a
#'   list with \code{family_id}, \code{sire_id}, \code{dam_id},
#'   \code{sire_geno}, \code{dam_geno}. An unavailable parent has an `NA` ID
#'   and a marker-named all-`NA` genotype vector.
#' @family data-io
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' geno <- matrix(
#'   c(0, 1, 2, 1),
#'   nrow = 2,
#'   dimnames = list(c("SIRE1", "DAM1"), c("SNP1", "SNP2"))
#' )
#' write.csv(
#'   data.frame(family_id = "FAM1", sire_id = "SIRE1", dam_id = "DAM1"),
#'   tmp,
#'   row.names = FALSE
#' )
#' parents <- read_parents(tmp, geno)
#' parents$FAM1$sire_id
#' parents$FAM1$dam_geno
#' unlink(tmp)
#' @export
read_parents <- function(file, genotype_matrix, sep = ",") {
  checkmate::assert(
    checkmate::check_string(file),
    checkmate::check_class(file, "connection")
  )
  if (is.character(file)) checkmate::assert_file_exists(file)
  .validate_genotype_matrix(genotype_matrix, arg = "genotype_matrix")
  checkmate::assert_string(sep)

  if (is.character(file)) {
    cli::cli_alert_info("Reading parents file: {.file {file}}")
  }
  required_cols <- c("family_id", "sire_id", "dam_id")
  id_classes <- stats::setNames(rep("character", length(required_cols)), required_cols)
  dat <- if (is.character(file)) {
    data.table::fread(file,
      sep = sep, header = TRUE,
      stringsAsFactors = FALSE, colClasses = id_classes,
      data.table = FALSE
    )
  } else {
    utils::read.csv(file,
      sep = sep, header = TRUE,
      stringsAsFactors = FALSE, colClasses = id_classes
    )
  }
  if (!all(required_cols %in% names(dat))) {
    cli::cli_abort(c(
      "Parents file is missing required columns.",
      "x" = "Required: {.field {required_cols}}",
      "i" = "Found: {.field {names(dat)}}"
    ))
  }

  if (anyNA(dat$family_id) || any(dat$family_id == "") || anyDuplicated(dat$family_id)) {
    cli::cli_abort("Parents file must contain unique, non-missing `family_id` values.")
  }

  families <- lapply(seq_len(nrow(dat)), function(i) {
    fid <- dat$family_id[[i]]
    sid <- dat$sire_id[[i]]
    did <- dat$dam_id[[i]]
    missing_geno <- stats::setNames(
      rep(NA_real_, ncol(genotype_matrix)),
      colnames(genotype_matrix)
    )

    if (.has_id(sid) && !sid %in% rownames(genotype_matrix)) {
      cli::cli_abort("Sire {.val {sid}} not found in genotype matrix.")
    }
    if (.has_id(did) && !did %in% rownames(genotype_matrix)) {
      cli::cli_abort("Dam {.val {did}} not found in genotype matrix.")
    }

    list(
      family_id = fid,
      sire_id = if (.has_id(sid)) sid else NA_character_,
      dam_id = if (.has_id(did)) did else NA_character_,
      sire_geno = if (.has_id(sid)) genotype_matrix[sid, ] else missing_geno,
      dam_geno = if (.has_id(did)) genotype_matrix[did, ] else missing_geno
    )
  })
  names(families) <- vapply(families, `[[`, character(1), "family_id")
  .validate_parents_object(families)
  cli::cli_alert_success("Read {length(families)} candidate famil{?y/ies}")
  structure(families, class = "sibswift_parents")
}

#' Resolve role-table ID and role columns
#'
#' Normalize a role table to `parent_id` / `role` columns. The ID column may
#' be named `sample_id`, `individual_id`, `id`, or `parent_id`; the role
#' column must be named `role`. Role values are trimmed and upper-cased.
#'
#' @param dat A data.frame read from a role table.
#' @param arg Argument name used in error messages.
#' @return A data.frame with normalized `parent_id` and `role` columns.
#' @keywords internal
.resolve_role_table <- function(dat, arg = "role_table") {
  id_candidates <- c("sample_id", "individual_id", "id", "parent_id")
  id_col <- intersect(id_candidates, names(dat))[1L]
  if (is.na(id_col) || !"role" %in% names(dat)) {
    cli::cli_abort(c(
      "{.arg {arg}} is missing required columns.",
      "x" = "ID column must be one of {.field {id_candidates}}; role column must be {.field role}.",
      "i" = "Found: {.field {names(dat)}}"
    ))
  }

  out <- data.frame(
    parent_id = as.character(dat[[id_col]]),
    role = toupper(trimws(as.character(dat$role))),
    stringsAsFactors = FALSE
  )

  if (anyNA(out$parent_id) || any(out$parent_id == "")) {
    cli::cli_abort("{.arg {arg}} must contain non-missing individual IDs.")
  }
  if (anyNA(out$role) || any(out$role == "")) {
    cli::cli_abort("{.arg {arg}} must contain non-missing `role` values.")
  }

  out
}

#' Validate candidate genotype marker column names
#'
#' Marker column names must be present, unique, non-missing and non-empty:
#' a missing name forces positional alignment (silently wrong when the column
#' order differs), while a duplicated or empty name makes the by-name
#' alignment in `.align_optional_genotype()` silently pick the first
#' match. The criterion matches `.validate_genotype_matrix()`.
#'
#' @param marker_names Character vector of column names, or `NULL`.
#' @return The input, invisibly.
#' @keywords internal
.validate_marker_column_names <- function(marker_names) {
  if (is.null(marker_names) || anyNA(marker_names) ||
    any(marker_names == "") || anyDuplicated(marker_names)) {
    cli::cli_abort(c(
      "`attr(candidates, \"geno\")` must carry unique, non-missing marker IDs as column names.",
      "i" = "Unnamed or duplicated columns cannot be aligned to genotype markers without silent misordering."
    ))
  }
  invisible(marker_names)
}

#' Validate candidate parents object contract
#'
#' Check that a candidate parents catalog has required columns, stable IDs,
#' legal roles, and an aligned genotype matrix in `attr(candidates, "geno")`.
#'
#' @param candidates An `sibswift_candidate_parents` object.
#' @param n_markers Optional expected marker count for the genotype attribute.
#' @param marker_ids Optional expected marker IDs, in order. When supplied, the
#'   genotype attribute's columns must match exactly; equal values on a
#'   reordered or renamed axis are not the same source.
#' @return The input object, invisibly.
#' @keywords internal
.validate_candidate_parents <- function(candidates, n_markers = NULL,
                                        marker_ids = NULL) {
  checkmate::assert_class(candidates, "sibswift_candidate_parents")

  required_cols <- c("parent_id", "role")
  if (!all(required_cols %in% names(candidates))) {
    cli::cli_abort(c(
      "`candidates` must contain required columns.",
      "x" = "Required columns: {.field {required_cols}}"
    ))
  }

  if (anyNA(candidates$parent_id) || any(candidates$parent_id == "") || anyDuplicated(candidates$parent_id)) {
    cli::cli_abort("`candidates$parent_id` must be unique and non-missing.")
  }

  invalid_roles <- unique(setdiff(candidates$role, c("SIRE", "DAM")))
  if (length(invalid_roles) > 0L) {
    cli::cli_abort(c(
      "`candidates$role` must be one of {.val SIRE} or {.val DAM}.",
      "x" = "Found: {.val {invalid_roles}}"
    ))
  }

  candidate_geno <- attr(candidates, "geno")
  if (!is.matrix(candidate_geno)) {
    cli::cli_abort("`candidates` must carry a genotype matrix in `attr(candidates, \"geno\")`.")
  }
  if (!identical(nrow(candidate_geno), nrow(candidates))) {
    cli::cli_abort("`attr(candidates, \"geno\")` must have one row per candidate-parent record.")
  }
  .validate_marker_column_names(colnames(candidate_geno))
  if (nrow(candidate_geno) > 0L) {
    .validate_genotype_matrix(candidate_geno, arg = "attr(candidates, \"geno\")")
  }

  if (nrow(candidate_geno) > 0L) {
    invalid_rows <- is.null(rownames(candidate_geno)) ||
      anyDuplicated(rownames(candidate_geno)) || anyNA(rownames(candidate_geno))
    if (invalid_rows) {
      cli::cli_abort("`attr(candidates, \"geno\")` must have unique row names matching `parent_id`.")
    }
    if (!identical(rownames(candidate_geno), as.character(candidates$parent_id))) {
      cli::cli_abort("`attr(candidates, \"geno\")` rows must be in the same order as `candidates$parent_id`.")
    }
  }
  if (!is.null(n_markers) && !identical(ncol(candidate_geno), as.integer(n_markers))) {
    cli::cli_abort("`attr(candidates, \"geno\")` must have one column per genotype marker.")
  }
  if (!is.null(marker_ids) &&
      !identical(colnames(candidate_geno), as.character(marker_ids))) {
    cli::cli_abort(c(
      "`attr(candidates, \"geno\")` marker IDs do not match `genotype`.",
      "x" = .marker_axis_reason(
        colnames(candidate_geno), as.character(marker_ids)
      )
    ))
  }

  invisible(candidates)
}

#' Build a candidate parents catalog
#'
#' Take the union of sires and dams from a registered crosses object and
#' role-table individuals, deduplicate, and attach genotypes extracted from
#' the genotype matrix. Individuals appearing with conflicting roles across
#' sources abort rather than being silently resolved.
#'
#' @param parents Optional `sibswift_parents` object whose registered sires and
#'   dams enter the catalog.
#' @param role_table Optional data.frame with an individual ID column
#'   (`sample_id`, `individual_id`, or `id`) and a `role` column.
#' @param genotype A genotype matrix used to extract parent genotypes.
#' @return A data.frame of class `sibswift_candidate_parents` with columns
#'   `parent_id` and `role`, plus a `geno` attribute aligned to `parent_id`
#'   row order.
#' @keywords internal
.build_candidate_parents <- function(parents = NULL, role_table = NULL, genotype) {
  .validate_genotype_matrix(genotype)
  if (is.null(parents) && is.null(role_table)) {
    cli::cli_abort("At least one of `parents` or `role_table` must be provided.")
  }

  catalog <- data.frame(
    parent_id = character(0),
    role = character(0),
    stringsAsFactors = FALSE
  )
  if (!is.null(role_table)) {
    checkmate::assert_data_frame(role_table, min.rows = 1)
    catalog <- .resolve_role_table(role_table)
    duplicated_ids <- unique(catalog$parent_id[duplicated(catalog$parent_id)])
    if (length(duplicated_ids) > 0L) {
      cli::cli_abort(c(
        "`role_table` must contain unique individual IDs.",
        "x" = "Duplicated: {.val {duplicated_ids}}"
      ))
    }
  }

  registered <- data.frame(
    parent_id = character(0),
    role = character(0),
    stringsAsFactors = FALSE
  )
  if (!is.null(parents)) {
    .validate_parents_object(parents)
    registered_ids <- as.character(unlist(
      lapply(parents, function(family) c(family$sire_id, family$dam_id)),
      use.names = FALSE
    ))
    registered_roles <- rep(c("SIRE", "DAM"), times = length(parents))
    available <- vapply(registered_ids, .has_id, logical(1))
    registered <- data.frame(
      parent_id = registered_ids[available],
      role = registered_roles[available],
      stringsAsFactors = FALSE
    )
  }

  combined <- rbind(catalog, registered)
  combined <- combined[!duplicated(combined), , drop = FALSE]

  conflicted_ids <- unique(combined$parent_id[duplicated(combined$parent_id)])
  if (length(conflicted_ids) > 0) {
    cli::cli_abort(c(
      "Conflicting roles for candidate parents.",
      "x" = "{.val {conflicted_ids}} appear{?s/} with more than one role; resolve the role table or registered crosses."
    ))
  }

  invalid_roles <- unique(setdiff(combined$role, c("SIRE", "DAM")))
  if (length(invalid_roles) > 0) {
    cli::cli_abort(c(
      "Candidate parent roles must be {.val SIRE} or {.val DAM}.",
      "x" = "Found: {.val {invalid_roles}}"
    ))
  }

  missing_ids <- setdiff(combined$parent_id, rownames(genotype))
  if (length(missing_ids) > 0) {
    cli::cli_abort(c(
      "Candidate parents not found in genotype matrix.",
      "x" = "Missing: {.val {missing_ids}}"
    ))
  }

  candidates <- structure(combined,
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = genotype[combined$parent_id, , drop = FALSE]
  )
  .validate_candidate_parents(
    candidates,
    n_markers = ncol(genotype),
    marker_ids = colnames(genotype)
  )
  candidates
}

#' Read candidate parents catalog
#'
#' Read a role table and build the catalog of all genotyped, role-compatible
#' candidate parents, including individuals that do not appear in any
#' registered cross.
#'
#' @param file Path to a CSV/TSV file with an individual ID column
#'   (`sample_id`, `individual_id`, or `id`) and a `role` column.
#' @param genotype_matrix A genotype matrix (from \code{read_genotype()}) that
#'   includes candidate parent genotypes.
#' @param roles Roles eligible as candidate parents (default: both SIRE and
#'   DAM).
#' @param sep Field separator (default: comma).
#' @return A data.frame of class \code{sibswift_candidate_parents} with columns
#'   \code{parent_id} and \code{role}, and a \code{geno} attribute containing
#'   the candidate parent genotype sub-matrix aligned to \code{parent_id}.
#' @family data-io
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' geno <- matrix(
#'   c(0, 1, 2, 1, 0, 2),
#'   nrow = 3,
#'   dimnames = list(c("SIRE1", "DAM1", "D00714804"), c("SNP1", "SNP2"))
#' )
#' write.csv(
#'   data.frame(
#'     sample_id = c("SIRE1", "DAM1", "D00714804"),
#'     role = c("SIRE", "DAM", "SIRE")
#'   ),
#'   tmp,
#'   row.names = FALSE
#' )
#' candidates <- read_candidate_parents(tmp, geno)
#' unlink(tmp)
#' @export
read_candidate_parents <- function(file, genotype_matrix, roles = c("SIRE", "DAM"), sep = ",") {
  checkmate::assert(
    checkmate::check_string(file),
    checkmate::check_class(file, "connection")
  )
  if (is.character(file)) checkmate::assert_file_exists(file)
  .validate_genotype_matrix(genotype_matrix, arg = "genotype_matrix")
  checkmate::assert_subset(roles, c("SIRE", "DAM"), empty.ok = FALSE)
  checkmate::assert_string(sep)

  if (is.character(file)) {
    cli::cli_alert_info("Reading candidate parents file: {.file {file}}")
  }
  dat <- if (is.character(file)) {
    data.table::fread(file,
      sep = sep, header = TRUE,
      stringsAsFactors = FALSE, colClasses = "character",
      data.table = FALSE
    )
  } else {
    utils::read.csv(file,
      sep = sep, header = TRUE,
      stringsAsFactors = FALSE, colClasses = "character"
    )
  }

  role_table <- .resolve_role_table(dat, arg = "file")
  role_table <- role_table[role_table$role %in% roles, , drop = FALSE]
  if (nrow(role_table) == 0L) {
    cli::cli_abort("No candidate parents with role {.val {roles}} found in {.arg file}.")
  }

  candidates <- .build_candidate_parents(
    role_table = role_table,
    genotype = genotype_matrix
  )
  cli::cli_alert_success("Read {nrow(candidates)} candidate parent{?s}")
  candidates
}

#' Read reference-sibling table
#'
#' Read a table of reference-sibling individuals with known family assignments.
#'
#' @param file Path to a CSV/TSV file with columns: individual_id,
#'   family_id, and optionally weight.
#' @param genotype_matrix A genotype matrix that includes reference-sibling genotypes.
#' @param sep Field separator (default: comma).
#' @return A data.frame of class \code{sibswift_ref_sibs} with columns:
#'   individual_id, family_id, weight, and a \code{geno} attribute
#'   containing the reference-sibling genotype sub-matrix.
#' @family data-io
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' geno <- matrix(
#'   c(0, 1, 2, 1, 0, 2, 2, 1, 0),
#'   nrow = 3,
#'   dimnames = list(c("OFF1", "OFF2", "OTHER"), c("SNP1", "SNP2", "SNP3"))
#' )
#' write.csv(
#'   data.frame(
#'     individual_id = c("OFF1", "OFF2"),
#'     family_id = c("FAM1", "FAM1"),
#'     weight = c(1, 1)
#'   ),
#'   tmp,
#'   row.names = FALSE
#' )
#' ref_sibs <- read_ref_sibs(tmp, geno)
#' ref_sibs
#' attr(ref_sibs, "geno")
#' unlink(tmp)
#' @export
read_ref_sibs <- function(file, genotype_matrix, sep = ",") {
  checkmate::assert(
    checkmate::check_string(file),
    checkmate::check_class(file, "connection")
  )
  if (is.character(file)) checkmate::assert_file_exists(file)
  .validate_genotype_matrix(genotype_matrix, arg = "genotype_matrix")
  checkmate::assert_string(sep)

  if (is.character(file)) {
    cli::cli_alert_info("Reading reference-sibling file: {.file {file}}")
  }
  required_cols <- c("individual_id", "family_id")
  id_classes <- stats::setNames(rep("character", length(required_cols)), required_cols)
  dat <- if (is.character(file)) {
    data.table::fread(file,
      sep = sep, header = TRUE,
      stringsAsFactors = FALSE, colClasses = id_classes,
      data.table = FALSE
    )
  } else {
    utils::read.csv(file,
      sep = sep, header = TRUE,
      stringsAsFactors = FALSE, colClasses = id_classes
    )
  }
  if (!all(required_cols %in% names(dat))) {
    cli::cli_abort(c(
      "Reference-sibling file is missing required columns.",
      "x" = "Required: {.field {required_cols}}",
      "i" = "Found: {.field {names(dat)}}"
    ))
  }

  dat$individual_id <- as.character(dat$individual_id)
  dat$family_id <- as.character(dat$family_id)

  if (anyNA(dat$individual_id) || any(dat$individual_id == "") || anyDuplicated(dat$individual_id)) {
    cli::cli_abort("Reference-sibling file must contain unique, non-missing `individual_id` values.")
  }

  if (!"weight" %in% names(dat)) {
    dat$weight <- rep(1.0, nrow(dat))
  }

  missing_ids <- setdiff(dat$individual_id, rownames(genotype_matrix))
  if (length(missing_ids) > 0) {
    cli::cli_abort(c(
      "Reference-sibling individuals not found in genotype matrix.",
      "x" = "Missing: {.val {missing_ids}}"
    ))
  }

  ref_sib_geno <- genotype_matrix[dat$individual_id, , drop = FALSE]
  cli::cli_alert_success(
    sprintf(
      "Read %d reference siblings from %d families",
      nrow(dat),
      length(unique(dat$family_id))
    )
  )
  ref_sibs <- structure(dat,
    class = c("sibswift_ref_sibs", "data.frame"),
    geno = ref_sib_geno
  )
  .validate_ref_sibs_object(ref_sibs)
  ref_sibs
}

#' Simulate sibswift example data
#'
#' Generate a small simulated dataset for testing and demonstration.
#'
#' @param n_families Number of candidate families (default: 10).
#' @param n_snps Number of SNP markers (default: 500).
#' @param n_offspring_per_family Number of offspring per family (default: 10).
#' @param n_ref_sibs_per_family Number of reference siblings per family (default: 2).
#' @param n_unknown Number of unknown-family test individuals (default: 5).
#' @param n_unknown_families Number of complete held-out families that generate
#'   the unknown test individuals (default: 1). This must not exceed
#'   `n_unknown` when unknown individuals are requested.
#' @param n_shared_sire_families Number of candidate families, after the first,
#'   that reuse the first family's sire.
#' @param n_shared_dam_families Number of candidate families, after the shared
#'   sire families, that reuse the first family's dam.
#' @param n_duplicate_pairs Number of candidate families, after
#'   the first, that reuse both parents of the first family and are therefore
#'   genetically non-identifiable by autosomal markers.
#' @param ref_sib_mislabel_rate Fraction of reference-sibling individuals whose recorded
#'   family label is changed after genotype generation.
#' @param parent_error_rate Fraction of candidate families whose recorded sire
#'   ID is cyclically swapped after genotype generation.
#' @param ld_block_size Number of adjacent SNP columns copied from each latent
#'   independent marker. Values greater than one create controlled perfect-LD
#'   blocks for evidence-inflation tests.
#' @param missing_rate Proportion of missing genotypes (default: 0.01).
#' @param error_rate Genotyping error rate (default: 0.001).
#' @param seed Random seed for reproducibility.
#' @return A list with components: \code{genotype} (matrix), \code{parents}
#'   (data.frame), \code{ref_sibs} (data.frame), \code{true_labels}
#'   (named character vector), `unknown_family_labels` (the hidden held-out
#'   family of each unknown test individual), `true_parents`,
#'   `true_ref_sib_labels`, and named `marker_blocks`.
#' @family data-io
#' @examples
#' sim <- simulate_sibship_data(n_families = 3, n_snps = 100)
#' str(sim, max.level = 1)
#' @export
simulate_sibship_data <- function(n_families = 10, n_snps = 500,
                               n_offspring_per_family = 10,
                               n_ref_sibs_per_family = 2,
                               n_unknown = 5,
                               n_unknown_families = 1,
                               n_shared_sire_families = 0,
                               n_shared_dam_families = 0,
                               n_duplicate_pairs = 0,
                               ref_sib_mislabel_rate = 0,
                               parent_error_rate = 0,
                               ld_block_size = 1L,
                               missing_rate = 0.01,
                               error_rate = 0.001,
                               seed = 42) {
  .validate_sim_args(
    n_families, n_snps, n_offspring_per_family, n_ref_sibs_per_family,
    n_unknown, n_unknown_families, n_shared_sire_families,
    n_shared_dam_families, n_duplicate_pairs, ref_sib_mislabel_rate,
    parent_error_rate, ld_block_size, missing_rate, error_rate, seed
  )

  cli::cli_alert_info(
    "Simulating data: {n_families} famil{?y/ies}, {n_snps} SNP{?s}"
  )
  set.seed(seed)

  n_latent_markers <- ceiling(n_snps / ld_block_size)
  marker_block_index <- rep(seq_len(n_latent_markers), each = ld_block_size)[seq_len(n_snps)]
  allele_frequency <- stats::runif(n_latent_markers, 0.1, 0.9)

  snp_names <- paste0("SNP", seq_len(n_snps))
  marker_blocks <- stats::setNames(
    paste0("BLOCK", sprintf("%05d", marker_block_index)),
    snp_names
  )

  true_parents <- .sim_parent_map(
    n_families,
    n_shared_sire_families,
    n_shared_dam_families,
    n_duplicate_pairs
  )
  candidates <- .sim_candidates(
    true_parents,
    allele_frequency,
    n_ref_sibs_per_family,
    n_offspring_per_family
  )
  unknown <- .sim_unknowns(
    n_unknown,
    n_unknown_families,
    allele_frequency
  )
  all_geno <- c(candidates$genotype, unknown$genotype)
  parents_df <- true_parents
  ref_sib_df <- candidates$ref_sibs
  true_labels <- c(candidates$true_labels, unknown$true_labels)
  unknown_family_labels <- unknown$family_labels
  true_ref_sib_labels <- stats::setNames(
    ref_sib_df$family_id,
    ref_sib_df$individual_id
  )
  ref_sib_df <- .mislabel_ref_sibs(
    ref_sib_df,
    parents_df$family_id,
    ref_sib_mislabel_rate
  )
  parents_df <- .swap_parent_records(parents_df, parent_error_rate)

  # Assemble genotype matrix
  geno_mat <- do.call(rbind, all_geno)
  geno_mat <- geno_mat[, marker_block_index, drop = FALSE]
  colnames(geno_mat) <- snp_names
  storage.mode(geno_mat) <- "integer"

  geno_mat <- .add_genotype_noise(geno_mat, missing_rate, error_rate)

  cli::cli_alert_success(
    sprintf("Simulated %d individuals x %d markers", nrow(geno_mat), n_snps)
  )

  list(
    genotype = geno_mat,
    parents = parents_df,
    ref_sibs = ref_sib_df,
    true_labels = true_labels,
    unknown_family_labels = unknown_family_labels,
    true_parents = true_parents,
    true_ref_sib_labels = true_ref_sib_labels,
    marker_blocks = marker_blocks
  )
}

.validate_sim_args <- function(n_families, n_snps, n_offspring,
                                    n_ref_sibs, n_unknown, n_unknown_families,
                                    n_shared_sires, n_shared_dams,
                                    n_duplicate_pairs, ref_sib_mislabel_rate,
                                    parent_error_rate, ld_block_size,
                                    missing_rate, error_rate, seed) {
  checkmate::assert_count(n_families, positive = TRUE)
  checkmate::assert_count(n_snps, positive = TRUE)
  checkmate::assert_count(n_offspring, positive = TRUE)
  checkmate::assert_count(n_ref_sibs)
  checkmate::assert_count(n_unknown)
  checkmate::assert_count(n_unknown_families, positive = TRUE)
  checkmate::assert_count(n_shared_sires)
  checkmate::assert_count(n_shared_dams)
  checkmate::assert_count(n_duplicate_pairs)
  checkmate::assert_number(ref_sib_mislabel_rate, lower = 0, upper = 1)
  checkmate::assert_number(parent_error_rate, lower = 0, upper = 1)
  checkmate::assert_count(ld_block_size, positive = TRUE)
  checkmate::assert_number(missing_rate, lower = 0, upper = 1)
  checkmate::assert_number(error_rate, lower = 0, upper = 1)
  checkmate::assert_int(seed)
  if (n_unknown > 0L && n_unknown_families > n_unknown) {
    cli::cli_abort("`n_unknown_families` cannot exceed `n_unknown`.")
  }
  if (n_shared_sires + n_shared_dams + n_duplicate_pairs > n_families - 1L) {
    cli::cli_abort("Shared-parent and duplicate-pair family counts cannot exceed `n_families - 1`.")
  }
  if ((parent_error_rate > 0 || ref_sib_mislabel_rate > 0) && n_families < 2L) {
    cli::cli_abort("Reference-error simulation requires at least two candidate families.")
  }
  invisible(TRUE)
}

.sim_diploid <- function(n, allele_frequency) {
  probability <- rep(allele_frequency, each = n)
  allele1 <- matrix(
    stats::rbinom(n * length(allele_frequency), 1, probability),
    nrow = n
  )
  allele2 <- matrix(
    stats::rbinom(n * length(allele_frequency), 1, probability),
    nrow = n
  )
  allele1 + allele2
}

.sim_offspring <- function(sire_geno, dam_geno, n) {
  offspring <- matrix(0L, nrow = n, ncol = length(sire_geno))
  for (marker in seq_along(sire_geno)) {
    sire_probability <- sire_geno[[marker]] / 2
    dam_probability <- dam_geno[[marker]] / 2
    offspring[, marker] <- stats::rbinom(n, 1, sire_probability) +
      stats::rbinom(n, 1, dam_probability)
  }
  offspring
}

.sim_parent_map <- function(n_families, n_shared_sires, n_shared_dams,
                                 n_duplicate_pairs) {
  index <- seq_len(n_families)
  out <- data.frame(
    family_id = paste0("FAM", sprintf("%03d", index)),
    sire_id = paste0("SIRE", sprintf("%03d", index)),
    dam_id = paste0("DAM", sprintf("%03d", index)),
    stringsAsFactors = FALSE
  )
  duplicate <- seq.int(2L, length.out = n_duplicate_pairs)
  shared_sire <- seq.int(2L + n_duplicate_pairs, length.out = n_shared_sires)
  shared_dam <- seq.int(
    2L + n_duplicate_pairs + n_shared_sires,
    length.out = n_shared_dams
  )
  out$sire_id[c(duplicate, shared_sire)] <- "SIRE001"
  out$dam_id[c(duplicate, shared_dam)] <- "DAM001"
  out
}

.sim_candidates <- function(parent_map, allele_frequency, n_ref_sibs,
                                 n_offspring) {
  genotype <- list()
  ref_sib_rows <- vector("list", nrow(parent_map))
  true_labels <- character(0)
  for (family in seq_len(nrow(parent_map))) {
    family_id <- parent_map$family_id[[family]]
    sire_id <- parent_map$sire_id[[family]]
    dam_id <- parent_map$dam_id[[family]]
    if (!sire_id %in% names(genotype)) {
      genotype[[sire_id]] <- .sim_diploid(1L, allele_frequency)[1L, ]
    }
    if (!dam_id %in% names(genotype)) {
      genotype[[dam_id]] <- .sim_diploid(1L, allele_frequency)[1L, ]
    }
    ref_sib_ids <- paste0(family_id, "_ANC", seq_len(n_ref_sibs))
    offspring_ids <- paste0(family_id, "_OFF", seq_len(n_offspring))
    individual_ids <- c(ref_sib_ids, offspring_ids)
    offspring <- .sim_offspring(
      genotype[[sire_id]],
      genotype[[dam_id]],
      length(individual_ids)
    )
    offspring_rows <- lapply(seq_along(individual_ids), function(index) {
      offspring[index, ]
    })
    names(offspring_rows) <- individual_ids
    genotype <- c(genotype, offspring_rows)
    true_labels[individual_ids] <- family_id
    ref_sib_rows[[family]] <- data.frame(
      individual_id = ref_sib_ids,
      family_id = family_id,
      weight = 1,
      stringsAsFactors = FALSE
    )
  }
  list(
    genotype = genotype,
    ref_sibs = do.call(rbind, ref_sib_rows),
    true_labels = true_labels
  )
}

.sim_unknowns <- function(n_unknown, n_families, allele_frequency) {
  if (n_unknown == 0L) {
    return(list(
      genotype = list(),
      true_labels = character(0),
      family_labels = character(0)
    ))
  }
  family_size <- rep(n_unknown %/% n_families, n_families)
  remainder <- seq_len(n_unknown %% n_families)
  family_size[remainder] <- family_size[remainder] + 1L
  genotype <- list()
  true_labels <- character(0)
  family_labels <- character(0)
  next_id <- 1L
  for (family in seq_len(n_families)) {
    sire <- .sim_diploid(1L, allele_frequency)[1L, ]
    dam <- .sim_diploid(1L, allele_frequency)[1L, ]
    offspring <- .sim_offspring(sire, dam, family_size[[family]])
    individual_ids <- paste0(
      "UNKNOWN",
      sprintf("%03d", seq.int(next_id, length.out = family_size[[family]]))
    )
    offspring_rows <- lapply(seq_along(individual_ids), function(index) {
      offspring[index, ]
    })
    names(offspring_rows) <- individual_ids
    genotype <- c(genotype, offspring_rows)
    true_labels[individual_ids] <- "UNKNOWN"
    family_labels[individual_ids] <- paste0("HELDOUT", sprintf("%03d", family))
    next_id <- next_id + family_size[[family]]
  }
  list(
    genotype = genotype,
    true_labels = true_labels,
    family_labels = family_labels
  )
}

.mislabel_ref_sibs <- function(ref_sibs, family_ids, rate) {
  if (rate == 0 || nrow(ref_sibs) == 0L) {
    return(ref_sibs)
  }
  n_mislabel <- max(1L, round(nrow(ref_sibs) * rate))
  index <- sample(seq_len(nrow(ref_sibs)), n_mislabel)
  current <- match(ref_sibs$family_id[index], family_ids)
  ref_sibs$family_id[index] <- family_ids[current %% length(family_ids) + 1L]
  ref_sibs
}

.swap_parent_records <- function(parents, rate) {
  if (rate == 0) {
    return(parents)
  }
  n_error <- min(nrow(parents), max(2L, round(nrow(parents) * rate)))
  index <- sample(seq_len(nrow(parents)), n_error)
  parents$sire_id[index] <- c(parents$sire_id[index[-1L]], parents$sire_id[index[[1L]]])
  parents
}

.add_genotype_noise <- function(genotype, missing_rate, error_rate) {
  if (missing_rate > 0) {
    missing_index <- sample(length(genotype), round(length(genotype) * missing_rate))
    genotype[missing_index] <- NA_integer_
  }
  if (error_rate > 0) {
    error_index <- sample(length(genotype), round(length(genotype) * error_rate))
    error_index <- error_index[!is.na(genotype[error_index])]
    shift <- sample(c(1L, 2L), length(error_index), replace = TRUE)
    genotype[error_index] <- (genotype[error_index] + shift) %% 3L
  }
  genotype
}
