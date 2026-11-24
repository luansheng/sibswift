# Install the shared library and write the build records for the candidate
# scoring C++ kernels.
#
# R CMD INSTALL runs this file from `src/`. Shared-library handling follows
# R's default installation: copy, strip under `--strip` or `_R_SHLIB_STRIP_`,
# set the mode from the writability of the library directory, and copy
# `symbols.rds` according to `_R_SHLIB_BUILD_OBJECTS_SYMBOL_TABLES_`. R's
# `--dsym` switch is only visible inside its default installation block, so
# this file does not generate macOS dSYM output.
# Build records are written next to the library file and are used at run time
# to match the `.so` that is actually loaded against the R build; each record
# also carries the compile options and instruction evidence reported by the
# object file itself, for post-hoc tracing only. The record digest is taken
# from the final artifact, so if copying or stripping changes the bytes the
# digest no longer matches and the run time falls back to pure R. If a record
# cannot be written, installation continues and the qualification check marks
# that item as not passing.
files <- Sys.glob(paste0("*", .Platform$dynlib.ext))
destination <- file.path(
  Sys.getenv("R_PACKAGE_DIR"),
  paste0("libs", Sys.getenv("R_ARCH"))
)
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
# R's `config_val_to_logical()` accepts every spelling recognized by
# `as.logical()`, plus `1`/`yes` and `0`/`no`. An unreadable value is treated
# as FALSE: neither skipping the strip nor skipping the symbol-table copy can
# break the artifact, while stripping one time too many can.
config_logical <- function(value) {
  direct <- suppressWarnings(as.logical(value))
  if (!is.na(direct)) return(isTRUE(direct))
  tolower(value) %in% c("1", "yes")
}
if (length(files)) {
  copied <- file.copy(files, destination, overwrite = TRUE)
  if (!all(copied)) {
    stop("Failed to copy the compiled shared object.", call. = FALSE)
  }
  # `R CMD INSTALL` encodes its arguments as one long `nextArg<arg>` string
  # (`$R_HOME/bin/INSTALL` concatenates them without separators), so
  # `commandArgs(trailingOnly = TRUE)` returns a single element. Split the
  # list the same way `tools:::.install_packages()` does, then compare element
  # by element rather than by substring matching.
  install_args <- commandArgs(trailingOnly = TRUE)
  install_args <- strsplit(
    paste(install_args, collapse = " "), "nextArg",
    fixed = TRUE
  )[[1L]][-1L]
  strip_env <- Sys.getenv("_R_SHLIB_STRIP_", unset = "false")
  do_strip <- "--strip" %in% install_args || config_logical(strip_env)
  installed <- file.path(destination, basename(files[[1L]]))

  # Load the record code before stripping and take the instruction evidence
  # there: once `strip` removes the symbol table, disassembling by symbol
  # cannot find the reduction entry point and the evidence becomes
  # "unavailable". The evidence is for tracing only; taking it before stripping
  # merely makes it reflect the compile that produced this artifact. A load
  # failure only raises a warning: without a record, run time stays in pure R.
  record_env <- new.env(parent = globalenv())
  record_loaded <- tryCatch(
    {
      sys.source(
        file.path("..", "R", "candidate_kernel.R"),
        envir = record_env
      )
      TRUE
    },
    error = function(e) {
      warning(
        "Could not load the candidate kernel record code, so no build ",
        "record is written: ",
        conditionMessage(e),
        call. = FALSE
      )
      FALSE
    }
  )
  # The H3 family-model component record follows the same pattern as the
  # candidate kernel: the same record code environment, evidence taken before
  # stripping, and writing keyed to the final artifact digest. The two records
  # are checked independently: if either cannot be written or does not match,
  # only the corresponding layer stays in pure R.
  h3_loaded <- record_loaded && tryCatch(
    {
      sys.source(
        file.path("..", "R", "h3_family_model.R"),
        envir = record_env
      )
      TRUE
    },
    error = function(e) {
      warning(
        "Could not load the H3 family-model record code, so no H3 build ",
        "record is written: ",
        conditionMessage(e),
        call. = FALSE
      )
      FALSE
    }
  )
  instruction_ok <- NULL
  producer <- NULL
  h3_instruction <- NULL
  if (record_loaded) {
    instruction_ok <- tryCatch(
      record_env$.cand_kernel_instr_ok(installed),
      error = function(e) FALSE
    )
    # The installed `.so` records which options the compile that produced it
    # used. If a previous installation stopped after compiling (for example,
    # the compiler failed on the source), the stale object files in `src/` are
    # reused as-is by this ordinary installation, so this evidence reports the
    # options the artifact itself declares rather than the command make
    # printed. It is for tracing only and does not take part in admission.
    # Take it before stripping so it remains available after the symbol table
    # is removed.
    producer <- tryCatch(
      record_env$.cand_kernel_producer(installed),
      error = function(e) NA_character_
    )
    if (h3_loaded) {
      h3_instruction <- tryCatch(
        record_env$.h3_instr_evidence(installed),
        error = function(e) "unverified"
      )
    }
  }

  # The `--strip` argument and `_R_SHLIB_STRIP_`, with the spellings R's
  # `config_val_to_logical()` accepts. A failed strip is reported and the
  # install continues, as it does under R's default block -- the record's
  # digest is taken from the file as it ends up, so a strip that did nothing
  # is not a correctness problem.
  strip_command <- Sys.getenv("R_STRIP_SHARED_LIB", unset = "")
  if (do_strip && nzchar(strip_command)) {
    status <- system(paste(
      strip_command,
      paste(shQuote(file.path(destination, files)), collapse = " ")
    ))
    if (status != 0L) {
      warning(
        "Could not strip the compiled shared object; the install continues.",
        call. = FALSE
      )
    }
  }
  if (.Platform$OS.type != "windows") {
    library_dir <- Sys.getenv(
      "R_LIBRARY_DIR",
      unset = dirname(Sys.getenv("R_PACKAGE_DIR"))
    )
    bits <- tryCatch(file.mode(library_dir), error = function(e) NA)
    group_writable <- length(bits) == 1L && !is.na(bits) &&
      (bits & as.octmode("020")) == as.octmode("020")
    mode <- if (group_writable) "0775" else "0755"
    Sys.chmod(file.path(destination, files), mode = mode)
  }
  # R's default installation places `symbols.rds` in `libs/` according to
  # `_R_SHLIB_BUILD_OBJECTS_SYMBOL_TABLES_` (true by default), so that the
  # compiled-code check in `R CMD check` can compare symbol tables. Replacing
  # the default installation with this file must do the same, otherwise the
  # check reports "information on .o files is not available".
  build_tables <- Sys.getenv(
    "_R_SHLIB_BUILD_OBJECTS_SYMBOL_TABLES_",
    unset = "TRUE"
  )
  if (config_logical(build_tables) && file.exists("symbols.rds")) {
    file.copy("symbols.rds", destination, overwrite = TRUE)
  }
  if (record_loaded) {
    record_path <- file.path(destination, "candidate-kernel-record.dcf")
    # The record is checked against the copy actually loaded after
    # installation; instruction evidence comes from the pre-strip copy while
    # the digest comes from the final copy. If copying, stripping or later
    # processing changes the bytes, the digest will not match and run time
    # falls back to pure R.
    tryCatch(
      record_env$.cand_kernel_write_record(
        record_path, installed,
        instruction_ok = instruction_ok,
        producer = producer
      ),
      error = function(e) {
        warning(
          "Could not write the candidate kernel build record: ",
          conditionMessage(e),
          call. = FALSE
        )
        NULL
      }
    )
  }
  if (isTRUE(h3_loaded)) {
    tryCatch(
      record_env$.h3_write_record(
        file.path(destination, "h3-family-model-record.dcf"),
        installed,
        instruction_evidence = h3_instruction,
        producer = producer
      ),
      error = function(e) {
        warning(
          "Could not write the H3 family-model build record: ",
          conditionMessage(e),
          call. = FALSE
        )
        NULL
      }
    )
  }
}
