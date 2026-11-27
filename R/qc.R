# ============================================================================
# qc.R — Quality control for sibswift
# ============================================================================

#' Quality control filter for genotype data
#'
#' Filter SNP markers and individuals based on missing data rates,
#' minor allele frequency, and other quality metrics. The function stops with
#' an explicit error when no markers remain or when filtering would remove every
#' individual; it never returns a zero-row genotype matrix as a successful QC
#' result.
#'
#' @param genotype Numeric matrix (individuals x SNPs), dosage 0/1/2/NA.
#' @param max_snp_missing Maximum allowable missing rate per SNP
#'   (default: 0.1). SNPs exceeding this are removed.
#' @param max_ind_missing Maximum allowable missing rate per individual
#'   (default: 0.2). Individuals exceeding this are removed.
#' @param min_maf Minimum minor allele frequency (default: 0.01).
#'   SNPs below this are removed.
#' @param marker_blocks Optional marker-to-block mapping. Supply one block ID per
#'   marker, preferably as a vector named by marker ID. After missingness and
#'   MAF filtering, sibswift retains one deterministic high-information marker per
#'   block. This is the safe hard-call path when phased block likelihoods are
#'   unavailable.
#' @param verbose Logical; print QC summary? Default TRUE.
#' @return A list with components:
#'   \describe{
#'     \item{genotype}{Filtered genotype matrix.}
#'     \item{removed_snps}{Names of removed SNPs.}
#'     \item{removed_inds}{Names of removed individuals.}
#'     \item{selected_block_markers}{The marker retained from each supplied
#'       block, or `NULL` when `marker_blocks` is not supplied.}
#'     \item{summary}{QC summary statistics.}
#'   }
#' @family quality-control
#' @examples
#' sim <- simulate_sibship_data(n_families = 3, n_snps = 100)
#' qc_result <- qc_filter(sim$genotype, verbose = FALSE)
#' dim(qc_result$genotype)
#' @export
qc_filter <- function(genotype,
                      max_snp_missing = 0.1,
                      max_ind_missing = 0.2,
                      min_maf = 0.01,
                      marker_blocks = NULL,
                      verbose = TRUE) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_number(max_snp_missing, lower = 0, upper = 1)
  checkmate::assert_number(max_ind_missing, lower = 0, upper = 1)
  checkmate::assert_number(min_maf, lower = 0, upper = 0.5)
  checkmate::assert_flag(verbose)
  marker_blocks <- .validate_marker_blocks(marker_blocks, colnames(genotype))

  n_ind_orig <- nrow(genotype)
  n_snp_orig <- ncol(genotype)

  # --- SNP missing rate filter ---
  snp_missing_rate <- colMeans(is.na(genotype))
  keep_snp_miss <- snp_missing_rate <= max_snp_missing
  removed_snp_miss <- colnames(genotype)[!keep_snp_miss]

  # --- Minor allele frequency filter ---
  # Compute MAF on non-missing data
  maf <- colMeans(genotype, na.rm = TRUE) / 2
  maf <- pmin(maf, 1 - maf)  # fold to minor allele
  keep_maf <- !is.na(maf) & maf >= min_maf
  removed_snp_maf <- colnames(genotype)[!keep_maf & keep_snp_miss]

  # Combined SNP filter
  keep_snp <- keep_snp_miss & keep_maf
  selected_block_markers <- NULL
  removed_snp_block <- character(0)
  if (!is.null(marker_blocks)) {
    block_selection <- .select_block_markers(
      marker_ids = colnames(genotype),
      marker_blocks = marker_blocks,
      eligible = keep_snp,
      missing_rate = snp_missing_rate,
      maf = maf
    )
    keep_block <- colnames(genotype) %in% block_selection$selected_markers
    removed_snp_block <- colnames(genotype)[keep_snp & !keep_block]
    keep_snp <- keep_snp & keep_block
    selected_block_markers <- block_selection$table
  }
  if (!any(keep_snp)) {
    cli::cli_abort("No genotype markers remain after QC and marker-block filtering.")
  }
  genotype <- genotype[, keep_snp, drop = FALSE]

  # --- Individual missing rate filter ---
  ind_missing_rate <- rowMeans(is.na(genotype))
  keep_ind <- ind_missing_rate <= max_ind_missing
  removed_inds <- rownames(genotype)[!keep_ind]
  if (!any(keep_ind)) {
    cli::cli_abort(c(
      "No individuals remain after QC filtering.",
      "x" = paste0(
        "All ", n_ind_orig,
        " individuals exceeded `max_ind_missing` (", max_ind_missing, ")."
      )
    ))
  }
  genotype <- genotype[keep_ind, , drop = FALSE]

  removed_snps <- c(removed_snp_miss, removed_snp_maf, removed_snp_block)
  summary_stats <- list(
    n_ind_before = n_ind_orig,
    n_ind_after = nrow(genotype),
    n_ind_removed = length(removed_inds),
    n_snp_before = n_snp_orig,
    n_snp_after = ncol(genotype),
    n_snp_removed_miss = length(removed_snp_miss),
    n_snp_removed_maf = length(removed_snp_maf),
    n_snp_removed_block = length(removed_snp_block),
    n_blocks_after = if (is.null(marker_blocks)) NA_integer_ else nrow(selected_block_markers)
  )

  if (verbose) {
    cli::cli_h2(paste(.brand(), "Quality Control Summary"))
    cli::cli_text(
      "Individuals: {n_ind_orig} \\
      {cli::symbol$arrow_right} {nrow(genotype)} \\
      (removed {length(removed_inds)})"
    )
    cli::cli_text(
      "SNPs: {n_snp_orig} \\
      {cli::symbol$arrow_right} {ncol(genotype)} \\
      (removed {length(removed_snp_miss)} missing, \\
      {length(removed_snp_maf)} low MAF, \\
      {length(removed_snp_block)} within-block)"
    )
  }

  list(
    genotype = genotype,
    removed_snps = removed_snps,
    removed_inds = removed_inds,
    selected_block_markers = selected_block_markers,
    summary = summary_stats
  )
}

.validate_marker_blocks <- function(marker_blocks, marker_ids) {
  if (is.null(marker_blocks)) {
    return(NULL)
  }
  if (!is.atomic(marker_blocks) || length(marker_blocks) != length(marker_ids)) {
    cli::cli_abort("`marker_blocks` must contain one atomic block ID per genotype marker.")
  }
  block_names <- names(marker_blocks)
  marker_blocks <- as.character(marker_blocks)
  if (anyNA(marker_blocks) || any(marker_blocks == "")) {
    cli::cli_abort("`marker_blocks` cannot contain missing or empty block IDs.")
  }
  if (!is.null(block_names)) {
    if (anyNA(block_names) || any(block_names == "") ||
          anyDuplicated(block_names) || !setequal(block_names, marker_ids)) {
      cli::cli_abort("Named `marker_blocks` must match genotype marker IDs exactly.")
    }
    names(marker_blocks) <- block_names
    marker_blocks <- unname(marker_blocks[marker_ids])
  }
  stats::setNames(marker_blocks, marker_ids)
}

.select_block_markers <- function(marker_ids, marker_blocks,
                                       eligible, missing_rate, maf) {
  eligible_index <- which(eligible)
  block_index <- split(eligible_index, marker_blocks[eligible_index])
  selected <- vapply(block_index, function(index) {
    information <- (1 - missing_rate[index]) * 2 * maf[index] * (1 - maf[index])
    best <- index[information == max(information)]
    best[order(marker_ids[best])][[1L]]
  }, integer(1))
  selected <- sort(selected)
  table <- data.frame(
    block_id = marker_blocks[selected],
    marker_id = marker_ids[selected],
    information_score = (1 - missing_rate[selected]) * 2 * maf[selected] * (1 - maf[selected]),
    stringsAsFactors = FALSE
  )
  rownames(table) <- NULL
  list(selected_markers = marker_ids[selected], table = table)
}
