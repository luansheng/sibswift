# Preflight sibswift assignment inputs

Validate assignment inputs before reference checking or family scoring.
The preflight separates hard input-contract failures from warnings about
missing metadata or batch drift. It never changes reference records or
contributes a score to the assignment model.

## Usage

``` r
assignment_preflight(
  genotype,
  parents = NULL,
  ref_sibs = NULL,
  test_ids = NULL,
  marker_manifest = NULL,
  sample_manifest = NULL,
  calibration_metadata = NULL,
  marker_blocks = NULL,
  population_af = NULL,
  error_rate = NULL,
  ref_sib_contamination = NULL,
  duplicate_check = c("fingerprint", "none"),
  duplicate_concordance = 0.999,
  min_duplicate_markers = 100L,
  batch_shift_threshold = 0.15,
  min_batch_samples = 10L,
  replicate_concordance = 0.995
)
```

## Arguments

- genotype:

  Numeric matrix with individuals in rows, markers in columns, and
  dosage encoding `0/1/2/NA`.

- parents:

  Optional parent information accepted by
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- ref_sibs:

  Optional reference-sibling information accepted by
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).

- test_ids:

  Character vector of test IDs. If `NULL`, all individuals not used as
  parents or reference siblings are checked as tests.

- marker_manifest:

  Optional data frame with `marker_id`, `reference_allele`,
  `alternate_allele`, `dosage_allele`, `chromosome`, `position`,
  `block_id`, `platform_id`, and `coding_version`.

- sample_manifest:

  Optional data frame with `sample_id`, `role`, `family_id`, `sex`,
  `age_stage`, `population_id`, `batch_id`, `platform_id`, and
  `external_identity_source`. An optional `technical_replicate_id`
  groups independently genotyped replicates.

- calibration_metadata:

  Optional frozen internal calibration metadata. When supplied, marker
  order, block mapping, reference records, population frequencies, error
  rates, and contamination are checked against it.

- marker_blocks:

  Optional marker-to-block mapping used with `calibration_metadata`. If
  omitted, `marker_manifest$block_id` or the frozen mapping is used.

- population_af:

  Optional named numeric vector of dosage-allele frequencies (the allele
  counted by dosage `2`), one value per marker, in `[0, 1]`. Used with
  `calibration_metadata`; if omitted, the frozen values are used. This
  is not the `reference_allele` and not the folded minor-allele
  frequency.

- error_rate:

  Optional genotype error rates. When `calibration_metadata` is supplied
  these are checked against the frozen values. When technical replicates
  are available the mean is also compared with the error rate those
  replicates imply, and an optimistic value is reported.

- ref_sib_contamination:

  Optional reference-sibling observation-contamination rate used with
  `calibration_metadata`. If omitted, the frozen value is used.

- duplicate_check:

  Duplicate screening mode. `"fingerprint"` proposes reference-test
  pairs using a deterministic informative-marker fingerprint and
  verifies them on all jointly called markers. The fingerprint groups
  records by exact 8-marker missing patterns, so pairs whose missing
  patterns differ may not be proposed. Full-marker concordance verifies
  only proposed pairs; an empty `duplicate_candidates` table is not
  proof that no duplicate exists. An INFO issue records this limitation
  when relevant. `"none"` disables screening.

- duplicate_concordance:

  Minimum full-marker concordance for reporting a proposed
  reference-test duplicate.

- min_duplicate_markers:

  Minimum jointly called markers required for a duplicate decision. When
  the panel has fewer markers than this threshold, screening cannot
  decide and an INFO issue reports that the empty candidate table is not
  a negative duplicate result. The threshold is never lowered
  automatically.

- batch_shift_threshold:

  Maximum tolerated batch-versus-pooled 95th percentile absolute
  allele-frequency difference before a warning.

- min_batch_samples:

  Minimum batch size for applying the shift warning.

- replicate_concordance:

  Minimum concordance expected between rows sharing a non-missing
  `technical_replicate_id`.

## Value

An `sibswift_preflight` object containing `status`, structured `issues`,
sample, marker, and batch QC tables, technical replicate concordance,
the `genotype_error_rate_qc` estimate derived from those replicates,
duplicate candidates, normalized manifests, parameters, and a
reproducibility contract.

## Details

Fingerprint duplicate screening is a candidate search, not a complete
all-pairs comparison. Two INFO issue IDs describe its limits:
`DUPLICATE_PANEL_TOO_SHORT` when the marker count is below
`min_duplicate_markers`, and `DUPLICATE_FINGERPRINT_MISSING_PATTERN`
when missing calls occur in the fingerprint markers. Neither issue
changes `status`, `duplicate_candidates`, or the screening algorithm;
they prevent an empty table from being read as proof of no duplicates.

## See also

Other quality-control:
[`print.sibswift_preflight()`](https://luansheng.github.io/sibswift/reference/print.sibswift_preflight.md),
[`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 2, n_snps = 100, seed = 1)
#> ℹ Simulating data: 2 families, 100 SNPs
#> ✔ Simulated 33 individuals x 100 markers
checked <- assignment_preflight(
  sim$genotype,
  sim$parents,
  sim$ref_sibs,
  duplicate_check = "none"
)
checked$status
#> [1] "WARNING"
```
