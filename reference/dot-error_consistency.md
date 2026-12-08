# Post-assignment genotyping-error consistency diagnostic

Compares the Mendelian conflicts observed on the `ASSIGNED` set with the
conflicts the same calls would produce under the error rate the
assignment actually used. The comparison is read-only: it changes no
decision, writes no error rate back, and never starts a re-ref_check or
a re-assignment.

## Usage

``` r
.error_consistency(
  assignment,
  conflict_matrix,
  effective_count,
  conflict_probability,
  genotype,
  parents,
  error_rate,
  reference_family_table,
  parent_source,
  conflict_matrix_source,
  mode = c("summary", "marker", "none"),
  error_rate_mode = NULL,
  error_rate_mode_note = NA_character_
)
```

## Arguments

- assignment:

  The final individual-level assignment data frame. Only rows with
  `status = "ASSIGNED"` enter the denominator.

- conflict_matrix:

  The final individual-by-family Mendelian conflict rate matrix, with
  individuals in rows and family columns. Columns outside the registered
  set (X candidate types) are read for observed readings only.

- effective_count:

  The final individual-by-family count of markers at which the
  individual and both parents are non-missing, published as
  `result$conflict_effective_marker_count`.

- conflict_probability:

  A family-by-marker matrix of expected conflict probabilities, aligned
  by family ID to the columns of `conflict_matrix` and by marker ID to
  the columns of `genotype`. It is produced alongside the
  posterior-predictive model and is not stored on the result object.

- genotype:

  The genotype matrix used for assignment.

- parents:

  The parent object that produced `conflict_matrix`, or `NULL` when the
  run has no parent record at all (no scoring reference, or an
  reference-sibling-only reference). In that state every family is a
  `no_trio` row and `parent_source` is `"none"`.

- error_rate:

  The marker error rate vector actually used by the call.

- reference_family_table:

  The final reference family table. Registered families are identified
  by `status`, not by table membership: rows whose status is
  `"UNREGISTERED_CROSS"` (X candidate type) or `"LATENT_PARENT_NODE"` (L
  candidate type) are diagnostics candidates and are excluded. Both
  candidate types are appended to this table, so membership alone would
  wrongly treat them as registered.

- parent_source:

  Label recorded in `settings$parent_source`.

- conflict_matrix_source:

  Label recorded in `settings$conflict_matrix_source`.

- mode:

  One of `"summary"`, `"marker"`, or `"none"`. `"none"` returns `NULL`;
  `"marker"` adds the per-marker table when the `2e8` cell budget is
  respected.

- error_rate_mode:

  The shape of the rate before expansion: `"scalar"` when one value was
  supplied, `"marker_vector"` when one value per marker was supplied,
  even if all values are equal. `NULL` derives the shape from the length
  of `error_rate`.

- error_rate_mode_note:

  `"inferred"` when `error_rate_mode` could only be inferred from a
  frozen ref_check created before the reference check recorded the input
  shape; `NA` otherwise.

## Value

`NULL` for `mode = "none"`; otherwise a list with `overall` (one row),
`by_family` (one row per family carrying at least one assigned
individual, zero-call rows included; a family outside the final
reference table reports observed calls and conflicts when its trio is
scorable, with `expected_conflicts = NA` and note `no_predictive_model`,
and a `no_trio` zero-call row when it has no scorable trio; such
families never enter the overall totals), `by_marker` (`NULL` unless
computed), and `settings`. Status words are `NO_CONFLICT`,
`EXPECTED_ZERO`, `WITHIN_ASSUMED`, `ABOVE_ASSUMED`, and `INSUFFICIENT`.
There is no `BELOW_ASSUMED`: a deployed error rate is an upper bound, so
a low observed rate is not an anomaly.

## Details

Only complete trios enter the denominator: an individual, its assigned
registered family, and both parent genotypes must be non-missing at a
marker. The expected conflict probability for one family and marker is
the posterior-predictive mass on offspring dosages outside the set the
observed parents can produce, exactly as `.build_family_models()`
computes it. The diagnostic is therefore a comparison against the fitted
model, not a comparison of the observed conflict rate with the raw
`error_rate`.

Conflict counts are correlated within families and across markers, so
the intervals are descriptive: the overall interval is a
delete-one-family sensitivity summary, and the family and marker
intervals are Poisson working approximations. They are not calibrated
confidence intervals and are not used for a formal test.

## See also

Other assignment:
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md),
[`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md),
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md),
[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md),
[`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md),
[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md),
[`print.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md),
[`print.sibswift_reference_check()`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md),
[`print.sibswift_result()`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md),
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md),
[`summary.sibswift_parent_pair_discovery()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md),
[`summary.sibswift_result()`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)

## Examples

``` r
sim <- simulate_sibship_data(n_families = 2, n_snps = 80, seed = 1)
#> ℹ Simulating data: 2 families, 80 SNPs
#> ✔ Simulated 33 individuals x 80 markers
tmp_parents <- tempfile(fileext = ".csv")
write.csv(sim$parents, tmp_parents, row.names = FALSE)
parents <- read_parents(tmp_parents, sim$genotype)
#> ℹ Reading parents file: /tmp/RtmpbRS3IB/file1e4854871b08.csv
#> ✔ Read 2 candidate families
tmp_ref_sibs <- tempfile(fileext = ".csv")
write.csv(sim$ref_sibs, tmp_ref_sibs, row.names = FALSE)
ref_sibs <- read_ref_sibs(tmp_ref_sibs, sim$genotype)
#> ℹ Reading reference-sibling file: /tmp/RtmpbRS3IB/file1e486e43680b.csv
#> ✔ Read 4 reference siblings from 2 families
result <- assign_families(sim$genotype, parents, ref_sibs)
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 20 assigned, 5 not assigned (REJECT)
str(result$error_consistency)
#> List of 4
#>  $ overall  :'data.frame':   1 obs. of  15 variables:
#>   ..$ n_included            : int 20
#>   ..$ n_families            : int 2
#>   ..$ n_informative_families: int 2
#>   ..$ n_calls               : num 1543
#>   ..$ n_conflicts           : num 0
#>   ..$ expected_conflicts    : num 11.3
#>   ..$ observed_rate         : num 0
#>   ..$ expected_rate         : num 0.00732
#>   ..$ excess                : num -0.00732
#>   ..$ ratio                 : num NA
#>   ..$ ci_low                : num NA
#>   ..$ ci_high               : num NA
#>   ..$ ci_method             : chr NA
#>   ..$ status                : chr "INSUFFICIENT"
#>   ..$ note                  : chr "insufficient_informative_families"
#>  $ by_family:'data.frame':   2 obs. of  14 variables:
#>   ..$ family_id         : chr [1:2] "FAM001" "FAM002"
#>   ..$ n_included        : int [1:2] 10 10
#>   ..$ n_calls           : num [1:2] 782 761
#>   ..$ n_conflicts       : num [1:2] 0 0
#>   ..$ expected_conflicts: num [1:2] 6.37 4.93
#>   ..$ observed_rate     : num [1:2] 0 0
#>   ..$ expected_rate     : num [1:2] 0.00814 0.00647
#>   ..$ excess            : num [1:2] -0.00814 -0.00647
#>   ..$ ratio             : num [1:2] 0 NA
#>   ..$ ci_low            : num [1:2] 0 NA
#>   ..$ ci_high           : num [1:2] 0.579 NA
#>   ..$ ci_method         : chr [1:2] "poisson_working_approximation" NA
#>   ..$ status            : chr [1:2] "WITHIN_ASSUMED" "INSUFFICIENT"
#>   ..$ note              : chr [1:2] NA "expected_conflicts_below_5"
#>  $ by_marker: NULL
#>  $ settings :List of 17
#>   ..$ error_rate_source            : chr "params$error_rate"
#>   ..$ error_rate_mode              : chr "scalar"
#>   ..$ error_rate_mode_note         : chr NA
#>   ..$ error_rate_summary           :List of 3
#>   .. ..$ min   : num 0.01
#>   .. ..$ median: num 0.01
#>   .. ..$ max   : num 0.01
#>   ..$ n_assigned_total             : int 20
#>   ..$ parent_source                : chr "raw_scoring_parents"
#>   ..$ conflict_matrix_source       : chr "raw"
#>   ..$ trio_definition              : chr "individual_and_both_parents_non_missing"
#>   ..$ excluded                     :List of 6
#>   .. ..$ n_reject                : int 5
#>   .. ..$ n_not_registered_family : int 0
#>   .. ..$ n_no_trio_family        : int 0
#>   .. ..$ n_no_parent_genotype    : int 0
#>   .. ..$ n_no_joint_parent_marker: int 0
#>   .. ..$ n_no_informative_marker : int 0
#>   ..$ marker_min_expected_conflicts: num 5
#>   ..$ interval_level               : num 0.95
#>   ..$ ci_method_overall            : chr "delete_one_family_sensitivity"
#>   ..$ ci_method_family             : chr "poisson_working_approximation"
#>   ..$ ci_method_marker             : chr "poisson_working_approximation"
#>   ..$ error_consistency_mode       : chr "summary"
#>   ..$ diagnostic_version           : chr "sibswift_error_consistency_v1"
#>   ..$ marker_detail                :List of 3
#>   .. ..$ requested: logi FALSE
#>   .. ..$ computed : logi FALSE
#>   .. ..$ reason   : chr "not_requested"
unlink(c(tmp_parents, tmp_ref_sibs))
```
