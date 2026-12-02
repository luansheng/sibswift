# Estimate per-marker genotype error rates from reference families

Fits the per-call genotype error rate of every marker by maximum
likelihood over the registered reference families (genotyped parents
plus reference siblings accepted by the reference check), using the same
latent parent-pair model as assignment. A first pass pools all markers
to estimate a single global rate; a second pass re-fits each marker with
a Beta penalty centred on the global rate. For assignment, ordinary
markers use the pooled rate's approximate 95% one-sided
profile-likelihood upper bound; a marker receives its own penalized rate
only when it shows strong likelihood-ratio evidence of an upward
deviation. This two-part deployment rule prevents noisy marker-wise
estimates from becoming overconfident while still down-weighting
defective markers (assay failures, paralogous loci, null alleles).

## Usage

``` r
estimate_marker_error(
  genotype,
  parents,
  ref_sibs,
  population_af = NULL,
  prior_weight = 50,
  error_grid = NULL
)
```

## Arguments

- genotype:

  Numeric matrix of dosages (individuals x markers, values 0/1/2 or
  `NA`) containing at least all parent and reference-sibling rows.

- parents:

  Data frame with columns `family_id`, `sire_id`, `dam_id`. The ID
  columns must be character. Each `family_id` must be unique; a
  duplicate parent row is an error, not a second likelihood
  contribution.

- ref_sibs:

  Data frame with columns `individual_id`, `family_id`. Both ID columns
  must be character. `individual_id` must be unique; a duplicate
  reference-sibling row is an error, not a second likelihood
  contribution. Factor IDs are rejected rather than silently converted
  from factor codes.

- population_af:

  Optional named numeric vector of dosage-allele frequencies (the allele
  counted by dosage `2`), one value per marker, in `[0, 1]`. An unnamed
  scalar is broadcast to every marker; a named scalar is not broadcast
  and must name every marker or the call errors. This is not the
  `reference_allele` and not the folded minor-allele frequency. An exact
  `0` permits only dosage 0 and an exact `1` only dosage 2; a supplied
  value that contradicts the observed reference dosages stops with a
  message naming the affected markers. When `NULL`, frequencies are
  estimated from the reference rows (parents and reference siblings).
  After QC, subset by retained marker names.

- prior_weight:

  Strength of the shrinkage toward the pooled global rate, expressed as
  pseudo-observations of the Beta penalty. Larger values pull noisy
  per-marker estimates harder toward the global rate.

- error_grid:

  Increasing vector of candidate error rates in `(0, 0.5)`. The default
  spans 1e-5 to 0.2 on a log scale.

## Value

A list with elements:

- `marker_error`: named per-marker deployment vector, ready for
  `error_rate =` in
  [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md).
  Ordinary markers equal `global_error_upper`; strongly supported
  suspect markers use their penalized estimate.

- `global_error`: pooled maximum-likelihood rate.

- `global_error_upper`: approximate 95% one-sided profile-likelihood
  upper bound used for ordinary markers.

- `diagnostics`: data frame with one row per marker (`marker_id`,
  deployed `error_rate`, `penalized_error_rate`,
  `unpenalized_error_rate`, `deviation_loglik`, `n_informative`, and a
  `suspect` flag for markers whose own estimate beats the pooled rate by
  strong likelihood-ratio evidence).

## Details

The result is a named per-marker vector accepted directly by the
`error_rate` argument of
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
and
[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md).
Estimating the rate from the reference data replaces the guessed scalar
default with a self-calibrated value, and down-weights defective markers
instead of letting them contaminate every family score.

Reference-sibling records are taken at face value. If mislabels are
suspected, run an initial reference check with a technical-replicate
estimate or conservative scalar rate, exclude reference siblings not
supported by the reference check, and then estimate marker rates;
otherwise a mislabelled reference sibling inflates the apparent error
rate of every marker.

## Examples

``` r
sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 4,
  n_ref_sibs_per_family = 2, error_rate = 0.002, seed = 19
)
#> ℹ Simulating data: 2 families, 80 SNPs
#> ✔ Simulated 21 individuals x 80 markers
fit <- estimate_marker_error(sim$genotype, sim$parents, sim$ref_sibs)
head(fit$marker_error)
#>       SNP1       SNP2       SNP3       SNP4       SNP5       SNP6 
#> 0.01024993 0.01024993 0.01024993 0.01024993 0.01024993 0.01024993 
fit$global_error
#> [1] 0.003807308
```
