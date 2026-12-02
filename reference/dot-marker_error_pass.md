# One likelihood pass over all reference families at a fixed error rate

One likelihood pass over all reference families at a fixed error rate

## Usage

``` r
.marker_error_pass(
  genotype,
  parents,
  family_children,
  log_prior_sire,
  log_emission,
  child_obs_prob,
  count_informative
)
```

## Arguments

- genotype:

  Dosage matrix.

- parents:

  Parents data frame.

- family_children:

  Reference-sibling IDs split by family.

- log_prior_sire:

  Markers x 3 matrix of log HWE genotype priors.

- log_emission:

  3 x 3 log emission matrix at the candidate rate.

- child_obs_prob:

  List over observed dosage of 3 x 3 matrices with the probability of
  the observation given the parental pair.

- count_informative:

  Whether to count informative observations.

## Value

List with per-marker `loglik` and `informative` counts.
