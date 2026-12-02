# Build one family's marker x parent-pair log state slab

Build one family's marker x parent-pair log state slab

## Usage

``` r
.family_error_slab(
  genotype,
  sire_id,
  dam_id,
  child_ids,
  base_state,
  log_emission,
  log_child
)
```

## Arguments

- genotype:

  Dosage matrix.

- sire_id, dam_id:

  Parent row names.

- child_ids:

  Reference-sibling row names for the family, possibly `NULL`.

- base_state:

  Markers x 3 x 3 array of log founder priors.

- log_emission:

  3 x 3 log emission matrix.

- log_child:

  List over observed dosage of 3 x 3 log observation probability
  matrices given the parental pair.

## Value

List with the updated `state` slab and the `observed_any` mask.
