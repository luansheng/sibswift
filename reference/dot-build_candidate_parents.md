# Build a candidate parents catalog

Take the union of sires and dams from a registered crosses object and
role-table individuals, deduplicate, and attach genotypes extracted from
the genotype matrix. Individuals appearing with conflicting roles across
sources abort rather than being silently resolved.

## Usage

``` r
.build_candidate_parents(parents = NULL, role_table = NULL, genotype)
```

## Arguments

- parents:

  Optional `sibswift_parents` object whose registered sires and dams
  enter the catalog.

- role_table:

  Optional data.frame with an individual ID column (`sample_id`,
  `individual_id`, or `id`) and a `role` column.

- genotype:

  A genotype matrix used to extract parent genotypes.

## Value

A data.frame of class `sibswift_candidate_parents` with columns
`parent_id` and `role`, plus a `geno` attribute aligned to `parent_id`
row order.
