# Convert sibswift results to an individual-level pedigree

Convert an offspring-only reconstruction, a candidate parent-pair
discovery or a reference check to a common individual-parent table. The
conversion preserves the evidence boundary of each result: reconstructed
anonymous parents, candidate parents and registered parents are not
interchangeable pedigree confirmations.

## Usage

``` r
as_pedigree(x, ...)

# Default S3 method
as_pedigree(x, ...)

# S3 method for class 'sibswift_fs_reconstruction'
as_pedigree(x, prefix = "P", include_singleton_families = TRUE, ...)

# S3 method for class 'sibswift_parent_pair_discovery'
as_pedigree(x, allow_provisional = FALSE, ...)

# S3 method for class 'sibswift_reference_check'
as_pedigree(x, ...)
```

## Arguments

- x:

  A `sibswift_fs_reconstruction`, `sibswift_parent_pair_discovery` or
  `sibswift_reference_check` object.

- ...:

  Additional arguments passed to the source-specific method. Arguments
  not accepted by that result class are rejected with an error rather
  than ignored.

- prefix:

  An optional prefix for anonymous reconstruction parents. Use 1-9 ASCII
  letters, digits or underscores. The default `"P"` produces short IDs
  such as `P000001`. A different short prefix can distinguish batches
  whose pedigrees may later be combined.

- include_singleton_families:

  Logical, default `TRUE`. For offspring-only reconstruction results,
  `TRUE` exports every resolved inferred family unit in
  `family_partition` (including singleton families) with two anonymous
  parents; `FALSE` exports only model-accepted FS groups and leaves
  singleton and unresolved rows without invented parents.

- allow_provisional:

  Logical. Candidate discovery requires `allow_provisional = TRUE`
  because `CANDIDATE` is not a parental assignment. The default `FALSE`
  stops with an explanatory error.

## Value

A data frame of class `sibswift_pedigree`, with one row per source
individual and these first eight columns: `individual_id`, `parent1_id`,
`parent2_id`, `parent1_role`, `parent2_role`, `source_group_id`,
`pedigree_source` and `evidence_status`. Missing parents are `NA` in the
R object. Attributes record the pedigree schema, package version, source
class and, for reconstruction, the anonymous-ID prefix and
`family_source` mode (`"family_partition"` or `"fs_status"`).

## Details

The first two parent columns are deliberately role-neutral. For typed
parents, `parent1_id` is the sire and `parent2_id` is the dam, with
roles `SIRE` and `DAM`; their original IDs are never rewritten.
Anonymous reconstruction parents have role `UNKNOWN`; their slot order
does not establish sex or parent direction. Consequently, only rows
whose observed parents have typed roles can be passed directly to
software that interprets the first three columns as individual, sire and
dam. A missing parent ID always has a missing role, is `NA` in R and is
`0` in CSV.

Reconstruction preserves membership order. By default
(`include_singleton_families = TRUE`) it expands every resolved unit of
`family_partition` (including singleton families) into two deterministic
anonymous parent slots sharing that unit's `inferred_family_id` in
`source_group_id`; `unresolved` rows receive missing parents. With
`include_singleton_families = FALSE` it expands only model-accepted FS
groups into anonymous parents and leaves all other rows without parents.
In both modes `evidence_status` records either the four-level
`family_partition` evidence status or the three-level `fs_status`
(matching the mode attribute `family_source`), `fs_status` and
`hs_status` retain original membership status, and HS group IDs are kept
only in `source_hs_group_id`; HS blocks are never expanded into shared
parents. Anonymous IDs consist of `prefix` and a six-digit sequence
number with two consecutive IDs per exported unit. The default
`P000001`, `P000002` format is always at most 15 characters. These IDs
are local to one result; use distinct short prefixes when combining
analyses. They are model-inferred slots, not observed parents: two units
with different anonymous parent pairs are not proven to come from
unrelated founders.

Candidate discovery retains every test individual only after explicit
provisional export is enabled. Clean `CANDIDATE` rows retain their typed
candidate sire and dam. Candidates flagged for review and `UNCERTAIN`
rows receive missing parents even if a leading pair remains in the
discovery table. `source_group_id` is the computational `candidate_id`,
never a registered family ID.

Reference checks export the original maps frozen in `contract`, not the
filtered `checked_ref_sibs` or `checked_parents`. They therefore retain
original offspring and parent records even when those records were not
cleared for subsequent assignment. `audit_scope = "ORIGINAL_AUDIT"`
identifies the ordinary case. After a reference-label permutation,
`audit_scope = "ORIGINAL_RELATIONSHIPS_ONLY"`: original relationships
are retained, while effective-map audit columns and `assignment_ready`
are `NA` because those conclusions do not describe the original map.
Provisional parent-pair diagnostics are not expanded into individual
parent links.

The object does not add founder rows, sort parents before offspring,
infer sex or calculate generations, numeric parent indices or
relationship matrices. Those are downstream pedigree-tidying and
genetic-evaluation tasks. Treating missing or anonymous parents as
mutually unrelated founders is an additional assumption, not a result of
this conversion.

## See also

Other result-contract:
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md),
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md),
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)

## Examples

``` r
geno <- matrix(c(0L, 0L, 2L, 2L), 2L,
  dimnames = list(c("offspring1", "offspring2"), c("SNP1", "SNP2"))
)
fs <- reconstruct_sibships(geno, c(SNP1 = 0.5, SNP2 = 0.5), verbose = FALSE)
ped <- as_pedigree(fs)
ped
#>   individual_id parent1_id parent2_id parent1_role parent2_role source_group_id
#> 1    offspring1    P000001    P000002      UNKNOWN      UNKNOWN      FAM-000001
#> 2    offspring2    P000003    P000004      UNKNOWN      UNKNOWN      FAM-000002
#>   pedigree_source    evidence_status    fs_status    hs_status
#> 1   RECONSTRUCTED singleton_unplaced NOT_ASSERTED NOT_ASSERTED
#> 2   RECONSTRUCTED singleton_unplaced NOT_ASSERTED NOT_ASSERTED
#>   source_hs_group_id
#> 1               <NA>
#> 2               <NA>
```
