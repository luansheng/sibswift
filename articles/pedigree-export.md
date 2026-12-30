# Individual Pedigree Export

## A common table with distinct evidence sources

[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
converts offspring-only reconstruction, candidate parent-pair discovery
and reference-check results to an individual-level `sibswift_pedigree`
data frame. The common interface does not turn every relationship into a
confirmed pedigree. `pedigree_source` distinguishes `RECONSTRUCTED`,
`CANDIDATE` and `REGISTERED`, while `evidence_status` and
source-specific columns retain the original evidence boundary.

The first eight columns are:

1.  `individual_id`;
2.  `parent1_id` and `parent2_id`;
3.  `parent1_role` and `parent2_role`;
4.  `source_group_id`;
5.  `pedigree_source`; and
6.  `evidence_status`.

For typed parents, parent1 is the sire and parent2 is the dam. Anonymous
reconstruction parents have role `UNKNOWN`; their slot order supplies no
sex or parent-direction information. `source_group_id` is an FS group,
candidate-pair key or registered family according to the source. It is
not a universal family identifier.

A missing parent is `NA` in R, and its role is also `NA`. This differs
from an anonymous parent ID: an anonymous ID represents an inferred but
unobserved parent slot, whereas `NA` means that the result supplies no
parent link. Neither case proves that the individual is a founder or
that its missing ancestors are mutually unrelated.

## Offspring-only reconstruction

``` r

geno <- matrix(
  rep(c(0L, 0L, 0L, 2L, 2L, 2L), 40L), 6L,
  dimnames = list(
    c("offspring1", "offspring2", "offspring3", "offspring4", "offspring5", "offspring6"),
    sprintf("M%02d", 1:40)
  )
)
fit_fs <- reconstruct_sibships(geno, pairs = "fs_hs", verbose = FALSE)
ped_fs <- as_pedigree(fit_fs)
ped_fs
#>   individual_id parent1_id parent2_id parent1_role parent2_role source_group_id
#> 1    offspring1    P000001    P000002      UNKNOWN      UNKNOWN      FAM-000001
#> 2    offspring2    P000001    P000002      UNKNOWN      UNKNOWN      FAM-000001
#> 3    offspring3    P000001    P000002      UNKNOWN      UNKNOWN      FAM-000001
#> 4    offspring4    P000003    P000004      UNKNOWN      UNKNOWN      FAM-000002
#> 5    offspring5    P000003    P000004      UNKNOWN      UNKNOWN      FAM-000002
#> 6    offspring6    P000003    P000004      UNKNOWN      UNKNOWN      FAM-000002
#>   pedigree_source   evidence_status fs_status    hs_status source_hs_group_id
#> 1   RECONSTRUCTED model_accepted_FS        FS NOT_ASSERTED               <NA>
#> 2   RECONSTRUCTED model_accepted_FS        FS NOT_ASSERTED               <NA>
#> 3   RECONSTRUCTED model_accepted_FS        FS NOT_ASSERTED               <NA>
#> 4   RECONSTRUCTED model_accepted_FS        FS NOT_ASSERTED               <NA>
#> 5   RECONSTRUCTED model_accepted_FS        FS NOT_ASSERTED               <NA>
#> 6   RECONSTRUCTED model_accepted_FS        FS NOT_ASSERTED               <NA>
```

The default `prefix = "P"` generates `P000001`, `P000002` and so on in
family unit order. Each ID contains one prefix and six digits, so it
never exceeds 15 characters. The IDs are local to one result. Use
different short prefixes only when combining analyses; no prefix
argument is needed for a single dataset. Collisions with visible
analysis identifiers stop the conversion.

By default (`include_singleton_families = TRUE`),
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
on a reconstruction expands every resolved `family_partition` unit,
including singleton family units, into its own anonymous parent pair and
sets `evidence_status` to the four-level `family_partition` status
(`model_accepted_FS`, `singleton_in_block`, `singleton_unplaced`,
`unresolved`). `unresolved` rows receive no parents. The R attribute
`family_source` is `"family_partition"` (it is not a CSV column).
Setting `include_singleton_families = FALSE` restores the model-accepted
FS view: `evidence_status` equals `fs_status`, and only `FS` rows
receive parents.

In both modes, HS group and status columns are preserved, but HS blocks
are not expanded into shared parents. The output does not claim a unique
HS pedigree, observed parents, or proven unrelatedness between units
with different anonymous parent pairs.

## Candidate parent-pair discovery

The next example uses one simulated offspring. Candidate discovery
requires an explicit provisional-export choice because `CANDIDATE` is
not an assignment.

``` r

sim <- simulate_sibship_data(
  n_families = 2, n_snps = 80, n_offspring_per_family = 3,
  n_ref_sibs_per_family = 2, n_unknown = 0, seed = 11
)
#> ℹ Simulating data: 2 families, 80 SNPs
#> ✔ Simulated 14 individuals x 80 markers
roles <- data.frame(
  sample_id = c(sim$true_parents$sire_id, sim$true_parents$dam_id),
  role = rep(c("SIRE", "DAM"), each = nrow(sim$true_parents))
)
catalog_file <- tempfile(fileext = ".csv")
write.csv(roles, catalog_file, row.names = FALSE)
catalog <- read_candidate_parents(catalog_file, sim$genotype)
#> ℹ Reading candidate parents file: /tmp/Rtmp6BWS4A/file1e8d6f74d3b5.csv
#> ✔ Read 4 candidate parents
test_id <- grep("_OFF", rownames(sim$genotype), value = TRUE)[1]
fit_discovery <- discover_parent_pairs(
  sim$genotype, catalog, test_ids = test_id,
  population_af = stats::setNames(rep(0.5, ncol(sim$genotype)), colnames(sim$genotype)),
  error_rate = 0.001, min_effective_markers = 10, backend = "cpp", n_cores = 1L
)
```

Calling `as_pedigree(fit_discovery)` without the explicit choice stops
with an error. After opting in, `CANDIDATE` rows retain the typed
candidate parents and `UNCERTAIN` rows retain missing parents even if a
leading pair is present.

``` r

ped_candidate <- as_pedigree(fit_discovery, allow_provisional = TRUE)
ped_candidate
#>   individual_id parent1_id parent2_id parent1_role parent2_role
#> 1   FAM001_OFF1    SIRE001     DAM001         SIRE          DAM
#>          source_group_id pedigree_source evidence_status
#> 1 VIRTUAL:SIRE001xDAM001       CANDIDATE       CANDIDATE
```

The candidate key remains in `source_group_id`; it is not registered as
a business family ID.

## Original records from a reference check

``` r

ref_check <- check_reference_records(
  sim$genotype, sim$parents, sim$ref_sibs,
  error_rate = 0.001, min_effective_markers = 10, n_cores = 1L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...
ped_registered <- as_pedigree(ref_check)
ped_registered
#>   individual_id parent1_id parent2_id parent1_role parent2_role source_group_id
#> 1   FAM001_ANC1    SIRE001     DAM001         SIRE          DAM          FAM001
#> 2   FAM001_ANC2    SIRE001     DAM001         SIRE          DAM          FAM001
#> 3   FAM002_ANC1    SIRE002     DAM002         SIRE          DAM          FAM002
#> 4   FAM002_ANC2    SIRE002     DAM002         SIRE          DAM          FAM002
#>   pedigree_source evidence_status    audit_scope ref_sib_status
#> 1      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT      CONFIRMED
#> 2      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT      CONFIRMED
#> 3      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT      CONFIRMED
#> 4      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT      CONFIRMED
#>   parent_record_status family_check_status assignment_ready
#> 1            SUPPORTED                PASS             TRUE
#> 2            SUPPORTED                PASS             TRUE
#> 3            SUPPORTED                PASS             TRUE
#> 4            SUPPORTED                PASS             TRUE
```

This view is constructed from the original maps frozen in `contract`,
rather than the filtered `checked_ref_sibs` and `checked_parents`. A
record can thus remain in the registered pedigree even when it was not
cleared for subsequent assignment. Its reference-sibling, parent-record
and family-check statuses stay in separate columns. `assignment_ready`
is eligibility for the assignment workflow, not proof of parentage.

After a reference-label permutation, `audit_scope` is
`ORIGINAL_RELATIONSHIPS_ONLY`. The table still contains the original
individual IDs and original parent links, but effective-map audit
columns and `assignment_ready` are `NA`. An audit conclusion obtained
under a permuted family label must not be attached to the original
parents. Provisional parent pairs found by the reference check are
family-level diagnostics and are not expanded into individual parent
links by this version.

## CSV missing-parent encoding

[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
writes a pedigree as `individual_pedigree.csv`. Only `parent1_id` and
`parent2_id` use `0` for missing parents in the file. Other missing
fields retain the ordinary empty CSV representation. The R object is not
modified.

``` r

directory <- tempfile("sibswift-pedigree-")
path <- write_result_tables(ped_registered, directory)
exported <- data.table::fread(
  unname(path), colClasses = "character", na.strings = c("", "NA")
)
for (column in c("parent1_id", "parent2_id")) {
  exported[[column]][exported[[column]] == "0"] <- NA_character_
}
exported
#>    individual_id parent1_id parent2_id parent1_role parent2_role
#>           <char>     <char>     <char>       <char>       <char>
#> 1:   FAM001_ANC1    SIRE001     DAM001         SIRE          DAM
#> 2:   FAM001_ANC2    SIRE001     DAM001         SIRE          DAM
#> 3:   FAM002_ANC1    SIRE002     DAM002         SIRE          DAM
#> 4:   FAM002_ANC2    SIRE002     DAM002         SIRE          DAM
#>    source_group_id pedigree_source evidence_status    audit_scope
#>             <char>          <char>          <char>         <char>
#> 1:          FAM001      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT
#> 2:          FAM001      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT
#> 3:          FAM002      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT
#> 4:          FAM002      REGISTERED ORIGINAL_RECORD ORIGINAL_AUDIT
#>    ref_sib_status parent_record_status family_check_status assignment_ready
#>            <char>               <char>              <char>           <char>
#> 1:      CONFIRMED            SUPPORTED                PASS             TRUE
#> 2:      CONFIRMED            SUPPORTED                PASS             TRUE
#> 3:      CONFIRMED            SUPPORTED                PASS             TRUE
#> 4:      CONFIRMED            SUPPORTED                PASS             TRUE
```

Read IDs explicitly as character to preserve leading zeroes. A literal
`0`, `*`, `NA`, blank or whitespace-only ID is reserved for
missing-value handling and is rejected rather than silently converted.
CSV stores values, not the R subclass or its attributes.

## Downstream pedigree tidying and genetic evaluation

The export preserves source order and does not add founder rows, sort
parents before offspring, infer sex, assign generations or construct
numeric parent indices. Those tasks belong to downstream
pedigree-tidying and genetic-evaluation tools.

Packages such as `visPedigree` interpret their first three columns as
individual, sire and dam. Only a typed-parent view should be passed
directly to that convention:

``` r

typed <- ped_registered[, c("individual_id", "parent1_id", "parent2_id")]
# tidy <- visPedigree::tidyped(typed)
```

Do not pass role-neutral reconstruction slots directly as Sire and Dam:
software may infer unsupported male and female labels from their
positions. Supply independent parent-role information first if a
sex-specific view is required.

Likewise, adding missing founders or treating anonymous parents as
unrelated base individuals is an additional downstream assumption. It is
not evidence provided by
[`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md).
