# Getting Started with sibswift

## Installation

The current release is `0.8.0`. Install it from GitHub, or install a
source checkout:

``` r

# Install the GitHub release.
# install.packages("pak")
pak::pak("luansheng/sibswift")

# Or install from the package source directory.
install.packages(".", repos = NULL, type = "source")
```

The version on the default branch may change without a release. A source
install compiles the C++ sources, so it needs a C++ compiler, GNU make,
and a BLAS and LAPACK implementation; R supplies a BLAS and LAPACK. The
rest of this tutorial assumes that the package is installed.

``` r

suppressPackageStartupMessages(library(sibswift))
```

## What this tutorial covers

A **reference sibling** (`ref_sib`) is a genotyped offspring with a
trusted registered family label, used as a reference for its family.

This tutorial runs the complete registered-family workflow on a small
simulated data set:

1.  create genotype, parent, reference-sibling, and test objects;
2.  estimate marker-specific error rates;
3.  check the registered evidence and freeze the check;
4.  assign test individuals to registered families;
5.  read the assignment and rejection fields;
6.  check the result against the simulated truth.

The example is deliberately small. The same calls apply to production
data; the input contracts and threshold choices are described in the
other tutorials.

## Create the input objects

[`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)
returns a genotype matrix and the three reference tables used by the
workflow. The simulation also records the true labels so that the
example can be checked, but a real analysis does not have this
information.

``` r

sim <- simulate_sibship_data(
  n_families = 4,
  n_snps = 300,
  n_offspring_per_family = 5,
  n_ref_sibs_per_family = 3,
  n_unknown = 4,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)
#> ℹ Simulating data: 4 families, 300 SNPs
#> ✔ Simulated 44 individuals x 300 markers

dim(sim$genotype)
#> [1]  44 300
sim$parents
#>   family_id sire_id dam_id
#> 1    FAM001 SIRE001 DAM001
#> 2    FAM002 SIRE002 DAM002
#> 3    FAM003 SIRE003 DAM003
#> 4    FAM004 SIRE004 DAM004
head(sim$ref_sibs, 3)
#>   individual_id family_id weight
#> 1   FAM001_ANC1    FAM001      1
#> 2   FAM001_ANC2    FAM001      1
#> 3   FAM001_ANC3    FAM001      1
```

The objects have fixed roles:

| Object | Meaning |
|----|----|
| `sim$genotype` | individuals in rows and markers in columns; values are `0`, `1`, `2`, or `NA` |
| `sim$parents` | one row per registered family with its available `sire_id` and `dam_id` |
| `sim$ref_sibs` | reference siblings with an `individual_id` and a trusted registered `family_id` |
| `sim$true_labels` | simulated truth; not available in a real analysis |

The genotype matrix must have unique individual IDs in the row names,
unique marker IDs in the column names, and a consistent allele
orientation across parents, reference siblings, and tests.

## Define the test cohort

`test_ids` is the list of individuals whose family membership is
unknown. It must not contain parents, reference siblings, or any other
individual used to build the reference model.

``` r

test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)

length(test_ids)
#> [1] 24

reference_ids <- unique(c(
  sim$parents$sire_id,
  sim$parents$dam_id,
  sim$ref_sibs$individual_id
))

length(intersect(test_ids, reference_ids))
#> [1] 0
```

The second count is zero, so the test cohort and the reference cohort do
not overlap.

## Estimate marker error

[`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md)
estimates a marker-specific error rate from the registered parent and
reference-sibling records. The estimate is conservative: markers with
weak evidence are penalised rather than allowed to inflate the apparent
quality of the reference set.

``` r

error_fit <- estimate_marker_error(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs
)

summary(error_fit$marker_error)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> 0.001414 0.001414 0.001414 0.001414 0.001414 0.001414
```

The marker-specific vector is passed to both the check and the
assignment. Using one vector in both places keeps the frozen reference
evidence and the test scoring on the same error model.

## Check the registered evidence

[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
checks the parent records, the reference-sibling labels, and whether
each family label is genetically identifiable. A family with
`assignment_ready = TRUE` may contribute a formal label to the
assignment.

``` r

check <- check_reference_records(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs,
  error_rate = error_fit$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

check$families[, c(
  "family_id",
  "reference_composition",
  "status",
  "assignment_ready",
  "family_identifiable"
)]
#>   family_id reference_composition status assignment_ready family_identifiable
#> 1    FAM001                 2P+3O   PASS             TRUE                TRUE
#> 2    FAM002                 2P+3O   PASS             TRUE                TRUE
#> 3    FAM003                 2P+3O   PASS             TRUE                TRUE
#> 4    FAM004                 2P+3O   PASS             TRUE                TRUE

table(check$ref_sibs$status)
#> 
#> CONFIRMED 
#>        12
```

All four families pass this clean simulation, and all twelve reference
siblings are confirmed. Passing the same check object to
[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
freezes these conclusions: the test cohort is not used to re-check the
reference records.

## Run the Static assignment

[`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
compares each test individual with the registered families and returns
either an accepted family or an explicit rejection.

``` r

fit <- assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
         ref_sibs, test_ids = test_ids, reference_check = check, error_rate = error_fit$
         marker_error, top_k = 5L, backend = "cpp", control = list(
         min_effective_markers = 20L, cluster_self_only = FALSE,
         single_parent_cluster_check = FALSE))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 20 assigned, 4 not assigned (REJECT)

fit
#> 
#> ── sibswift Assignment Result ──────────────────────────────────────────────────
#> Total individuals: 24
#> Assigned: 20 (83.3%)
#> Not assigned (REJECT): 4 (16.7%)
#> Scored family columns: 4 (candidate columns, not registered-family count)
#> Not assigned includes UNKNOWN controls and records whose evidence did not meet
#> the assignment criteria; it is not an error rate or proof of unrelatedness.
#> Model: reference_checked_relation_predictive_v2 (cpp);
#> background=reference_records_unvalidated; top_k=5; min_log_BF=4.605;
#> min_gap=2.303
```

The summary reports the number of assigned and rejected individuals. The
decision is made against the frozen check, not against the composition
of the test cohort.

## Read the assignment

`fit$assignment` has one row per test individual. The decision columns
are `assigned_family`, `status`, and `reject_reason`. The remaining
columns report the evidence behind the decision.

``` r

table(fit$assignment$status)
#> 
#> ASSIGNED   REJECT 
#>       20        4

head(fit$assignment[, c(
  "individual_id",
  "assigned_family",
  "status",
  "best_mode",
  "top1_log_bf",
  "family_gap_log_score",
  "relation_gap_log_bf",
  "top_alternative_relationship",
  "effective_marker_count"
)], 8)
#>   individual_id assigned_family   status    best_mode top1_log_bf
#> 1   FAM001_OFF1          FAM001 ASSIGNED trio+ref_sib    91.64529
#> 2   FAM001_OFF2          FAM001 ASSIGNED trio+ref_sib    97.43687
#> 3   FAM001_OFF3          FAM001 ASSIGNED trio+ref_sib   103.44146
#> 4   FAM001_OFF4          FAM001 ASSIGNED trio+ref_sib    90.33919
#> 5   FAM001_OFF5          FAM001 ASSIGNED trio+ref_sib    95.95095
#> 6   FAM002_OFF1          FAM002 ASSIGNED trio+ref_sib    91.34590
#> 7   FAM002_OFF2          FAM002 ASSIGNED trio+ref_sib   113.39027
#> 8   FAM002_OFF3          FAM002 ASSIGNED trio+ref_sib    85.21114
#>   family_gap_log_score relation_gap_log_bf top_alternative_relationship
#> 1             424.5487            59.30239                          MHS
#> 2             454.1580            61.24925                          MHS
#> 3             492.8735            62.37554                          PHS
#> 4             414.5456            57.84302                          PHS
#> 5             444.4477            59.31839                          PHS
#> 6             473.9367            53.37894                          PHS
#> 7             519.8058            73.60400                          PHS
#> 8             431.6895            53.37403                          PHS
#>   effective_marker_count
#> 1                    296
#> 2                    295
#> 3                    295
#> 4                    296
#> 5                    294
#> 6                    293
#> 7                    294
#> 8                    297

subset(
  fit$assignment,
  status == "REJECT",
  select = c("individual_id", "reject_reason")
)
#>    individual_id
#> 21    UNKNOWN001
#> 22    UNKNOWN002
#> 23    UNKNOWN003
#> 24    UNKNOWN004
#>                                                                    reject_reason
#> 21 known_vs_unknown_below_threshold;conflict_too_high;relationship_unknown_like;
#> 22 known_vs_unknown_below_threshold;conflict_too_high;relationship_unknown_like;
#> 23 known_vs_unknown_below_threshold;conflict_too_high;relationship_unknown_like;
#> 24 known_vs_unknown_below_threshold;conflict_too_high;relationship_unknown_like;
```

In this simulation the twenty registered offspring are assigned and the
four unknown-family individuals are rejected. A rejection is a result,
not a failure: the individual did not pass the known-family, family-gap,
relationship, marker, or conflict checks.

`top1_log_bf` measures support for the leading family against the
unsampled-family background. `family_gap_log_score` measures separation
from the next genetically distinct family. `relation_gap_log_bf`
measures full-sib support over the strongest half-sib or unknown
alternative. The three checks answer different questions; a large
leading score alone is not sufficient.

## Inspect candidate-level evidence

`fit$topk` keeps the ranked candidate evidence for each individual. It
is a diagnostic table; it does not add assignments beyond the decision
columns.

``` r

first_id <- fit$assignment$individual_id[[1L]]

fit$topk[[first_id]][, c(
  "rank",
  "family_id",
  "log_bf",
  "conflict",
  "effective_marker_count",
  "reference_family_status"
)]
#>   rank family_id     log_bf  conflict effective_marker_count
#> 1    1    FAM001   91.64529 0.0000000                    296
#> 2    2    FAM002 -332.90341 0.2055749                    296
#> 3    3    FAM004 -342.18656 0.2034483                    296
#> 4    4    FAM003 -407.69881 0.2424242                    296
#>   reference_family_status
#> 1                    PASS
#> 2                    PASS
#> 3                    PASS
#> 4                    PASS
```

The `reference_family_status` column carries the check conclusion into
the candidate table. A family that did not pass the check does not
become assignable merely because it appears in the top-k list.

## Check the result against the simulated truth

Because this is a simulation, the true labels are known. The following
summary separates known-family coverage, correctness among assigned
known individuals, wrong assignment among known individuals, and false
assignment of unknown-family individuals. These four quantities answer
different questions and should be reported separately.

``` r

truth <- unname(sim$true_labels[fit$assignment$individual_id])
known <- truth != "UNKNOWN"
accepted <- fit$assignment$status == "ASSIGNED"

data.frame(
  known_coverage = mean(accepted[known]),
  known_correctness = mean(
    fit$assignment$assigned_family[known & accepted] ==
      truth[known & accepted]
  ),
  known_wrong_assignment_rate = mean(
    accepted[known] &
      fit$assignment$assigned_family[known] != truth[known]
  ),
  unknown_false_assignment_rate = mean(accepted[!known])
)
#>   known_coverage known_correctness known_wrong_assignment_rate
#> 1              1                 1                           0
#>   unknown_false_assignment_rate
#> 1                             0
```

In a real analysis the truth vector is unavailable. Use held-out
families, independent labels, or a controlled-mating validation set to
estimate these quantities; do not use the test cohort itself.

## Result contracts and diagnostic boundaries

Use `NA` for missing genotype calls. All supported entry points reject
`NaN`; normalise `NaN` to `NA` before analysis. `population_af` is the
dosage-allele frequency. An unnamed length-one value is broadcast to all
markers in assignment and parent-pair discovery; a named scalar must
name every marker or the call errors. Supply a full named vector when
markers differ, and always use a full named vector for offspring-only
reconstruction.

`summary(fit)` returns a typed `sibswift_assignment_summary` with a
readable printed form.
[`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
checks the result and
[`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
exports the documented tables.
[`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
describes the columns. The tables remain data frames; the typed summary
objects are not a comprehensive typed accessor API.

When `error_rate` is omitted, assignment, reference checking and
parent-pair discovery use the working default `0.01`; an explicit value,
including the previous `0.001` default, is used unchanged.
[`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)
keeps its own `0.001` data-generation default.

`error_rate = 0` means an error-free likelihood model. A genotype that
is impossible under every candidate can then produce `-Inf` log
evidence, a `-Inf` or `Inf` gap, or an `NA` gap when two `-Inf` values
are subtracted. These are arithmetic boundary indicators, not posterior
probabilities. Parent-pair discovery warns when a supplied rate is zero.

[`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)
stops if filtering would remove every marker or every individual; it
does not return an empty matrix as a successful QC result.

Preflight duplicate screening is a candidate search, not proof of no
duplicates. The fingerprint groups records by exact 8-marker missing
patterns, so pairs with different missing patterns may not be proposed.
If the panel has fewer markers than `min_duplicate_markers`, the
preflight records `DUPLICATE_PANEL_TOO_SHORT`; if missing calls affect
the fingerprint, it records `DUPLICATE_FINGERPRINT_MISSING_PATTERN`.
These are INFO issues, and an empty `duplicate_candidates` table should
not be reported as a negative duplicate result.

## Next steps

- `reference-check-and-assignment.Rmd` explains how parent and
  reference-sibling problems are diagnosed, and how the evidence modes
  are chosen.
- `candidate-parents-and-sparse-families.Rmd` covers candidate-parent
  rosters, new-cross and latent-parent diagnostics, and
  cluster-self-only evidence.
- `performance-and-reuse.Rmd` covers backends, parallel execution,
  memory, and frozen-check reuse.
