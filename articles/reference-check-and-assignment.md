# Reference Check and Assignment

``` r

suppressPackageStartupMessages(library(sibswift))
```

## Why check before assignment

A **reference sibling** (`ref_sib`) is a genotyped offspring with a
trusted registered family label, used as a reference for its family.

A registered family label is only as good as the records behind it. A
reference sibling may be assigned to the wrong family, a parent record
may hold the wrong individual, or two registered labels may describe the
same parental pair. If those problems enter the test scoring unchecked,
a wrong reference label can look like strong evidence.

[`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
examines the registered evidence before any test individual is scored.
The check does not decide test membership. It answers a separate
question: which parent, reference-sibling, and family records are
coherent enough to freeze for the assignment stage?

This tutorial uses simulated records with deliberately introduced
problems. The same diagnostics apply to real data, where the true labels
are unknown.

## Simulate an imperfect reference set

The simulation below mislabels one tenth of the reference siblings and
replaces one quarter of the parent records with a related alternative.
The genotype matrix, the true labels, and the recorded labels are kept
separately.

``` r

sim <- simulate_sibship_data(
  n_families = 4,
  n_snps = 250,
  n_offspring_per_family = 5,
  n_ref_sibs_per_family = 3,
  n_unknown = 3,
  ref_sib_mislabel_rate = 0.1,
  parent_error_rate = 0.25,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 7
)
#> ℹ Simulating data: 4 families, 250 SNPs
#> ✔ Simulated 43 individuals x 250 markers

dim(sim$genotype)
#> [1]  43 250
sim$parents
#>   family_id sire_id dam_id
#> 1    FAM001 SIRE004 DAM001
#> 2    FAM002 SIRE002 DAM002
#> 3    FAM003 SIRE003 DAM003
#> 4    FAM004 SIRE001 DAM004
```

Compare the recorded reference-sibling labels with the simulated truth.
In a real data set the `true_family` column would not exist; the check
has to infer the conflict from the genotypes.

``` r

ref_sib_check <- data.frame(
  individual_id = sim$ref_sibs$individual_id,
  recorded_family = sim$ref_sibs$family_id,
  true_family = unname(sim$true_ref_sib_labels[sim$ref_sibs$individual_id])
)

subset(ref_sib_check, recorded_family != true_family)
#>   individual_id recorded_family true_family
#> 9   FAM003_ANC3          FAM004      FAM003
```

One reference sibling carries a wrong family label. The parent table
also shows an exchange: `FAM001` records `SIRE004`, while `FAM004`
records `SIRE001`. The check should flag both records without rewriting
them.

## Estimate marker error

The marker-error estimate is computed from the registered records. It is
passed to the check and then to the assignment, so that both stages use
the same error model.

``` r

error_fit <- estimate_marker_error(
  genotype = sim$genotype,
  parents = sim$parents,
  ref_sibs = sim$ref_sibs
)

summary(error_fit$marker_error)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.07429 0.07429 0.07429 0.07429 0.07429 0.07429
```

## Check the family records

The family table reports the observed reference composition, the check
status, and whether the label is assignment-ready. The reference-sibling
and parent tables report the individual records that produced those
conclusions.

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
  "genetic_status",
  "label_status",
  "family_identifiable"
)]
#>   family_id reference_composition status assignment_ready genetic_status
#> 1    FAM001                 2P+3O   PASS             TRUE      SUPPORTED
#> 2    FAM002                 2P+3O   PASS             TRUE      SUPPORTED
#> 3    FAM003                 2P+2O   PASS             TRUE      SUPPORTED
#> 4    FAM004                 2P+4O   PASS             TRUE      SUPPORTED
#>           label_status family_identifiable
#> 1      REGISTERED_ONLY                TRUE
#> 2 REGISTERED_SUPPORTED                TRUE
#> 3 REGISTERED_SUPPORTED                TRUE
#> 4      REGISTERED_ONLY                TRUE

subset(
  check$ref_sibs,
  status != "CONFIRMED",
  select = c(
    "individual_id",
    "recorded_family",
    "status",
    "suggested_family"
  )
)
#>   individual_id recorded_family      status suggested_family
#> 9   FAM003_ANC3          FAM004 MISASSIGNED           FAM003

check$parents[, c(
  "family_id",
  "status",
  "recorded_sire_id",
  "recorded_dam_id",
  "best_alternative_sire",
  "best_alternative_dam",
  "delta_loglik"
)]
#>   family_id         status recorded_sire_id recorded_dam_id
#> 1    FAM001 POSSIBLE_ERROR          SIRE004          DAM001
#> 2    FAM002      SUPPORTED          SIRE002          DAM002
#> 3    FAM003      SUPPORTED          SIRE003          DAM003
#> 4    FAM004 POSSIBLE_ERROR          SIRE001          DAM004
#>   best_alternative_sire best_alternative_dam delta_loglik
#> 1               SIRE001               DAM001    176.10579
#> 2               SIRE002                 <NA>   -123.00830
#> 3                  <NA>               DAM003    -71.61954
#> 4               SIRE004               DAM004    178.17430
```

The mislabeled reference sibling is reported as `MISASSIGNED` and points
to `FAM003`, the family its genotype supports. Because the recorded
label moved that reference sibling to `FAM004`, the observed
compositions become `2P+2O` for `FAM003` and `2P+4O` for `FAM004`. The
composition is a description of the records, not a correction of them.

The two parent exchanges are reported as `POSSIBLE_ERROR`. The check
shows the best alternative parent and the log-likelihood difference. It
does not apply the alternative, change the parent table, or silently
drop the family. A correction is a separate, reviewable decision.

[`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md)
and
[`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md)
provide more detailed diagnostics for individual records. They are
advisory entry points; they do not change the formal assignment model.

## Evidence modes

[`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md)
reports which family evidence configuration is available for each
registered family. The mode depends on the number of typed parents and
the number of usable reference siblings, not on the test individuals.

``` r

parents_1p <- sim$parents
parents_1p$dam_id[parents_1p$family_id == "FAM001"] <- NA

parents_0p <- sim$parents
parents_0p[
  parents_0p$family_id == "FAM001",
  c("sire_id", "dam_id")
] <- NA

ref_sibs_0p1o <- rbind(
  sim$ref_sibs[sim$ref_sibs$family_id != "FAM001", ],
  sim$ref_sibs[sim$ref_sibs$family_id == "FAM001", ][1, ]
)

detect_modes <- function(parents, ref_sibs) {
  classify_assignment_mode(sim$genotype, parents, ref_sibs)$mode
}

data.frame(
  full = detect_modes(sim$parents, sim$ref_sibs),
  one_parent = detect_modes(parents_1p, sim$ref_sibs),
  no_parent = detect_modes(parents_0p, sim$ref_sibs),
  no_parent_one_ref_sib = detect_modes(parents_0p, ref_sibs_0p1o)
)
#>           full   one_parent    no_parent no_parent_one_ref_sib
#> 1 trio_ref_sib  duo_ref_sib ref_sib_only          ref_sib_only
#> 2 trio_ref_sib trio_ref_sib trio_ref_sib          trio_ref_sib
#> 3 trio_ref_sib trio_ref_sib trio_ref_sib          trio_ref_sib
#> 4 trio_ref_sib trio_ref_sib trio_ref_sib          trio_ref_sib
```

The four columns show the same family set under four reference
configurations:

- `trio_ref_sib`: both parents and at least one reference sibling;
- `duo_ref_sib`: one typed parent and at least one reference sibling;
- `ref_sib_only`: no typed parent and reference siblings that can be
  used to infer a shared parental pair.

The last column uses the same `ref_sib_only` label for the zero-parent,
one-reference-sibling record, but the mode name alone does not make that
family assignable. The reference composition is `0P+1O`, and the check
marks it `INSUFFICIENT_INFORMATION`. Cluster-self-only evidence, covered
in the next tutorial, is a separate and explicitly weaker route.

## Assign with the frozen reference

The assignment below uses the checked reference object, not a fresh
check of the test cohort. The reference records still contain the label
and parent problems, so the reference-check conclusions travel with the
assignment and appear in the candidate and status fields.

``` r

test_ids <- c(
  grep("_OFF", rownames(sim$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
)

fit <- assign_families(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$
         ref_sibs, test_ids = test_ids, reference_check = check, error_rate = error_fit$
         marker_error, backend = "cpp", control = list(min_effective_markers = 20L,
         cluster_self_only = FALSE, single_parent_cluster_check = FALSE))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 20 assigned, 3 not assigned (REJECT)

table(fit$assignment$status)
#> 
#> ASSIGNED   REJECT 
#>       20        3

subset(
  fit$assignment,
  status == "REJECT",
  select = c("individual_id", "reject_reason")
)
#>    individual_id                                               reject_reason
#> 21    UNKNOWN001 known_vs_unknown_below_threshold;relationship_unknown_like;
#> 22    UNKNOWN002 known_vs_unknown_below_threshold;relationship_unknown_like;
#> 23    UNKNOWN003 known_vs_unknown_below_threshold;relationship_unknown_like;
```

The deliberately imperfect reference set still produces assignments for
the registered offspring in this example, because the reference-sibling
and parent problems are local and the check marks the affected records.
The important output is not only the assigned count: it is the
combination of the check flags, the candidate-family status, and the
rejection reasons.

## Error diagnostics

`fit$error_consistency` compares the observed Mendelian conflict rate
with the rate expected under the supplied marker-error model. The
summary is a diagnostic, not a decision threshold.

``` r

fit$error_consistency$overall[, c(
  "n_included",
  "n_families",
  "n_informative_families",
  "n_calls",
  "n_conflicts",
  "observed_rate",
  "expected_rate",
  "status",
  "note"
)]
#>   n_included n_families n_informative_families n_calls n_conflicts
#> 1         10          2                      2    2432           3
#>   observed_rate expected_rate       status                              note
#> 1   0.001233553    0.05206201 INSUFFICIENT insufficient_informative_families
```

With four families, only two families provide enough informative calls
for a stable comparison. The status is `INSUFFICIENT` because the number
of informative families is below the minimum; it does not mean the
assignment failed. A larger reference set can support a `WITHIN_ASSUMED`
result.

``` r

sim6 <- simulate_sibship_data(
  n_families = 6,
  n_snps = 250,
  n_offspring_per_family = 4,
  n_ref_sibs_per_family = 3,
  n_unknown = 3,
  missing_rate = 0.01,
  error_rate = 0.001,
  seed = 42
)
#> ℹ Simulating data: 6 families, 250 SNPs
#> ✔ Simulated 57 individuals x 250 markers

test_ids6 <- c(
  grep("_OFF", rownames(sim6$genotype), value = TRUE),
  grep("^UNKNOWN", rownames(sim6$genotype), value = TRUE)
)

error_fit6 <- estimate_marker_error(
  genotype = sim6$genotype,
  parents = sim6$parents,
  ref_sibs = sim6$ref_sibs
)

check6 <- check_reference_records(
  genotype = sim6$genotype,
  parents = sim6$parents,
  ref_sibs = sim6$ref_sibs,
  error_rate = error_fit6$marker_error,
  min_effective_markers = 20L
)
#> ℹ Checking complete reference bundles before reference-sibling LOO...
#> ℹ Localizing reference-sibling records with conditional leave-one-out models...

fit6 <- assign_families(genotype = sim6$genotype, parents = sim6$parents, ref_sibs = sim6$
          ref_sibs, test_ids = test_ids6, reference_check = check6, error_rate = error_fit6$
          marker_error, backend = "cpp", control = list(min_effective_markers = 20L,
          cluster_self_only = FALSE, single_parent_cluster_check = FALSE))
#> ℹ Step 1/5: Freezing the parent and reference-sibling reference check...
#> ℹ Step 2/5: Building family posterior-predictive models...
#> ℹ Step 3/5: Computing diagnostic conflict and reference-sibling matrices...
#> ℹ Step 4/5: Computing explicit known-vs-unknown diagnostics...
#> ℹ Step 5/5: Applying stable top-k and rejection rules...
#> ✔ Assignment finished: 24 assigned, 3 not assigned (REJECT)

fit6$error_consistency$overall[, c(
  "n_included",
  "n_families",
  "n_informative_families",
  "n_calls",
  "n_conflicts",
  "observed_rate",
  "expected_rate",
  "status",
  "ci_method"
)]
#>   n_included n_families n_informative_families n_calls n_conflicts
#> 1         24          6                      6    5818           8
#>   observed_rate expected_rate         status                     ci_method
#> 1   0.001375043   0.002402273 WITHIN_ASSUMED delete_one_family_sensitivity
```

`WITHIN_ASSUMED` means the observed conflict rate is compatible with the
supplied error model. The interval is a delete-one-family sensitivity
check, not a replacement for an external calibration data set.

## What the check does not do

- It does not calibrate `tau_unsampled_bf`. The default `log(10)` is a
  development placeholder, not a validated production threshold;
  evaluate it on independent data before routine use.
- It does not rewrite parent or reference-sibling records.
- It does not turn a `POSSIBLE_ERROR` parent into an accepted
  alternative.
- It does not guarantee that a passing family is biologically correct;
  it reports the evidence available in the supplied records.
- It does not use the test cohort to validate the reference set.

If a record is corrected, rebuild the checked reference and rerun the
assignment. A frozen reference describes the materials that produced it;
it is not a permanent certificate for a changed input file.

## Next steps

- `candidate-parents-and-sparse-families.Rmd` shows how a candidate
  parent set produces new-cross and latent-parent diagnostics, and how
  sparse families are handled.
- `performance-and-reuse.Rmd` explains how to reuse the frozen reference
  across batches and how same-source checks protect that reuse.
