# Package index

## Assignment Workflow

Check the registered evidence, assign test individuals, and inspect
results

- [`check_reference_records()`](https://luansheng.github.io/sibswift/reference/check_reference_records.md)
  : Check sibswift parent and offspring reference-sibling references
- [`assign_families()`](https://luansheng.github.io/sibswift/reference/assign_families.md)
  : sibswift family assignment
- [`classify_assignment_mode()`](https://luansheng.github.io/sibswift/reference/classify_assignment_mode.md)
  : Classify assignment evidence mode for candidate families
- [`discover_parent_pairs()`](https://luansheng.github.io/sibswift/reference/discover_parent_pairs.md)
  : Discover candidate parent pairs without registered families
- [`print(`*`<sibswift_parent_pair_discovery>`*`)`](https://luansheng.github.io/sibswift/reference/print.sibswift_parent_pair_discovery.md)
  : Print method for sibswift_parent_pair_discovery
- [`summary(`*`<sibswift_parent_pair_discovery>`*`)`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md)
  [`print(`*`<sibswift_discovery_summary>`*`)`](https://luansheng.github.io/sibswift/reference/summary.sibswift_parent_pair_discovery.md)
  : Summary method for sibswift_parent_pair_discovery
- [`print(`*`<sibswift_preflight>`*`)`](https://luansheng.github.io/sibswift/reference/print.sibswift_preflight.md)
  : Print an sibswift preflight result
- [`print(`*`<sibswift_reference_check>`*`)`](https://luansheng.github.io/sibswift/reference/print.sibswift_reference_check.md)
  : Print an sibswift reference check
- [`print(`*`<sibswift_result>`*`)`](https://luansheng.github.io/sibswift/reference/print.sibswift_result.md)
  : Print method for sibswift_result
- [`summary(`*`<sibswift_result>`*`)`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)
  [`print(`*`<sibswift_assignment_summary>`*`)`](https://luansheng.github.io/sibswift/reference/summary.sibswift_result.md)
  : Summary method for sibswift_result

## Data and Quality Control

Read, validate, filter, and simulate genotype data

- [`assignment_preflight()`](https://luansheng.github.io/sibswift/reference/assignment_preflight.md)
  : Preflight sibswift assignment inputs
- [`read_genotype()`](https://luansheng.github.io/sibswift/reference/read_genotype.md)
  : Read genotype dosage matrix
- [`read_parents()`](https://luansheng.github.io/sibswift/reference/read_parents.md)
  : Read parents table
- [`read_ref_sibs()`](https://luansheng.github.io/sibswift/reference/read_ref_sibs.md)
  : Read reference-sibling table
- [`read_candidate_parents()`](https://luansheng.github.io/sibswift/reference/read_candidate_parents.md)
  : Read candidate parents catalog
- [`qc_filter()`](https://luansheng.github.io/sibswift/reference/qc_filter.md)
  : Quality control filter for genotype data
- [`estimate_marker_error()`](https://luansheng.github.io/sibswift/reference/estimate_marker_error.md)
  : Estimate per-marker genotype error rates from reference families
- [`simulate_sibship_data()`](https://luansheng.github.io/sibswift/reference/simulate_sibship_data.md)
  : Simulate sibswift example data

## Result Export and Validation

Validate result objects, inspect the output dictionary, and export
public tables

- [`as_pedigree()`](https://luansheng.github.io/sibswift/reference/as_pedigree.md)
  : Convert sibswift results to an individual-level pedigree
- [`validate_result_object()`](https://luansheng.github.io/sibswift/reference/validate_result_object.md)
  : Validate a sibswift result
- [`result_dictionary()`](https://luansheng.github.io/sibswift/reference/result_dictionary.md)
  : Data dictionary for sibswift result tables
- [`write_result_tables()`](https://luansheng.github.io/sibswift/reference/write_result_tables.md)
  : Write sibswift results to CSV

## Offspring-only Reconstruction

Reconstruct full-sib families and anonymous shared-parent groups from
offspring genotypes

- [`reconstruct_sibships()`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  [`print(`*`<sibswift_fs_reconstruction>`*`)`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  [`summary(`*`<sibswift_fs_reconstruction>`*`)`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  [`print(`*`<sibswift_reconstruction_summary>`*`)`](https://luansheng.github.io/sibswift/reference/reconstruct_sibships.md)
  : Reconstruct full-sib families and shared-parent groups

## Relationship Diagnostics

Inspect parent-offspring compatibility, sibling similarity, and
unknown-family evidence

- [`mendelian_conflict()`](https://luansheng.github.io/sibswift/reference/mendelian_conflict.md)
  : Compute Mendelian conflict rate
- [`ref_sib_ibs()`](https://luansheng.github.io/sibswift/reference/ref_sib_ibs.md)
  : Compute reference-sibling IBS similarity
- [`assignment_diagnostics()`](https://luansheng.github.io/sibswift/reference/assignment_diagnostics.md)
  : Compute known-vs-unknown likelihood-ratio diagnostics

## Additional Diagnostic Entry Points

Specialized parentage, parent-record and reference-sibling diagnostics

- [`parentage_log_likelihood()`](https://luansheng.github.io/sibswift/reference/parentage_log_likelihood.md)
  : Compute error-aware parentage log-likelihoods
- [`parent_repair_candidates()`](https://luansheng.github.io/sibswift/reference/parent_repair_candidates.md)
  : Check family-level parent record repair candidates
- [`ref_sib_evidence()`](https://luansheng.github.io/sibswift/reference/ref_sib_evidence.md)
  : Check reference-sibling family-label trust with leave-one-out
  evidence

## Visualization

Plotting functions for exploring assignment results

- [`plot_score_distribution()`](https://luansheng.github.io/sibswift/reference/plot_score_distribution.md)
  : Plot score distribution
- [`plot_topk()`](https://luansheng.github.io/sibswift/reference/plot_topk.md)
  : Plot top-k candidates for an individual
- [`plot_rejection_diagnostics()`](https://luansheng.github.io/sibswift/reference/plot_rejection_diagnostics.md)
  : Plot non-assignment diagnostics
