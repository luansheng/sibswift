# Resolve role-table ID and role columns

Normalize a role table to `parent_id` / `role` columns. The ID column
may be named `sample_id`, `individual_id`, `id`, or `parent_id`; the
role column must be named `role`. Role values are trimmed and
upper-cased.

## Usage

``` r
.resolve_role_table(dat, arg = "role_table")
```

## Arguments

- dat:

  A data.frame read from a role table.

- arg:

  Argument name used in error messages.

## Value

A data.frame with normalized `parent_id` and `role` columns.
