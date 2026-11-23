# Create pretty result table

Transform raw result tables to a table ready to be used for reporting

## Usage

``` r
bdy_pretty_result_table(Raw_ResTables, type)
```

## Arguments

- Raw_ResTables:

  Raw result tables from function
  [`bdy_raw_res_tables()`](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_raw_res_tables.md)

- type:

  Character, either "national" or "subpop", indicating what table to
  transform

## Value

A clean table with initial population, mortality, relative impact,
extinction probability and their confidence intervals
