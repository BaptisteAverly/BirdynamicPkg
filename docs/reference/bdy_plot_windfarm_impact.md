# Create plot with windfarm impact by parc

Plot impact of each windfarm on each species

## Usage

``` r
bdy_plot_windfarm_impact(Raw_ResTables, formatted_mortality)
```

## Arguments

- Raw_ResTables:

  Raw result tables from function
  [`bdy_raw_res_tables()`](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_raw_res_tables.md)

- formatted_mortality:

  formatted table of collision, for instance using
  [bdydata_mortality_example](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_mortality_example.md)

## Value

list with a ggplot object and a table of raw results
