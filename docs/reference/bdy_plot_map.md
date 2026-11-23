# Create interactive result map

Summarise results in an interactive leaflet map

## Usage

``` r
bdy_plot_map(mod_out, Raw_ResTables, windfarms, BufferForaging = NULL)
```

## Arguments

- mod_out:

  Raw outputs of Bird dynamic models

- Raw_ResTables:

  Raw result tables from function
  [`bdy_raw_res_tables()`](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_raw_res_tables.md)

- windfarms:

  sf object of windfarms

- BufferForaging:

  sf object of species buffers of foraging around colonies to be plotted
  on the interactive map

## Value

htmlwidget (leaflet)
