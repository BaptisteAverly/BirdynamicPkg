# Calculate proportion of sea around colony

Calculates the proportion of sea area around the colonies of interest
(the ratio between marine surface and terrestrial surface within the
foraging range of the species of interest). Used by
[`bdy_apportionning()`](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_apportionning.md)
to compute mortality weights between colonies.

## Usage

``` r
bdy_calculate_sea_area(max_foraging_range, colonies, buffer = 100)
```

## Arguments

- max_foraging_range:

  numeric, max foraging range of the species of interest in kilometers

- colonies:

  sf object with each row being a colony where the species of interest
  is present. Must have at least the following columns:

  - 'geometry': coordinates of the colony

  - 'colony_code': character, unique identifier for the colony.

- buffer:

  Buffer size (in km) to map countries shorelines (parameter 'buffer' in
  `bdy_calculate_sea_area()`)

## Value

named numeric vector indicating the proportion of sea area for each
colony provided
