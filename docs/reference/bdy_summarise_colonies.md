# Summarise bird counts into colonies

Summarise bird counts into colonies

## Usage

``` r
bdy_summarise_colonies(countData)
```

## Arguments

- countData:

  data frame of bird counts (at species level), where each line gives
  the number of birds counted for a given colony, species, and year.
  Must have at least the following columns:

  - 'colony': character, name of the colony

  - 'lat': numeric, latitude of the colony

  - 'lon': numeric, longitude of the colony

  - 'seafront': character, name of the seafront on which the colony is
    located (for instance 'Atlantic', 'Mediterranean'...)

## Value

Sf table of colony information ('colony', 'lat', 'lon', 'seafront',
'colony_code', and 'geometry'), where each line is a different colony
and the following columns:
