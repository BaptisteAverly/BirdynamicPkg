# Prepare population size vector for models

Builds a vector of population size, for each age class, using a Leslie
matrix to get the Stable Age Distribution (SAD). Used by
[bdy_model_no_impact](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_model_no_impact.md)

## Usage

``` r
bdy_get_pop_vector(nb_pair, s, f, pr, type = "post")
```

## Arguments

- nb_pair:

  a single number. Number of Pairs of reproductive individuals.

- s:

  numeric vector giving the survival rates for the different age classes
  of the species of interest, for example from column 'survival' of
  [bdydata_vital_rates](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_vital_rates.md)

- f:

  numeric vector giving the fecundity rates for the different age
  classes of the species of interest, for example from column
  'fecundity' of
  [bdydata_vital_rates](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_vital_rates.md)

- pr:

  numeric vector giving the proportion of reproductive individual for
  the different age classes of the species of interest, for example from
  column 'propRepro' of
  [bdydata_vital_rates](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_vital_rates.md)

- type:

  character, either "pre" or "post" breeding

## Value

numeric vector giving for each age class the estimated total number of
individuals
