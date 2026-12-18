# Run model with no windfarm impact

Computes the null population model (without impact from windfarms) for
the birds species of interest, using either JAGS or NIMBLE /!\\ There is
a known error occurring if using Nimble when there is only one group of
colonies. In such cases, you should use Jags by setting the 'nimble'
argument to FALSE

## Usage

``` r
bdy_model_no_impact(
  group_counts,
  ppa,
  survival,
  fecundity,
  propRepro,
  modelFile,
  nimble = T,
  lightResults = T,
  ny_proj = 30,
  na = 5000,
  nb = 1000,
  ni = 20000,
  nc = 3,
  nt = 5
)
```

## Arguments

- group_counts:

  matrix giving annual bird counts for each group of colonies (rows) and
  each year of interest (columns), as outputted by
  [bdy_process_count_data](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_process_count_data.md)

- ppa:

  matrix giving the proportion of colonies monitored for each group of
  colonies (rows) and each year of interest (columns), as outputted by
  [bdy_process_count_data](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_process_count_data.md)

- survival:

  numeric vector giving the survival rates for the different age classes
  of the species of interest, for example from column 'survival' of
  [bdydata_vital_rates](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_vital_rates.md)

- fecundity:

  numeric vector giving the fecundity rates for the different age
  classes of the species of interest, for example from column
  'fecundity' of
  [bdydata_vital_rates](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_vital_rates.md)

- propRepro:

  numeric vector giving the proportion of reproductive individual for
  the different age classes of the species of interest, for example from
  column 'propRepro' of
  [bdydata_vital_rates](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_vital_rates.md)

- modelFile:

  character, relative path for the text file containing the population
  model as jags code

- nimble:

  boolean, whether to use nimble or jags to compute the bayesian model.
  Jags must be installed on your local machine in order to use it.

- lightResults:

  boolean, whether the output should only be the estimated output useful
  for the model with impact, or the full posterior distribution (can be
  quite heavy)

- ny_proj:

  number of years from the last annual count for which to compute
  population projections

- na:

  Number of iterations to run in the JAGS adaptive phase

- nb:

  Number of iterations at the beginning of the chain to discard (i.e.,
  the burn-in). Does not include the adaptive phase iterations.

- ni:

  Total number of iterations per chain (including burn-in).

- nc:

  Number of Markov chains to run.

- nt:

  Thinning rate. Must be a positive integer.

## Value

Data frame with nrow = ni.  

- If lightResults=T, columns contain estimated group size for the first
  year of projection (one column per group of colonies) and estimated
  annual growth rate (one column per group of colonies).

- If lightRestuls=F, columns contain the full posterior distribution:
  different estimated output for each group of colonies, and each year
  of interest (count years + projection years).

  
Refer to the documentation of packages 'nimble' or 'jagsUI' for details.
