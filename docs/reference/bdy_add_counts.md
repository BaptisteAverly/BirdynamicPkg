# Add additional count data

Used to add to or replace the default count data included in the
package.

## Usage

``` r
bdy_add_counts(
  new_count_table,
  removeNewDuplicates = T,
  replaceDefaultTable = F
)
```

## Arguments

- new_count_table:

  data frame containing the count data to be added to the default one.
  Must contain the following columns:

  - 'colony': character, unique identifier for the colony in which the
    count was done

  - 'lon': numeric, longitude of the colony (WGS84)

  - 'lat': numeric, latitude of the colony (WGS84)

  - 'seafront': character, which sea front is the colony located in

  - 'species_latin': character, latin name of the species counted. For a
    list of available species, see bdydata_seasons\$species_latin

  - 'year': numeric, year during which the count was done

  - 'count': numeric, number of breeding pair counted for a given
    colony, species, and year

- removeNewDuplicates:

  boolean. If TRUE (default), then potential duplicated rows (same
  longitude, latitude, species, and count year) will be removed from the
  count table provided by the user (argument new_count_table). if FALSE,
  then potential duplicated rows will be removed from the default count
  table (bdydata_colonies_counts_low_res).

- replaceDefaultTable:

  boolean. If FALSE (default), then provided table (argument
  new_count_table), will be appended to the default count table
  (bdydata_colonies_counts_low_res). If TRUE, then provided table will
  completely remplace the default table.

## Value

Updated data frame with formatted count data
