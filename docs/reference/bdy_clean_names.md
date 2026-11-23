# Harmonise windfarm names

Removes white spaces and special characters in each string of a vector.
Used to homogenize windfarm names.

## Usage

``` r
bdy_clean_names(any_words)
```

## Arguments

- any_words:

  Vector of names to clean

## Value

Vector of clean names

## Examples

``` r
bdy_clean_names("Port-Leucate___23:bis")
#> [1] "port_leucate_23bis"
```
