# Prepare polygon of country shorelines

This polygon of shorelines in the area covered by colonies selected is
used in maps and in geospatial analyses (e.g., in
[`bdy_calculate_sea_area()`](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdy_calculate_sea_area.md)).
The map is based on the global map included in the package
[bdydata_world_map](https://BaptisteAverly.github.io/BirdynamicPkg/reference/bdydata_world_map.md).

## Usage

``` r
bdy_prepare_countryShape(colonies, buffer)
```

## Arguments

- colonies:

  sf object including colonies to cover by the polygon

- buffer:

  buffer size (in km) around the colonies to include in the polygon

## Value

sf object of countries shoreline in EPSG 2154

## Examples

``` r
if (FALSE) { # \dontrun{
data_pts <- st_as_sf(data.frame(lon=c(-2.3, -5.1, -1.9), lat=c(46.7, 48.5, 49.8)), coords = c("lon","lat"), remove = FALSE, crs=st_crs(4326))
countryShape <- bdy_prepare_countryShape(data_pts, buffer=100)
ggplot(countryShape)+geom_sf()
} # }
```
