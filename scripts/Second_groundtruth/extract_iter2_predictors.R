## Extract 10m (1-3arc) predictors at the iter2 presence points.
## Produces: data/Data4modelling/3m-presence-iter2-10m-predictors.csv

suppressMessages({
  library(sf)
  library(terra)
  library(dplyr)
  library(readr)
})

p2proj <- rprojroot::find_root(rprojroot::is_git_root)
source(file.path(p2proj, 'scripts', 'core_functions.R'))

p2proc <- file.path(p2proj, 'data', 'spatial', 'processed')
pts_path <- file.path(p2proj, 'data', 'Data4modelling', '3m-presence-iter2.gpkg')
out_path <- file.path(p2proj, 'data', 'Data4modelling',
                      '3m-presence-iter2-10m-predictors.csv')

pts <- st_read(pts_path, quiet = TRUE)
xy  <- st_coordinates(pts)

rast_dat <- rastReader('dem_1-3arc', p2proc)
env <- terra::extract(rast_dat, pts, ID = FALSE)

out <- bind_cols(
  tibble(
    point_id = as.character(pts$point_id),
    source   = as.character(pts$source),
    date     = as.character(pts$date),
    site     = as.character(pts$site),
    X        = xy[, 1],
    Y        = xy[, 2]
  ),
  as_tibble(env)
)

write_csv(out, out_path)
message(sprintf('wrote %d rows x %d cols to %s', nrow(out), ncol(out), out_path))
