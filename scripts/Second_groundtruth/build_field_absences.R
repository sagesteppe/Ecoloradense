## Combined 2024 + 2026 field-truth absences at 3 arc-second grain.
##
## 2024 field absences live inside data/Data4modelling/3m-presence-iter1.gpkg (jittered
## onto the 3 arc-second grid; filter Presenc == 0 to isolate them from the pre-2024
## herbarium/iNat presences). 2026 field absences are stored separately in
## data/GroundTruthing/2026_groundtruth_points.gpkg (never folded into the modelling
## input because the splittau models are 2024-trained and 2026 is held-out groundtruth).
##
## This script concatenates the two, maps them onto a shared minimal schema (date, site,
## counts, plot), and writes a single geopackage reprojected to the 3m file's CRS.
##
## Usage (wd = scripts/):
##   Rscript Second_groundtruth/build_field_absences.R
##
## Output: data/Data4modelling/field_absences_2024-2026.gpkg  (layer: field_absences)

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})

p2proj <- Find(dir.exists, c('/media/steppe/hdd/EriogonumColoradenseTaxonomy',
                             '~/Documents/Ecoloradense'))
pres_3m <- file.path(p2proj, 'data', 'Data4modelling', '3m-presence-iter1.gpkg')
gt_2026 <- file.path(p2proj, 'data', 'GroundTruthing', '2026_groundtruth_points.gpkg')
out_path <- file.path(p2proj, 'data', 'Data4modelling', 'field_absences_2024-2026.gpkg')

a24 <- st_read(pres_3m, quiet = TRUE) |>
  filter(Presenc == 0) |>
  transmute(source        = '2024_field',
            date          = Date,
            site          = Site,
            location_abbr = Lctn_bb,
            location_full = Lctn_fl,
            plants_m      = Prsnc_M,
            plants_j      = Prsnc_J,
            plants_s      = Prsnc_S,
            plot          = NA_character_,
            notes         = Type)

a26 <- st_read(gt_2026, quiet = TRUE) |>
  filter(Presence == 0) |>
  st_transform(st_crs(a24)) |>
  transmute(source        = '2026_field',
            date          = as.character(Date),
            site          = as.character(Site),
            location_abbr = NA_character_,
            location_full = NA_character_,
            plants_m      = Plants_m,
            plants_j      = Plants_j,
            plants_s      = Plants_s,
            plot          = as.character(Plot),
            notes         = type_if_retroactive)

out <- bind_rows(a24, a26)
message(sprintf('rows: %d (2024 field = %d, 2026 field = %d)',
                nrow(out), sum(out$source == '2024_field'), sum(out$source == '2026_field')))

st_write(out, out_path, layer = 'field_absences', delete_dsn = TRUE, quiet = TRUE)
message('wrote ', out_path)
message('CRS: ', st_crs(out)$input)
