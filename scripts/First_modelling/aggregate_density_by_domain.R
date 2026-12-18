## Domain-stratified evaluation of density-model test folds.
##
## For every named fit, loads its per-plot preds bundle (<bn>-preds-perplot.rds
## written by densityModeller() since 2026-12-14) and tags each test plot with
##   'Interpolation' (inside the fit's AOA) or 'Extrapolation' (outside), then
## emits MAE (plus n, mean_obs, mean_pred, bias) per (bn x model x domain).
##
## Density models score plots by predicted density given the plot is in the
## SDM's habitat domain; the 270 m presumed-occupied vs presumed-occupiable
## cut belongs to the SDM side (aggregate_2026gt_metrics.R) and is dropped
## here. Across fits the Extrap n is typically tiny -- that is the headline,
## not a denominator to compare between fits.
##
## AOA: the fit's own `<pr_basename>-AOA-test.tif` extracted at each test plot
## (1 = Interp, 0 = Extrap). No CAST re-run -- the fit already wrote the raster.
##
## Usage (wd = scripts/): Rscript First_modelling/aggregate_density_by_domain.R
##   writes results/count_models_iter1a/tables/density_by_domain.csv
## Edit the `fits` list below to add / remove fits.

suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(terra)
})
source('functions.R')

## (bn, tables_dir, pr_tree_or_NA_for_baseline, pr_file) -- the preds bundle is at
## <tables_dir>/<bn>-preds-perplot.rds; the AOA tif sits next to the PR tif in the
## SDM tree.
fits <- tibble::tribble(
  ~bn,                                    ~tables_dir,                                 ~tree,                                     ~pr_file,
  ## pooled, Platt
  'Iter1a-classic-13arc',                 'results/count_models_iter1a',               'Results_random_iter1a_high_pa',           '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  ## pooled, raw-PR baseline
  'Iter1a-baseline-Seed1021',             'results/count_models_iter1a',               NA_character_,                             '1-3arc-Iteration1-PA1:1DO:0-Seed1021-Pr.tif',
  ## phase B, raw-PR
  '1-3arc-abundB-lowelev',                'results/count_models',                      NA_character_,                             '1-3arc-Iteration1-PA1:1DO:0-Seed1021-Pr.tif',
  '1-3arc-abundB-highelev',               'results/count_models',                      NA_character_,                             '1-3arc-Iteration1-PA1:1DO:0-Seed1021-Pr.tif',
  ## phase B, Platt
  '1-3arc-abundB-iter1a-lowelev',         'results/count_models_iter1a',               'Results_random_iter1a_high_pa',           '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  '1-3arc-abundB-iter1a-highelev',        'results/count_models_iter1a',               'Results_random_iter1a_high_pa',           '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  ## raw rf_model Pr (same seed, same rf model, Platt NOT applied) - isolates
  ## whether the Platt gain comes from the calibration itself vs the underlying
  ## model + PA ratio + seed combination.
  'Iter1a-classic-13arc-rawPr',           'results/count_models_iter1a',               'Results_random_iter1a_high_pa_rawPr',     '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  '1-3arc-abundB-iter1a-rawPr-lowelev',   'results/count_models_iter1a',               'Results_random_iter1a_high_pa_rawPr',     '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  '1-3arc-abundB-iter1a-rawPr-highelev',  'results/count_models_iter1a',               'Results_random_iter1a_high_pa_rawPr',     '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif'
)

## AOA tif sibling of a PR tif - `-AOA-test.tif` for iter_1a fits, `-AOA.tif` for
## the original pipeline. Try both.
locate_aoa <- function(sm_dir, pr_file){
  stem <- sub('-Pr\\.tif$', '', pr_file)
  for(suffix in c('-AOA-test.tif', '-AOA.tif')){
    f <- file.path(sm_dir, paste0(stem, suffix))
    if(file.exists(f)) return(f)
  }
  stop('No AOA tif alongside ', pr_file, ' in ', sm_dir)
}

tag_domain <- function(test_df, aoa_path){
  ## wrapper() adds Longitude/Latitude as st_coordinates() of an sf already in
  ## 32613 (count gpkg CRS), so these are eastings/northings in meters -
  ## NOT WGS84 - and every AOA raster in this repo is also 32613.
  test_sf <- if(inherits(test_df, 'sf')) sf::st_transform(test_df, 32613)
             else sf::st_as_sf(as.data.frame(test_df),
                               coords = c('Longitude','Latitude'), crs = 32613)

  r <- terra::rast(aoa_path)
  pts <- test_sf |> sf::st_transform(terra::crs(r))
  aoa_v <- terra::extract(r, terra::vect(pts))[, 2]
  aoa_v[is.na(aoa_v)] <- 0

  ifelse(aoa_v == 1, 'Interpolation', 'Extrapolation')
}

one_fit <- function(row){
  bundle_path <- file.path(PROJ_ROOT, row$tables_dir, 'tables',
                           paste0(row$bn, '-preds-perplot.rds'))
  if(!file.exists(bundle_path)){
    warning('Missing bundle for ', row$bn, ' -- ', bundle_path, ' -- skip.')
    return(NULL)
  }
  b <- readRDS(bundle_path)

  sm_dir <- if(is.na(row$tree)) file.path(PROJ_ROOT, 'results', 'suitability_maps')
            else                file.path(PROJ_ROOT, row$tree, 'suitability_maps')
  aoa_path <- locate_aoa(sm_dir, row$pr_file)

  domain <- tag_domain(b$test, aoa_path)
  message(sprintf('  %-34s  AOA %s  n=%d  (Interp %d, Extrap %d)',
                  row$bn, basename(aoa_path), length(domain),
                  sum(domain == 'Interpolation'),
                  sum(domain == 'Extrapolation')))

  ## stack: one row per (model x test plot). sf-class mods need st_drop_geometry
  ## so $Observed/$Predicted stay numeric and the tibble() call doesn't choke.
  ml_rows <- purrr::imap_dfr(b$mods, function(d, nm){
    if(inherits(d, 'sf')) d <- sf::st_drop_geometry(d)
    tibble::tibble(Model = nm, Observed = as.numeric(d$Observed),
                   Predicted = as.numeric(unlist(d$Predicted)), domain = domain)
  })
  ## brms_promote_and_refit() doesn't currently return Predictions, so the
  ## stored brms predictions are NULL. Skip the brms row when it's missing;
  ## the ML/null rungs below still carry the per-domain story.
  brms_rows <- if(is.null(b$brms_promoted$predictions)){
    tibble::tibble(Model = character(), Observed = numeric(),
                   Predicted = numeric(), domain = character())
  } else {
    tibble::tibble(
      Model = paste0('brms ', b$brms_promoted$family),
      Observed = b$brms_promoted$predictions$Observed,
      Predicted = as.numeric(unlist(b$brms_promoted$predictions$Predicted)),
      domain = domain
    )
  }
  preds_long <- dplyr::bind_rows(ml_rows, brms_rows)

  preds_long |>
    dplyr::mutate(bn = row$bn, .before = 1) |>
    dplyr::group_by(bn, Model, domain) |>
    dplyr::summarise(
      n         = dplyr::n(),
      mean_obs  = mean(Observed),
      mean_pred = mean(Predicted),
      bias      = mean(Predicted - Observed),
      MAE       = mean(abs(Predicted - Observed)),
      RMSE      = sqrt(mean((Predicted - Observed)^2)),
      .groups   = 'drop'
    )
}

results <- purrr::map_dfr(seq_len(nrow(fits)), ~ one_fit(fits[.x, ]))

out_csv <- file.path(PROJ_ROOT, 'results', 'count_models_iter1a', 'tables',
                     'density_by_domain.csv')
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(results, out_csv, row.names = FALSE)
message('\nWrote ', out_csv, '  (', nrow(results), ' rows)')
