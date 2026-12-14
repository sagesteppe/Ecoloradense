## One-shot re-run of just the fits the per-domain aggregator needs (the
## existing tables have no per-plot preds bundle; densityModeller() was taught
## to emit one on 2026-12-14). Runs sequentially so a brms blow-up on one fit
## doesn't torpedo the rest.
##
## Fits (6):
##   Iter1a-classic-13arc              -> results/count_models_iter1a/
##   Iter1a-baseline-Seed1021          -> results/count_models_iter1a/
##   1-3arc-abundB-lowelev             -> results/count_models/
##   1-3arc-abundB-highelev            -> results/count_models/
##   1-3arc-abundB-iter1a-lowelev      -> results/count_models_iter1a/
##   1-3arc-abundB-iter1a-highelev     -> results/count_models_iter1a/
##
## Usage (wd = scripts/):  Rscript First_modelling/density_iter1a_perplot_rerun.R

suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(terra); library(brms); library(Metrics)
  library(parsnip); library(workflows); library(xgboost); library(bonsai); library(lightgbm)
  library(caret); library(future); library(CAST); library(gstat); library(twinning)
  library(tibble)
})
setwd('/media/steppe/hdd/EriogonumColoradenseTaxonomy/scripts')
options(future.globals.maxSize = 8 * 1024^3)
source('functions.R')
source('Census_uncertainty/density_bayes.R')
source('Census_uncertainty/density_conformal.R')

run_pooled <- function(x, sm_dir, bn, fp){
  message('\n=== POOLED ', bn, '  ', format(Sys.time()), ' ===')
  tryCatch(
    wrapper(x, return_early = FALSE, sm_dir = sm_dir, fp = fp, bn = bn),
    error = function(e) message('  FAILED: ', conditionMessage(e))
  )
  gc(verbose = FALSE)
}

run_phaseB <- function(pr_file, sm_dir, out_fp, bn_low, bn_high){
  message('\n=== PHASE-B assemble df with ', basename(sm_dir), '/', pr_file, ' ===')
  df <- wrapper(pr_file, return_early = TRUE, sm_dir = sm_dir)
  coords <- sf::st_coordinates(df)
  df$Longitude <- coords[, 1]; df$Latitude <- coords[, 2]
  low_df  <- df[df$Lctn_bb %in% c('CD'), ]
  high_df <- df[!df$Lctn_bb %in% c('CD'), ]

  for(sub in c('models','modelsTune','tables','test_data')){
    dir.create(file.path(out_fp, sub), showWarnings = FALSE, recursive = TRUE)
  }
  message('== Fitting LOW  (bn=', bn_low,  ') n=', nrow(low_df))
  tryCatch(densityModeller(low_df,  bn = bn_low,  fp = out_fp),
           error = function(e) message('  FAILED (LOW): ', conditionMessage(e)))
  message('== Fitting HIGH (bn=', bn_high, ') n=', nrow(high_df))
  tryCatch(densityModeller(high_df, bn = bn_high, fp = out_fp),
           error = function(e) message('  FAILED (HIGH): ', conditionMessage(e)))
  gc(verbose = FALSE)
}

# 1. Pooled Platt winner (classic-13arc).
run_pooled(
  x      = '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  sm_dir = file.path(PROJ_ROOT, 'Results_random_iter1a_high_pa', 'suitability_maps'),
  bn     = 'Iter1a-classic-13arc',
  fp     = file.path(PROJ_ROOT, 'results', 'count_models_iter1a')
)

# 2. Pooled raw-PR baseline (same resolution as classic-13arc).
run_pooled(
  x      = '1-3arc-Iteration1-PA1:1DO:0-Seed1021-Pr.tif',
  sm_dir = file.path(PROJ_ROOT, 'results', 'suitability_maps'),
  bn     = 'Iter1a-baseline-Seed1021',
  fp     = file.path(PROJ_ROOT, 'results', 'count_models_iter1a')
)

# 3. Phase B raw-PR (overwrites existing).
run_phaseB(
  pr_file = '1-3arc-Iteration1-PA1:1DO:0-Seed1021-Pr.tif',
  sm_dir  = file.path(PROJ_ROOT, 'results', 'suitability_maps'),
  out_fp  = file.path(PROJ_ROOT, 'results', 'count_models'),
  bn_low  = '1-3arc-abundB-lowelev',
  bn_high = '1-3arc-abundB-highelev'
)

# 4. Phase B Platt (overwrites existing).
run_phaseB(
  pr_file = '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  sm_dir  = file.path(PROJ_ROOT, 'Results_random_iter1a_high_pa', 'suitability_maps'),
  out_fp  = file.path(PROJ_ROOT, 'results', 'count_models_iter1a'),
  bn_low  = '1-3arc-abundB-iter1a-lowelev',
  bn_high = '1-3arc-abundB-iter1a-highelev'
)

message('\n=== done ', format(Sys.time()), ' ===')
