## Density modelling using the UN-corrected (pre-Platt) Pr surface for the
## classic-13arc seed (Seed5003, 1-3arc, PA1:18). Isolates whether the Platt
## gains reported in Section 3.6.4 of the manuscript come from the calibration
## itself, or from choosing this particular rf_model / PA ratio / seed.
##
## Prereq: scripts/First_modelling/build_raw_pr_Seed5003.R has written
##   Results_random_iter1a_high_pa_rawPr/suitability_maps/
##     1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif         (raw rf probability)
##     1-3arc-Iteration1-PA1:18DO:0-Seed5003-AOA-test.tif   (symlink to Platt tree)
##
## Outputs (next to the Platt + raw-PR-baseline fits for easy diffing):
##   results/count_models_iter1a/
##     Iter1a-classic-13arc-rawPr               (pooled)
##     1-3arc-abundB-iter1a-rawPr-lowelev       (phase B, CD)
##     1-3arc-abundB-iter1a-rawPr-highelev      (phase B, other pops)
##
## Usage (wd = scripts/):  Rscript First_modelling/density_iter1a_rawPr.R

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

pr_file  <- '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif'
sm_dir   <- file.path(PROJ_ROOT, 'Results_random_iter1a_high_pa_rawPr', 'suitability_maps')
fp_out   <- file.path(PROJ_ROOT, 'results', 'count_models_iter1a')
for(sub in c('models','modelsTune','tables','test_data'))
  dir.create(file.path(fp_out, sub), showWarnings = FALSE, recursive = TRUE)

if(!file.exists(file.path(sm_dir, pr_file)))
  stop('Missing raw Pr tif: ', file.path(sm_dir, pr_file),
       ' - run build_raw_pr_Seed5003.R first.')

## 1. Pooled rawPr fit ---------------------------------------------------------
bn_pooled <- 'Iter1a-classic-13arc-rawPr'
message('\n=== POOLED ', bn_pooled, '  ', format(Sys.time()), ' ===')
tryCatch(
  wrapper(pr_file, return_early = FALSE, sm_dir = sm_dir, fp = fp_out, bn = bn_pooled),
  error = function(e) message('  FAILED (pooled): ', conditionMessage(e))
)
gc(verbose = FALSE)

## 2. Phase B rawPr ------------------------------------------------------------
LOW_ELEV_POPS <- c('CD')
bn_low  <- '1-3arc-abundB-iter1a-rawPr-lowelev'
bn_high <- '1-3arc-abundB-iter1a-rawPr-highelev'

message('\n=== PHASE-B assemble df with raw Pr ', format(Sys.time()), ' ===')
df <- wrapper(pr_file, return_early = TRUE, sm_dir = sm_dir)
coords <- sf::st_coordinates(df)
df$Longitude <- coords[, 1]; df$Latitude <- coords[, 2]
low_df  <- df[df$Lctn_bb %in% LOW_ELEV_POPS, ]
high_df <- df[!df$Lctn_bb %in% LOW_ELEV_POPS, ]

message('== Fitting LOW  (bn=', bn_low,  ') n=', nrow(low_df))
tryCatch(densityModeller(low_df,  bn = bn_low,  fp = fp_out),
         error = function(e) message('  FAILED (LOW): ', conditionMessage(e)))

message('== Fitting HIGH (bn=', bn_high, ') n=', nrow(high_df))
tryCatch(densityModeller(high_df, bn = bn_high, fp = fp_out),
         error = function(e) message('  FAILED (HIGH): ', conditionMessage(e)))

message('\n=== done ', format(Sys.time()), ' ===  outputs under ', fp_out)
