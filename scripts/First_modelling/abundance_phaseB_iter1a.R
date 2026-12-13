## Phase B (iter_1a Platt variant) of abundance modelling: refit the full
## Phase A model stack separately for high-elevation and low-elevation
## training populations, using the Platt-corrected PR surface instead of
## the original raw Phase A PR.
##
## Rationale: in density_iter1a the best 1-3arc Platt target (classic-13arc,
## XGB Tweedie MAE 6.10) beat every raw-PR 1-3arc baseline. This script
## tests whether that gain survives the per-phase split.
##
## Only the input PR and the bn/output root differ from abundance_phaseB_run.R.
## LOW/HIGH assignment is identical (Cochetopa Dome = Low; everything else = High).
##
## OUTPUT NAMING:
##   Phase B iter_1a high-elev: bn = '1-3arc-abundB-iter1a-highelev'
##   Phase B iter_1a low-elev:  bn = '1-3arc-abundB-iter1a-lowelev'
##   Outputs land under results/count_models_iter1a/ to keep them next to
##   the pooled iter_1a fits for comparison.
##
## Run (from scripts/):
##   Rscript First_modelling/abundance_phaseB_iter1a.R

suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(terra); library(brms); library(Metrics)
  library(parsnip); library(workflows); library(xgboost); library(bonsai); library(lightgbm)
  library(caret); library(future); library(CAST); library(gstat); library(twinning)
})

setwd('/media/steppe/hdd/EriogonumColoradenseTaxonomy/scripts')
options(future.globals.maxSize = 8 * 1024^3)
source('functions.R')
source('Census_uncertainty/density_bayes.R')
source('Census_uncertainty/density_conformal.R')

## Shared with abundance_phaseB_run.R - keep them identical so phase assignment
## stays comparable across raw-PR and Platt-PR runs.
LOW_ELEV_POPS <- c('CD')

## Platt-corrected PR surface (classic-13arc from density_iter1a).
platt_pr     <- '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif'
platt_sm_dir <- file.path(PROJ_ROOT, 'Results_random_iter1a_high_pa', 'suitability_maps')

fp <- file.path(PROJ_ROOT, 'results', 'count_models_iter1a')
for(sub in c('models','modelsTune','tables','test_data')){
  dir.create(file.path(fp, sub), showWarnings = FALSE, recursive = TRUE)
}

## 1. Assemble plot-level df using the Platt PR as Pr.SuitHab -----------------

df <- wrapper(platt_pr, return_early = TRUE, sm_dir = platt_sm_dir)
coords <- sf::st_coordinates(df)
df$Longitude <- coords[, 1]
df$Latitude  <- coords[, 2]

undeclared_low <- setdiff(LOW_ELEV_POPS, unique(df$Lctn_bb))
if(length(undeclared_low) > 0){
  stop('LOW_ELEV_POPS references population(s) not in training data: ',
       paste(undeclared_low, collapse = ', '))
}

low_df  <- df[df$Lctn_bb %in% LOW_ELEV_POPS, ]
high_df <- df[!df$Lctn_bb %in% LOW_ELEV_POPS, ]

message(sprintf('Phase B iter_1a split: LOW %d plots (%s); HIGH %d plots (%d populations: %s).',
                nrow(low_df),  paste(LOW_ELEV_POPS, collapse = ', '),
                nrow(high_df), dplyr::n_distinct(high_df$Lctn_bb),
                paste(sort(unique(high_df$Lctn_bb)), collapse = ', ')))

for(nm in c('Low','High')){
  d <- if(nm == 'Low') low_df else high_df
  message(sprintf('  %s set: n=%d, mean=%.2f, median=%.1f, max=%d, zeros=%d (%.0f%%).',
                  nm, nrow(d), mean(d$Prsnc_All), stats::median(d$Prsnc_All),
                  max(d$Prsnc_All), sum(d$Prsnc_All == 0),
                  100 * mean(d$Prsnc_All == 0)))
}

## 2. Fit both phase stacks ---------------------------------------------------

bn_low  <- '1-3arc-abundB-iter1a-lowelev'
bn_high <- '1-3arc-abundB-iter1a-highelev'

message('\n== Fitting Phase B iter_1a LOW-elev stack (bn=', bn_low, ') ==')
low_result  <- densityModeller(low_df,  bn = bn_low,  fp = fp)

message('\n== Fitting Phase B iter_1a HIGH-elev stack (bn=', bn_high, ') ==')
high_result <- densityModeller(high_df, bn = bn_high, fp = fp)

message('\nPhase B iter_1a fits complete.')
message('  LOW  outputs: ', fp, '/models/', bn_low,  '-*.rds')
message('  HIGH outputs: ', fp, '/models/', bn_high, '-*.rds')
