## iter_1a density modelling: fit densityModeller() against each Platt-corrected
## phase-2 -Pr.tif that already exists on disk (no seed sweeps), plus the two
## original iter1 raw-PR baselines - so Platt vs raw-PR can be read off the
## per-model metric tables side by side. All outputs land in
## results/count_models_iter1a/ with seed-qualified bns.
##
## Platt targets (the five the manuscript cares about):
##   classic/random  1-3arc  PA1:18  Seed5003
##   classic/random  1arc    PA1:4   Seed5006
##   classic/random  3arc    PA1:18  Seed5001
##   spatialmapping  1arc    PA1:25  Seed5401
##   LMPO            1arc    PA1:45  Seed6201
##
## Baseline raw-PR:
##   results/suitability_maps/  1-3arc Iteration1 PA1:1  Seed1021, Seed1061
##
## Usage (wd = scripts/):
##   Rscript First_modelling/density_iter1a.R                 # everything listed above
##   Rscript First_modelling/density_iter1a.R platt           # Platt side only
##   Rscript First_modelling/density_iter1a.R baseline        # baseline only
##   Rscript First_modelling/density_iter1a.R <tag>           # one row by tag (first col)

## Package set mirrors First_modelling/abundance_phaseB_run.R - densityModeller()
## relies on these being attached (it uses bare caret::predictors(), etc.).
suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(terra); library(brms); library(Metrics)
  library(parsnip); library(workflows); library(xgboost); library(bonsai); library(lightgbm)
  library(caret); library(future); library(CAST); library(gstat); library(twinning)
  library(tibble)
})
options(future.globals.maxSize = 8 * 1024^3)
source('functions.R')
source('Census_uncertainty/density_bayes.R')
source('Census_uncertainty/density_conformal.R')

args <- commandArgs(trailingOnly = TRUE)
mode <- if(length(args) >= 1) args[1] else 'all'

fp_out <- file.path(PROJ_ROOT, 'results', 'count_models_iter1a')

## tag, side, tree (NA = results/suitability_maps for baseline), filename
## bn is derived from tag.
targets <- tibble::tribble(
  ~tag,                 ~side,     ~tree,                                     ~file,
  'classic-13arc',      'platt',   'Results_random_iter1a_high_pa',           '1-3arc-Iteration1-PA1:18DO:0-Seed5003-Pr.tif',
  'classic-1arc',       'platt',   'Results_random_iter1a_high_pa',           '1arc-Iteration1-PA1:4DO:0-Seed5006-Pr.tif',
  'classic-3arc',       'platt',   'Results_random_iter1a_high_pa',           '3arc-Iteration1-PA1:18DO:0-Seed5001-Pr.tif',
  'spatialmap-1arc',    'platt',   'Results_spatialmapping_splittau_phase2',  '1arc-Iteration1-PA1:25DO:0-Seed5401-Pr.tif',
  'lmpo-1arc',          'platt',   'Results_LMPO_splittau_phase2',            '1arc-Iteration1-PA1:45DO:0-Seed6201-Pr.tif',
  'baseline-Seed1021',  'baseline', NA_character_,                            '1-3arc-Iteration1-PA1:1DO:0-Seed1021-Pr.tif',
  'baseline-Seed1061',  'baseline', NA_character_,                            '1-3arc-Iteration1-PA1:1DO:0-Seed1061-Pr.tif'
)

sel <- if(mode == 'all'){ targets
} else if(mode %in% c('platt','baseline')){ targets[targets$side == mode, ]
} else { targets[targets$tag == mode, ] }
if(!nrow(sel)) stop('No targets matched mode: ', mode)

run_one <- function(row){
  sm_dir <- if(is.na(row$tree)) file.path(PROJ_ROOT, 'results', 'suitability_maps')
            else                file.path(PROJ_ROOT, row$tree)
  if(!is.na(row$tree)) sm_dir <- file.path(sm_dir, 'suitability_maps')
  pr_path <- file.path(sm_dir, row$file)
  if(!file.exists(pr_path)){
    message('  SKIP ', row$tag, ': missing ', pr_path); return(invisible(NULL))
  }
  bn <- paste0('Iter1a-', row$tag)
  message('\n=== ', row$tag, '  (', row$side, ')  ', format(Sys.time()), ' ===')
  message('  PR : ', pr_path)
  message('  bn : ', bn)
  tryCatch(
    wrapper(row$file, return_early = FALSE, sm_dir = sm_dir, fp = fp_out, bn = bn),
    error = function(e) message('  FAILED: ', conditionMessage(e))
  )
  gc(verbose = FALSE)
}

for(i in seq_len(nrow(sel))) run_one(sel[i, ])

message('\n=== done ', format(Sys.time()), ' ===  outputs under ', fp_out)
