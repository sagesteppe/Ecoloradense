## Thin driver: predict Pr / AOA / SE surfaces for already-fitted models by rds path.
##
## Usage (wd = scripts/):
##   Rscript First_modelling/predict_requested_surfaces.R <path1.rds> [<path2.rds> ...]
##
## Each arg is a models/ OR modelsTune/ rds path (either works). Resolution/iteration/
## seed etc. are parsed from the filename; tree_dir is derived from the path. Calls
## predict_surfaces() (suitability_functions.R) so settings match modeller() exactly.

suppressPackageStartupMessages({
  library(terra)
  library(ranger)
  library(CAST)
})
source('functions.R')

args <- commandArgs(trailingOnly = TRUE)
if(!length(args)) stop('No rds paths given.')

p2proc <- file.path(PROJ_ROOT, 'data', 'spatial', 'processed')

for(path in args){
  parts  <- strsplit(path, '/', fixed = TRUE)[[1]]
  i_sub  <- which(parts %in% c('models', 'modelsTune', 'tables'))
  if(!length(i_sub)) stop('Path has no models/modelsTune/tables segment: ', path)
  tree_dir <- paste(parts[seq_len(i_sub[1] - 1)], collapse = '/')
  fname    <- sub('\\.(rds|csv)$', '', basename(path))

  meta <- fname_parse(fname)
  resolution <- meta$resolution
  iteration  <- meta$iteration

  message('\n=== ', tree_dir, ' / ', fname, ' ', format(Sys.time()), ' ===')

  rf_path    <- file.path(tree_dir, 'models',     paste0(fname, '.rds'))
  caret_path <- file.path(tree_dir, 'modelsTune', paste0(fname, '.rds'))
  platt_path <- file.path(tree_dir, 'modelsTune', paste0(fname, '-platt.rds'))
  if(!file.exists(rf_path))    { message('  SKIP: missing ', rf_path);    next }
  if(!file.exists(caret_path)) { message('  SKIP: missing ', caret_path); next }

  rf_model    <- readRDS(rf_path)
  model       <- readRDS(caret_path)
  platt       <- if(file.exists(platt_path)) readRDS(platt_path) else NULL
  platt_apply <- if(is.null(platt)) function(p) p else platt$apply
  rast_dat    <- rastReader(paste0('dem_', resolution), p2proc)

  tryCatch(
    predict_surfaces(fname, resolution, iteration, rf_model, model, platt_apply,
                     rast_dat, tree_dir, se_prediction = TRUE,
                     aoa_reference = 'test', p2proc = p2proc),
    error = function(e) message('  FAILED: ', conditionMessage(e)))

  rm(rf_model, model, platt, rast_dat); gc(verbose = FALSE)
}

message('\n=== done ', format(Sys.time()), ' ===')
