## Build the RAW (pre-Platt) Pr surface for the classic-13arc density target
## (Seed5003, 1-3arc, PA1:18), so density_iter1a can score density models on
## the un-corrected probability for the same rf_model and isolate the gain
## attributable to Platt itself.
##
## The sibling tree Results_random_iter1a_high_pa_rawPr/suitability_maps/ ends
## up with:
##   <fname>-Pr.tif         - rf_model probability, platt_apply = identity
##   <fname>-AOA-test.tif   - symlink to the original (AOA is Platt-independent)
##
## Usage (wd = scripts/):  Rscript First_modelling/build_raw_pr_Seed5003.R

suppressPackageStartupMessages({
  library(terra); library(ranger); library(CAST)
})
setwd('/media/steppe/hdd/EriogonumColoradenseTaxonomy/scripts')
source('functions.R')

fname    <- '1-3arc-Iteration1-PA1:18DO:0-Seed5003'
src_tree <- file.path(PROJ_ROOT, 'Results_random_iter1a_high_pa')
dst_tree <- file.path(PROJ_ROOT, 'Results_random_iter1a_high_pa_rawPr')
dir.create(file.path(dst_tree, 'suitability_maps'), showWarnings = FALSE, recursive = TRUE)

meta       <- fname_parse(fname)
resolution <- meta$resolution
iteration  <- meta$iteration

rf_model <- readRDS(file.path(src_tree, 'models',     paste0(fname, '.rds')))
model    <- readRDS(file.path(src_tree, 'modelsTune', paste0(fname, '.rds')))

## identity map -> raw rf probability written to <dst_tree>/suitability_maps/<fname>-Pr.tif
platt_apply <- function(p) p

## AOA is a function of the training feature space and the predictor stack, not of
## Platt. Symlink the existing AOA tifs BEFORE calling predict_surfaces so its AOA
## block self-skips (guard is on -AOA-test-surfaces.tif), and density_iter1a's
## locate_aoa() finds one next to the new -Pr.tif.
for(suffix in c('-AOA-test.tif', '-AOA-test-surfaces.tif')){
  src <- file.path(src_tree, 'suitability_maps', paste0(fname, suffix))
  dst <- file.path(dst_tree, 'suitability_maps', paste0(fname, suffix))
  if(file.exists(src) && !file.exists(dst))
    file.symlink(src, dst)
}

rast_dat <- rastReader(paste0('dem_', resolution),
                       file.path(PROJ_ROOT, 'data', 'spatial', 'processed'))

message('=== raw-Pr predict ', fname, ' ', format(Sys.time()), ' ===')
predict_surfaces(fname, resolution, iteration, rf_model, model, platt_apply,
                 rast_dat, dst_tree, se_prediction = FALSE,
                 aoa_reference = 'test',
                 p2proc = file.path(PROJ_ROOT, 'data', 'spatial', 'processed'))

message('\n=== done ', format(Sys.time()), ' ===  outputs in ', dst_tree)
