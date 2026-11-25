## Per-hold-out-point test predictions for the CDA (PR-curve) workflow.
##
## One row per (model x held-out test point) across the spatial_mapping and LMPO result
## trees (both iter1a_high_pa production and splittau_phase2 scratch). For each model, we
## load its saved test_data CSV and the ranger .rds, predict presence probability on the
## test rows, and emit:
##   Presence, prob, point_id, tree, design, resolution, iteration, seed, calibration, model
## When <tree>/modelsTune/<model>-platt.rds exists, we also emit a 'calibrated' twin row
## per point (same point_id/Presence, prob = platt$apply(raw)).
##
## Writes one combined CSV: CDA4Dummies/data/holdout_point_predictions.csv.
##
## Usage (wd = scripts/):
##   Rscript Second_groundtruth/export_holdout_predictions.R        # all 4 trees
##   Rscript Second_groundtruth/export_holdout_predictions.R <tree> ...

suppressPackageStartupMessages({
  library(ranger)
  library(dplyr)
})

p2proj <- Find(dir.exists, c('/media/steppe/hdd/EriogonumColoradenseTaxonomy',
                              '~/Documents/Ecoloradense'))
out_csv <- file.path(p2proj, 'CDA4Dummies', 'data', 'holdout_point_predictions.csv')
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)

default_trees <- c('Results_LMPO_iter1a_high_pa',
                   'Results_spatialmapping_iter1a_high_pa',
                   'Results_LMPO_splittau_phase2',
                   'Results_spatialmapping_splittau_phase2')
args  <- commandArgs(trailingOnly = TRUE)
trees <- if(length(args) >= 1) args else default_trees

design_of <- function(tree){
  if(grepl('LMPO', tree)) 'LMPO'
  else if(grepl('spatialmapping', tree)) 'spatial_mapping'
  else NA_character_
}

parse_id <- function(model_id){
  list(resolution = sub('-Iteration.*$', '', model_id),
       iteration  = as.integer(sub('.*-Iteration([0-9]+)-PA.*', '\\1', model_id)),
       seed       = as.integer(sub('.*-Seed([0-9]+)$', '\\1', model_id)))
}

n_threads <- max(1, parallel::detectCores() - 1)
first_write <- TRUE
total_rows <- 0L; total_models <- 0L

for(tree in trees){
  tree_dir <- file.path(p2proj, tree)
  if(!dir.exists(tree_dir)){ message('skip (missing tree): ', tree); next }
  design <- design_of(tree)
  models <- list.files(file.path(tree_dir, 'models'), pattern = '\\.rds$',
                       full.names = TRUE)
  message('\n=== ', tree, ' (', length(models), ' models) ===')

  for(i in seq_along(models)){
    f <- models[i]
    model_id  <- sub('\\.rds$', '', basename(f))
    test_path <- file.path(tree_dir, 'test_data', paste0(model_id, '.csv'))
    if(!file.exists(test_path)){
      message('  no test_data for ', model_id); next
    }
    te <- read.csv(test_path, stringsAsFactors = FALSE)
    if(names(te)[1] %in% c('X', '')) te <- te[, -1, drop = FALSE]
    if(!'Occurrence' %in% names(te)){ message('  no Occurrence col: ', model_id); next }

    rf <- readRDS(f)
    pr <- predict(rf, data = te, type = 'response', probability = TRUE,
                  num.threads = n_threads)$predictions
    prob_raw <- if(is.matrix(pr) && ncol(pr) >= 2) pr[, '1'] else as.numeric(pr)

    meta <- parse_id(model_id)
    base <- tibble(Presence = as.integer(as.character(te$Occurrence)),
                   point_id = seq_len(nrow(te)),
                   tree = tree, design = design,
                   resolution = meta$resolution, iteration = meta$iteration,
                   seed = meta$seed, model = model_id)
    rows_raw <- base |> mutate(prob = prob_raw, calibration = 'raw')

    platt_path <- file.path(tree_dir, 'modelsTune', paste0(model_id, '-platt.rds'))
    rows_cal <- NULL
    if(file.exists(platt_path)){
      cal <- tryCatch(readRDS(platt_path), error = function(e) NULL)
      if(!is.null(cal) && is.function(cal$apply))
        rows_cal <- base |> mutate(prob = cal$apply(prob_raw),
                                   calibration = 'calibrated')
    }

    out_cols <- c('Presence', 'prob', 'point_id', 'tree', 'design', 'resolution',
                  'iteration', 'seed', 'calibration', 'model')
    rows <- bind_rows(rows_raw, rows_cal)[, out_cols]

    write.table(rows, out_csv, sep = ',', row.names = FALSE,
                col.names = first_write, append = !first_write, quote = TRUE)
    first_write <- FALSE
    total_rows   <- total_rows + nrow(rows)
    total_models <- total_models + 1L
    if(i %% 50 == 0 || i == length(models)) message('  ', i, ' / ', length(models))
  }
}

message('\nwrote ', total_rows, ' rows across ', total_models, ' models -> ', out_csv)
