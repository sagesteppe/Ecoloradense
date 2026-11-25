## Side table of per-hold-out-point AOA DI + threshold, joinable to
## CDA4Dummies/data/holdout_point_predictions.csv by (model, point_id).
##
## AOA reference set = training PRESENCES only (pseudo-absences excluded via
## suitability_functions.R::presenceTrainDI()). DI_thresh is the per-model AOA cutoff;
## DI > DI_thresh marks the hold-out point as extrapolation.
##
## Default scope: Results_spatialmapping_splittau_phase2, seeds 5101-5801. Override with
##   Rscript Second_groundtruth/export_holdout_aoa.R <tree> [seed_lo] [seed_hi]
## Output: CDA4Dummies/data/holdout_point_aoa.csv
##   columns: model, point_id, DI, DI_thresh, tree, design, resolution, iteration, seed

suppressPackageStartupMessages({
  library(dplyr)
  library(CAST)
})

p2proj <- Find(dir.exists, c('/media/steppe/hdd/EriogonumColoradenseTaxonomy',
                              '~/Documents/Ecoloradense'))
source(file.path(p2proj, 'scripts', 'suitability_functions.R'))  # presenceTrainDI()
`%||%` <- function(a, b) if(is.null(a)) b else a

args    <- commandArgs(trailingOnly = TRUE)
tree    <- if(length(args) >= 1) args[1] else 'Results_spatialmapping_splittau_phase2'
seed_lo <- if(length(args) >= 2) as.integer(args[2]) else 5101L
seed_hi <- if(length(args) >= 3) as.integer(args[3]) else 5801L

design <- if(grepl('LMPO', tree)) 'LMPO' else if(grepl('spatialmapping', tree)) 'spatial_mapping' else NA_character_
out_csv <- file.path(p2proj, 'CDA4Dummies', 'data', 'holdout_point_aoa.csv')
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)

parse_id <- function(model_id){
  list(resolution = sub('-Iteration.*$', '', model_id),
       iteration  = as.integer(sub('.*-Iteration([0-9]+)-PA.*', '\\1', model_id)),
       seed       = as.integer(sub('.*-Seed([0-9]+)$', '\\1', model_id)))
}

tree_dir   <- file.path(p2proj, tree)
caret_files <- list.files(file.path(tree_dir, 'modelsTune'), pattern = '\\.rds$',
                          full.names = TRUE)
caret_files <- grep('-(platt|trainDI)\\.rds$', caret_files, invert = TRUE, value = TRUE)
# filter to requested seed window
ids   <- sub('\\.rds$', '', basename(caret_files))
seeds <- as.integer(sub('.*-Seed([0-9]+)$', '\\1', ids))
keep  <- !is.na(seeds) & seeds >= seed_lo & seeds <= seed_hi
caret_files <- caret_files[keep]
message('=== ', tree, ' (seeds ', seed_lo, '-', seed_hi, '): ', length(caret_files), ' models ===')

first_write <- TRUE
total_rows  <- 0L; total_models <- 0L; failed <- 0L

for(i in seq_along(caret_files)){
  cf <- caret_files[i]
  model_id  <- sub('\\.rds$', '', basename(cf))
  test_path <- file.path(tree_dir, 'test_data', paste0(model_id, '.csv'))
  if(!file.exists(test_path)){ message('  no test_data: ', model_id); failed <- failed + 1L; next }

  te <- read.csv(test_path, stringsAsFactors = FALSE)
  if(names(te)[1] %in% c('X', '')) te <- te[, -1, drop = FALSE]

  m   <- readRDS(cf)
  tdi <- tryCatch(presenceTrainDI(m, LPD = FALSE), error = function(e) e)
  if(inherits(tdi, 'error')){
    message('  trainDI err: ', model_id, ': ', conditionMessage(tdi))
    failed <- failed + 1L; next
  }
  missing_vars <- setdiff(tdi$variables, names(te))
  if(length(missing_vars)){
    message('  missing vars (', length(missing_vars), '): ', model_id); failed <- failed + 1L; next
  }
  nd <- te[, tdi$variables, drop = FALSE]
  a <- tryCatch(CAST::aoa(nd, trainDI = tdi, verbose = FALSE), error = function(e) e)
  if(inherits(a, 'error')){
    message('  aoa err: ', model_id, ': ', conditionMessage(a)); failed <- failed + 1L; next
  }
  DI_thresh <- as.numeric(a$parameters$threshold %||% tdi$threshold)
  meta <- parse_id(model_id)
  rows <- tibble(model = model_id, point_id = seq_len(nrow(te)),
                 DI = as.numeric(a$DI), DI_thresh = DI_thresh,
                 tree = tree, design = design,
                 resolution = meta$resolution, iteration = meta$iteration,
                 seed = meta$seed)
  write.table(rows, out_csv, sep = ',', row.names = FALSE,
              col.names = first_write, append = !first_write, quote = TRUE)
  first_write <- FALSE
  total_rows   <- total_rows + nrow(rows)
  total_models <- total_models + 1L
  if(i %% 25 == 0 || i == length(caret_files)) message('  ', i, ' / ', length(caret_files))
}

message('\nwrote ', total_rows, ' rows across ', total_models, ' models (',
        failed, ' failed) -> ', out_csv)
