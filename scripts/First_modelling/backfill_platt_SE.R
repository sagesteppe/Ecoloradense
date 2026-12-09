## Backfill Platt-corrected SE surfaces.
##
## modeller() writes a Platt-corrected mean (<fname>-Pr.tif) but leaves the SE raster
## (<fname>-SE.tif) on the raw ranger probability scale. For WKDE/WMAH schemes the
## downstream means and SEs live on different scales, which under- or over-states
## uncertainty wherever Platt is non-identity (slope != 1 or intercept != 0).
##
## Delta method on Platt s(p) = plogis(a + b * qlogis(p)):
##   ds/dp = b * s(1-s) / (p(1-p))
##   SE(s) ~= |ds/dp| * SE(p)
##
## We recover the raw p from the Platt-corrected mean (exact inverse) rather than
## requiring the raw mean to be kept on disk: p = plogis((qlogis(s) - a) / b).
## Clamping matches plattCalibrate() (eps = 1e-6).
##
## Usage (wd = scripts/ or project root):
##   Rscript First_modelling/backfill_platt_SE.R                      # every Results_* tree
##   Rscript First_modelling/backfill_platt_SE.R <tree> [<tree> ...]  # specific trees
##
## For each <fname>-SE.tif in a tree's suitability_maps/, writes <fname>-SEplatt.tif
## alongside it when the matching -platt.rds exists. Models without Platt (W0, no
## .rds) are skipped - their SE is already on the final scale. Existing -SEplatt.tif
## outputs are kept (idempotent resume).

suppressPackageStartupMessages({
  library(terra)
})

p2proj <- Find(dir.exists, c('/media/steppe/hdd/EriogonumColoradenseTaxonomy',
                             '~/Documents/Ecoloradense'))

args  <- commandArgs(trailingOnly = TRUE)
trees <- if(length(args) >= 1) args else {
  dirs <- list.dirs(p2proj, recursive = FALSE, full.names = FALSE)
  grep('^Results_', dirs, value = TRUE)
}

eps <- 1e-6
clamp <- function(x) pmin(pmax(x, eps), 1 - eps)

## Delta-method rescaler. Takes the Platt-corrected mean raster s, raw-scale SE raster
## se_raw, and the two Platt coefficients; returns a SpatRaster of SE(s).
platt_SE <- function(s_rast, se_rast, a, b){
  lapp(c(s_rast, se_rast), fun = function(s, se){
    s  <- pmin(pmax(s, eps), 1 - eps)
    p  <- 1 / (1 + exp(-((log(s / (1 - s)) - a) / b)))
    p  <- pmin(pmax(p, eps), 1 - eps)
    abs(b) * s * (1 - s) / (p * (1 - p)) * se
  })
}

n_ok <- 0; n_skip_noplatt <- 0; n_skip_done <- 0; n_err <- 0

for(tree in trees){
  smap <- file.path(p2proj, tree, 'suitability_maps')
  mt   <- file.path(p2proj, tree, 'modelsTune')
  if(!dir.exists(smap)){
    message('skip (no suitability_maps/): ', tree); next
  }
  se_tifs <- list.files(smap, pattern = '-SE\\.tif$', full.names = TRUE)
  if(length(se_tifs) == 0){
    message('skip (no -SE.tif): ', tree); next
  }
  message('\n=== ', tree, ' (', length(se_tifs), ' SE rasters) ===')

  for(se_tif in se_tifs){
    fname    <- sub('-SE\\.tif$', '', basename(se_tif))
    out_tif  <- file.path(smap, paste0(fname, '-SEplatt.tif'))
    pr_tif   <- file.path(smap, paste0(fname, '-Pr.tif'))
    platt_rds <- file.path(mt,   paste0(fname, '-platt.rds'))

    if(file.exists(out_tif)){ n_skip_done <- n_skip_done + 1; next }
    if(!file.exists(platt_rds)){
      message('  SKIP ', fname, ': no -platt.rds (SE already on final scale)')
      n_skip_noplatt <- n_skip_noplatt + 1; next
    }
    if(!file.exists(pr_tif)){
      message('  ERR  ', fname, ': -Pr.tif missing'); n_err <- n_err + 1; next
    }

    cal <- tryCatch(readRDS(platt_rds), error = function(e) e)
    if(inherits(cal, 'error') || is.null(cal$coef)){
      message('  ERR  ', fname, ': bad -platt.rds'); n_err <- n_err + 1; next
    }
    a <- unname(cal$coef['intercept']); b <- unname(cal$coef['slope'])

    res <- tryCatch({
      s_r  <- rast(pr_tif)
      se_r <- rast(se_tif)
      out  <- platt_SE(s_r, se_r, a = a, b = b)
      writeRaster(out, filename = out_tif, overwrite = TRUE,
                  wopt = list(names = 'standardError_platt'))
      TRUE
    }, error = function(e){ message('  ERR  ', fname, ': ', conditionMessage(e)); FALSE })

    if(isTRUE(res)){
      n_ok <- n_ok + 1
      cat(sprintf('  OK  %s  a=%.3f  b=%.3f\n', fname, a, b))
    } else n_err <- n_err + 1
  }
}

cat(sprintf('\nDone. written=%d  already=%d  no_platt=%d  errors=%d\n',
            n_ok, n_skip_done, n_skip_noplatt, n_err))
