############################################################
# SHARED | OPEN AREAS OUTSIDE THE SAMPLED NDVI RANGE (Discussion, SI Appendix S1)
# CSU style - ASCII source for Windows RStudio
# The user's request (2026-12-28): the Discussion on Figures S14-S15 should stress
# open areas the plots did not capture, where NDVI is low and canopy cover is low,
# and explain the overestimation of the predictions there.
# Reads the composites, the canopy-cover raster, the inputs and the saved scenario
# maps (raw layer) of OBJECTIVE3_v6; fits no model.
#  (1) Per period: % of mapped cells with NDVI below the lowest plot value, % with
#      canopy cover below the lowest plot value, their overlap, and the share of the
#      low-NDVI cells that are open water (MNDWI > 0) or have NDVI < 0.2, and the
#      plot-level correlation of NDVI with TUB and AFB.
#  (2) Per scenario map: mean prediction in the low-NDVI cells and in the other
#      cells, and the map mean with and without the low-NDVI cells.
# Usage (from the package root):
#   Rscript shared/scripts/34_open_area_extrapolation.R --v=<results folder>
# Date: 2026-12-28  Version: OA-2 (maps without open water, 07 O3-9; OA-1 counted open water among the low-NDVI cells)
############################################################
cat('\nRUNNING 34_open_area_extrapolation.R | Version OA-2\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
suppressPackageStartupMessages(library(terra))
V_ARG <- grep('^--v=',commandArgs(trailingOnly=TRUE),value=TRUE)
if(!length(V_ARG)) stop('Give --v=<results folder>, e.g. the package root')
V <- file.path(sub('^--v=','',V_ARG[1]),'shared/output')
MAPS <- file.path(V,'OBJECTIVE3_v6/maps'); OUT <- file.path(V,'V7/REPRESENTATIVENESS')
LV <- read.csv(file.path(V,'OBJECTIVE3_v6/tables/OBJ3_MODEL_LEVELS.csv'),stringsAsFactors=FALSE)
if(nrow(LV)!=12L) stop('Expected 12 scenario maps')
CANOPY <- 'raster/forest-stand/canopy.final.tif'
can <- rast(CANOPY)
WM <- read.csv(file.path(V,'OBJECTIVE3_v6/tables/OBJ3_WATER_MASK.csv'),stringsAsFactors=FALSE)   # written by 07 O3-9
per_rows <- list(); map_rows <- list()
for(per in c('DEC','JUN')) {
  r <- rast(sprintf('raster/2019_%s_Composite.tif',tolower(per)))
  tub <- read.csv(sprintf('../%s_TUB/input/%s_understory.csv',per,tolower(per)))
  afb <- read.csv(sprintf('../%s_AFB/input/%s_forage.csv',per,tolower(per)))
  if(nrow(tub)!=119L || nrow(afb)!=119L) stop('Inputs must hold 119 plots')
  ids <- LV[LV$period==per,]
  m0 <- rast(file.path(MAPS,sprintf('%s_%s.tif',ids$dataset[1],ids$config_id[1])))[['raw']]
  ok <- !is.na(values(m0)[,1])
  x <- project(r[[c('ndvi','mndwi')]],m0,method='near'); xv <- values(x)[ok,]
  cc <- values(project(can,m0,method='bilinear'))[ok,1]
  lowN <- xv[,'ndvi'] < min(tub$ndvi); lowC <- cc < min(tub$canopy_cover)
  if(anyNA(lowN)) stop('NDVI missing in mapped cells')
  # O3-9 maps leave out open water (MNDWI > 0); the mapped land cells plus the masked water must fill the study area
  if(any(xv[,'mndwi']>0)) stop('Open-water cells found in the maps')
  if(sum(ok)+WM$n_open_water[WM$period==per]!=WM$n_land_and_water[WM$period==per]) stop('Cell counts do not add up')
  per_rows[[per]] <- data.frame(period=per,n_cells=sum(ok),plot_min_ndvi=min(tub$ndvi),
    plot_min_canopy=min(tub$canopy_cover),pct_cells_low_ndvi=100*mean(lowN),
    pct_cells_low_canopy=100*mean(lowC,na.rm=TRUE),pct_low_ndvi_also_low_canopy=100*mean(lowC[lowN],na.rm=TRUE),
    n_open_water_masked=WM$n_open_water[WM$period==per],pct_area_open_water=WM$pct_open_water[WM$period==per],
    pct_low_ndvi_below_0.2=100*mean(xv[lowN,'ndvi']<0.2),
    median_ndvi_low_cells=median(xv[lowN,'ndvi']),cor_plots_ndvi_TUB=cor(tub$ndvi,tub$biomass),cor_plots_ndvi_AFB=cor(afb$ndvi,afb$available))
  for(i in seq_len(nrow(ids))) {
    m <- rast(file.path(MAPS,sprintf('%s_%s.tif',ids$dataset[i],ids$config_id[i])))[['raw']]
    if(!compareGeom(m,m0,stopOnError=FALSE)) stop('Maps of a period must share one grid')
    p <- values(m)[ok,1]
    obs <- if(ids$target[i]=='TUB') tub$biomass else afb$available
    map_rows[[length(map_rows)+1]] <- data.frame(dataset=ids$dataset[i],period=per,target=ids$target[i],
      level=ids$level[i],config_id=ids$config_id[i],plot_mean_obs=mean(obs),map_mean=mean(p),
      mean_low_ndvi=mean(p[lowN]),mean_other=mean(p[!lowN]),
      pct_low_vs_other=100*(mean(p[lowN])/mean(p[!lowN])-1))
  }
}
P <- do.call(rbind,per_rows); M <- do.call(rbind,map_rows)
# self-check: the map mean is the area-weighted mix of the two groups
for(per in P$period) {
  f <- P$pct_cells_low_ndvi[P$period==per]/100; s <- M[M$period==per,]
  if(any(abs(s$map_mean-(f*s$mean_low_ndvi+(1-f)*s$mean_other))>1e-6*s$map_mean)) stop('Mean decomposition failed')
}
write.csv(P,file.path(OUT,'REP_LOW_NDVI_CELLS.csv'),row.names=FALSE)
write.csv(M,file.path(OUT,'REP_LOW_NDVI_PREDICTIONS.csv'),row.names=FALSE)
print(P,digits=3); print(M[,c('dataset','level','plot_mean_obs','map_mean','mean_low_ndvi','mean_other','pct_low_vs_other')],digits=4)
cat('Wrote REP_LOW_NDVI_CELLS.csv and REP_LOW_NDVI_PREDICTIONS.csv to',OUT,'\n')
