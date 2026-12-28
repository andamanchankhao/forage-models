############################################################
# SHARED | OBJECTIVE 3 | STEP 2 | MAPS OF THE MODEL LEVELS
# CSU style - ASCII source for Windows RStudio
# Runs AFTER 13_objective3_config_levels.R. For every dataset and every
# configuration named in OBJ3_MODEL_LEVELS.csv, its full-data model
# (OBJ3_LEVEL_MODELS.rds, refitted by 13 with Module C's definitions)
# predicts every 30 m cell of the study area.
#  - Predictors come from shared/raster/2019_<period>_Composite.tif
#    (EPSG:3857, the grid the plot predictors were extracted from; no
#    resampling); dem = elevation; x_utm/y_utm = cell centre in UTM 47N.
#  - Cells are masked to shared/raster/study_area.shp.
#  - Open-water cells (MNDWI > 0 in the period's composite) are left out (NA): no understory there
#    (the user, 2026-12-28; O3-9).
#  - Layer 'raw' = model prediction (kg/ha, not clipped at zero).
#  - Layer 'calibrated' = a + b * raw, with a and b the calibration
#    intercept and slope of the configuration's Module A OOF predictions
#    (observed ~ OOF predicted; plan v4, the user 2026-10-23), for the bias
#    sensitivity analysis (plan v3, option (a)).
# Checks first that the raster values at the 119 plots equal the input
# CSV and that the prediction code reproduces the full-data fitted values.
# Maps are saved as maps/<DS>_<config_id>.tif (config_id M1, M2, M3cNN, M4cNN).
# --names: skip the predictions and redraw the figure with full model names (figures_names/).
# --smoke: read and write output/OBJECTIVE3_TEST (13 --smoke); cannot be reported.
# Date: 2026-10-23  Version: O3-8 (plan v4: configuration-level picks of 13, four models,
# Module A calibration; O3-4 2026-10-23 levels renamed; O3-3 2026-10-22)
############################################################
cat('\nRUNNING 07_objective3_maps.R | Version O3-9\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
for(pkg in c('terra','rpart','randomForest'))
  if(!requireNamespace(pkg,quietly=TRUE)) stop(paste0('Install package: install.packages("',pkg,'")'))
suppressPackageStartupMessages(library(terra))

# SECTION 1. Settings and inputs.
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),
  period=c('DEC','JUN','DEC','JUN'),target=c('TUB','TUB','AFB','AFB'),
  infile=c('../DEC_TUB/input/dec_understory.csv','../JUN_TUB/input/jun_understory.csv',
           '../DEC_AFB/input/dec_forage.csv','../JUN_AFB/input/jun_forage.csv'),
  response=c('biomass','biomass','available','available'),stringsAsFactors=FALSE)
RASTER <- c(DEC='raster/2019_dec_Composite.tif',JUN='raster/2019_jun_Composite.tif')
STUDY_AREA <- 'raster/study_area.shp'
UTM <- 'EPSG:32647'
SMOKE <- '--smoke' %in% commandArgs(trailingOnly=TRUE)
OUT <- if(SMOKE) 'output/OBJECTIVE3_TEST' else 'output/OBJECTIVE3'
# --out=<dir>: read and write another Objective 3 folder (levels v6, 2026-11-04).
OUT_ARG <- grep('^--out=',commandArgs(trailingOnly=TRUE),value=TRUE)
if(length(OUT_ARG)) OUT <- sub('^--out=','',OUT_ARG[1])
NAMES_MODE <- '--names' %in% commandArgs(trailingOnly=TRUE)   # full model names (manuscript)
lvlab <- function(x) if(NAMES_MODE) { x <- gsub('Optimal fitted','CV-hybrid',x,fixed=TRUE); x <- gsub('Overfitted','AF-selected',x,fixed=TRUE)
  gsub('Underfitted','AICc-GLM',x,fixed=TRUE) } else x   # advisor C2 names (2026-12-09); CSVs keep Overfitted / Optimal fitted / Underfitted
REG <- read.csv('model_definitions.csv',stringsAsFactors=FALSE)
MAPS <- file.path(OUT,'maps'); TAB <- file.path(OUT,'tables')
FIG <- file.path(OUT,if(NAMES_MODE) 'figures_names' else 'figures')
for(p in c(MAPS,TAB,FIG)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
LEVEL_FILE <- file.path(TAB,'OBJ3_MODEL_LEVELS.csv')
if(!file.exists(LEVEL_FILE)) stop('Run 13_objective3_config_levels.R first')
lev <- read.csv(LEVEL_FILE,stringsAsFactors=FALSE)
LEVELS_MAIN <- c('Overfitted','Optimal fitted','Underfitted')
# Configuration label: code (M4c08: nodesize 5, mtry 1) or, with --names, full name and setting.
lab <- function(ds,cid) { k <- match(paste(ds,cid),paste(lev$dataset,lev$config_id))
  nm <- if(NAMES_MODE) setNames(REG$model,REG$model_id)[[lev$model_id[k]]] else lev$model_id[k]
  if(lev$setting[k]=='none') nm else sprintf('%s (%s)',nm,lev$setting[k]) }

# SECTION 2. Prediction code (same definitions as Modules A-C).
predict_config <- function(models,cid,nd) {
  base <- as.numeric(predict(models$m1$fit,newdata=nd,type='response'))
  if(cid=='M1') return(base)
  if(cid=='M2') return(as.numeric(predict(models$m2,newdata=nd,type='response')))
  x <- nd[,models$residual_predictors,drop=FALSE]
  base+as.numeric(predict(models[[cid]]$learner,newdata=x))
}

# Sections 3-4 (checks, predictions, GeoTIFFs) are skipped with --names, which only
# redraws the figure with full model names from the saved maps.
if(!NAMES_MODE) {
# SECTION 3. Study-area grid per period: cell values and UTM cell centres.
area <- vect(STUDY_AREA)
grid_of <- list(); plot_check <- list(); water_of <- list()
for(per in names(RASTER)) {
  r <- rast(RASTER[[per]])
  names(r)[names(r)=='dem'] <- 'elevation'
  a3857 <- project(area,crs(r))
  r <- mask(crop(r,a3857,snap='out'),a3857)
  v <- as.data.frame(r,cells=TRUE,na.rm=FALSE)
  xy <- xyFromCell(r,v$cell)
  utm <- crds(project(vect(xy,crs=crs(r)),UTM))
  v$x_utm <- utm[,1]; v$y_utm <- utm[,2]
  keep <- complete.cases(v)
  water <- keep & v$mndwi > 0   # open water in this period's composite (O3-9)
  water_of[[per]] <- data.frame(period=per,n_land_and_water=sum(keep),n_open_water=sum(water),
    pct_open_water=100*mean(water[keep]),n_mapped=sum(keep & !water))
  keep <- keep & !water
  grid_of[[per]] <- list(template=r[[1]],values=v[keep,,drop=FALSE],n_masked=sum(!is.na(v$elevation)))
  cat(sprintf('%s: %d study-area cells with complete predictors mapped, %d open-water cells left out (%d inside the polygon)\n',
    per,sum(keep),sum(water),grid_of[[per]]$n_masked))
  # Raster values at the plots must equal the input predictors.
  d <- read.csv(DS$infile[DS$period==per][1],stringsAsFactors=FALSE)
  pts <- project(vect(d,geom=c('longitude','latitude'),crs='EPSG:4326'),crs(r))
  e <- extract(rast(RASTER[[per]]),pts,ID=FALSE)
  names(e)[names(e)=='dem'] <- 'elevation'
  vars <- setdiff(intersect(names(e),names(d)),c('x_utm','y_utm'))
  rel <- vapply(vars,function(k) max(abs(e[[k]]-d[[k]])/pmax(abs(d[[k]]),1e-9)),numeric(1))
  plot_check[[per]] <- data.frame(period=per,predictor=vars,max_relative_difference=rel)
  if(any(rel>1e-6)) stop(paste(per,': raster values at the plots differ from the input CSV'))
}
write.csv(do.call(rbind,plot_check),file.path(TAB,'OBJ3_RASTER_VS_INPUT_CHECK.csv'),row.names=FALSE)
write.csv(do.call(rbind,water_of),file.path(TAB,'OBJ3_WATER_MASK.csv'),row.names=FALSE)
cat('PASS: raster values at the 119 plots equal the input CSV (relative difference < 1e-6).\n')

# SECTION 4. Predict every configuration of the level table; write 2-layer GeoTIFFs.
summ <- list(); fit_check <- list()
level_models <- readRDS(file.path(TAB,'OBJ3_LEVEL_MODELS.rds'))
fits_all <- read.csv(file.path(TAB,'OBJ3_CONFIG_FULLFIT_PLOTS.csv'),stringsAsFactors=FALSE)
for(i in seq_len(nrow(DS))) {
  ds <- DS$dataset[i]; per <- DS$period[i]
  models <- level_models[[ds]]
  d <- read.csv(DS$infile[i],stringsAsFactors=FALSE)
  g <- grid_of[[per]]
  for(id in unique(lev$config_id[lev$dataset==ds])) {
    # The prediction code must reproduce the full-data fitted values at the plots.
    at_plots <- predict_config(models,id,d)
    f <- fits_all[fits_all$dataset==ds & fits_all$config_id==id,]
    dev <- max(abs(at_plots-f$fitted[match(d$plot,f$plot)]))
    fit_check[[length(fit_check)+1L]] <- data.frame(dataset=ds,config_id=id,max_abs_difference=dev)
    if(dev>1e-6) stop(paste(ds,id,': prediction code does not reproduce the full-data fit'))
    raw <- predict_config(models,id,g$values)
    k <- match(id,lev$config_id[lev$dataset==ds])
    a <- lev$Calibration_intercept[lev$dataset==ds][k]; b <- lev$Calibration_slope[lev$dataset==ds][k]
    cal <- a+b*raw
    out <- c(g$template,g$template); names(out) <- c('raw','calibrated')
    values(out) <- NA_real_
    out[['raw']][g$values$cell] <- raw
    out[['calibrated']][g$values$cell] <- cal
    writeRaster(out,file.path(MAPS,sprintf('%s_%s.tif',ds,id)),overwrite=TRUE,
      gdal=c('COMPRESS=LZW'),datatype='FLT4S')
    q <- function(x) quantile(x,c(0,0.1,0.5,0.9,1),names=FALSE)
    summ[[length(summ)+1L]] <- data.frame(dataset=ds,period=per,target=DS$target[i],config_id=id,
      layer=c('raw','calibrated'),n_cells=length(raw),
      calibration_intercept=a,calibration_slope=b,
      rbind(q(raw),q(cal)),mean=c(mean(raw),mean(cal)),
      n_negative=c(sum(raw<0),sum(cal<0)),fraction_negative=c(mean(raw<0),mean(cal<0)))
    cat(sprintf('%s %s: %d cells, raw %.1f-%.1f kg/ha, %d negative\n',ds,id,length(raw),
      min(raw),max(raw),sum(raw<0)))
  }
}
summ <- do.call(rbind,summ)
names(summ)[match(c('X1','X2','X3','X4','X5'),names(summ))] <- c('min','p10','median','p90','max')
write.csv(summ,file.path(TAB,'OBJ3_MAP_SUMMARY.csv'),row.names=FALSE)
write.csv(do.call(rbind,fit_check),file.path(TAB,'OBJ3_PREDICTION_CODE_CHECK.csv'),row.names=FALSE)
cat('PASS: prediction code reproduces the full-data fitted values at the 119 plots.\n')
}

# SECTION 5. Figure: raw maps, rows TUB/AFB, columns the three levels; one
# colour scale per row (TUB and AFB differ by an order of magnitude).
INK <- '#3d3d3a'
PAL <- grDevices::hcl.colors(100,'YlGn',rev=TRUE)
fig_maps <- function(per) {
  layout(matrix(c(1:3,7,4:6,8),nrow=2,byrow=TRUE),widths=c(1,1,1,0.28))
  par(oma=c(0,0,2,0),col.axis=INK,col.lab=INK)
  ranges <- list()
  for(tg in c('TUB','AFB')) {
    ds <- paste0(per,'_',tg)
    ids <- lev$config_id[lev$dataset==ds][match(LEVELS_MAIN,lev$level[lev$dataset==ds])]
    rr <- lapply(ids,function(id) rast(file.path(MAPS,sprintf('%s_%s.tif',ds,id)))[['raw']])
    zl <- range(vapply(rr,function(x) unlist(global(x,'range',na.rm=TRUE)),numeric(2)))
    ranges[[tg]] <- zl
    for(k in seq_along(rr)) {
      par(mar=c(1,1,3.6,1))
      plot(rr[[k]],col=PAL,range=zl,legend=FALSE,axes=FALSE,box=FALSE,mar=NA)
      title(main=sprintf('%s | %s\n%s',tg,lvlab(LEVELS_MAIN[k]),lab(ds,ids[k])),font.main=1,cex.main=0.9,col.main=INK)
    }
  }
  for(tg in c('TUB','AFB')) {
    par(mar=c(3,1,3,4.5))
    zl <- ranges[[tg]]; zz <- seq(zl[1],zl[2],length.out=100)
    image(1,zz,t(zz),col=PAL,axes=FALSE,xlab='',ylab='')
    axis(4,las=1,cex.axis=0.75); mtext(paste(tg,'kg/ha'),side=3,line=0.6,cex=0.7,col=INK)
  }
  mtext(sprintf('Objective 3 | %s | full-data model predictions (raw)',per),outer=TRUE,line=0.4,col=INK)
}
for(per in names(RASTER)) {
  png(file.path(FIG,sprintf('FIG_O3_MAPS_%s.png',per)),width=3300,height=2200,res=250)
  fig_maps(per); invisible(dev.off())
}
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 3 STEP 2
############################################################
