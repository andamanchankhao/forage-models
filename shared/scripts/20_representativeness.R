############################################################
# SHARED | REPRESENTATIVENESS OF THE 119 PLOTS (Discussion, SI)
# CSU style - ASCII source for Windows RStudio
# The user's request (2026-11-21): show with graphs between the predictors whether
# the 119 plots represent the study area; all 24 predictors, in the SI.
# Reads rasters and the input CSV only; fits no model.
#  (1) Per predictor and period: plot vs study-area-cell distribution, % of cells
#      below / above the plot range, standardized mean difference, KS D.
#  (2) Multivariate: % of cells outside the plot range in at least one predictor;
#      PCA of the 24 standardized predictors over the cells, plots projected, % of
#      cells outside the convex hull of the plots in PC1-PC2.
# Predictors: x_utm, y_utm, elevation, slope (TOPO); B2-B12 with B8A (S2); VV, VH
# (S1); bsi, evi, mndwi, ndvi, ndbi (IND); tree_density, basal_area,
# canopy_cover (F, from shared/raster/forest-stand/*.tif, read only).
# Usage (from Forage_Models_ModuleABC-201026/):
#   Rscript shared/scripts/20_representativeness.R --out=<dir>
# Date: 2026-11-21  Version: REP-2 (REP-1 + REP_TOPO_BANDS.csv, cells vs plots by elevation/slope band)
############################################################
cat('\nRUNNING 20_representativeness.R | Version REP-2\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
suppressPackageStartupMessages(library(terra))
OUT_ARG <- grep('^--out=',commandArgs(trailingOnly=TRUE),value=TRUE)
if(!length(OUT_ARG)) stop('Give --out=<dir>')
OUT <- sub('^--out=','',OUT_ARG[1]); dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

RASTER <- c(DEC='raster/2019_dec_Composite.tif',JUN='raster/2019_jun_Composite.tif')
INFILE <- c(DEC='../DEC_TUB/input/dec_understory.csv',JUN='../JUN_TUB/input/jun_understory.csv')
FOREST <- c(tree_density='raster/forest-stand/tree_final.tif',basal_area='raster/forest-stand/ba.final.tif',
  canopy_cover='raster/forest-stand/canopy.final.tif')
STUDY_AREA <- 'raster/study_area.shp'; UTM <- 'EPSG:32647'
GROUPS <- list(TOPO=c('x_utm','y_utm','elevation','slope'),
  S2=c('B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12'),S1=c('VV','VH'),
  IND=c('bsi','evi','mndwi','ndvi','ndbi'),F=c('tree_density','basal_area','canopy_cover'))
PRED <- unlist(GROUPS,use.names=FALSE)
GROUP_OF <- setNames(rep(names(GROUPS),lengths(GROUPS)),PRED)
if(length(PRED)!=24L) stop('Expected 24 predictors')
INK <- '#3d3d3a'; CELL <- 'gray70'; PLOT_COL <- '#eb6834'

area <- vect(STUDY_AREA)
cov <- list(); mv <- list(); pcs <- list(); check <- list()
for(per in names(RASTER)) {
  r <- rast(RASTER[[per]]); names(r)[names(r)=='dem'] <- 'elevation'
  a <- project(area,crs(r)); r <- mask(crop(r,a,snap='out'),a)
  for(k in names(FOREST)) {                       # forest stand onto the composite grid
    f <- rast(FOREST[[k]]); f <- project(f,r,method='bilinear'); names(f) <- k; r <- c(r,f)
  }
  v <- as.data.frame(r,cells=TRUE,na.rm=FALSE)
  utm <- crds(project(vect(xyFromCell(r,v$cell),crs=crs(r)),UTM))
  v$x_utm <- utm[,1]; v$y_utm <- utm[,2]
  v <- v[complete.cases(v[,PRED]),PRED]
  if(per=='DEC') grid_all <- v[,c('elevation','slope')]
  d <- read.csv(INFILE[[per]],stringsAsFactors=FALSE)
  if(nrow(d)!=119L || any(!PRED %in% names(d))) stop('Input must hold 119 plots and the 24 predictors')
  # Forest-stand raster values at the plots against the input CSV (reported, not enforced:
  # the plot values may come from field measurement rather than the raster).
  pts <- project(vect(d,geom=c('longitude','latitude'),crs='EPSG:4326'),crs(r))
  e <- extract(r[[names(FOREST)]],pts,ID=FALSE)
  check[[per]] <- data.frame(period=per,predictor=names(FOREST),
    cor_raster_vs_input=vapply(names(FOREST),function(k) cor(e[[k]],d[[k]],use='complete.obs'),numeric(1)),
    max_abs_difference=vapply(names(FOREST),function(k) max(abs(e[[k]]-d[[k]]),na.rm=TRUE),numeric(1)))
  cat(sprintf('%s: %d study-area cells with all 24 predictors\n',per,nrow(v)))
  # (1) per predictor
  cov[[per]] <- do.call(rbind,lapply(PRED,function(k) {
    p <- d[[k]]; c_ <- v[[k]]; lo <- min(p); hi <- max(p)
    data.frame(period=per,group=GROUP_OF[[k]],predictor=k,n_cells=length(c_),
      plot_min=lo,plot_max=hi,plot_mean=mean(p),plot_sd=sd(p),
      cell_min=min(c_),cell_max=max(c_),cell_mean=mean(c_),cell_sd=sd(c_),
      pct_cells_below=100*mean(c_<lo),pct_cells_above=100*mean(c_>hi),pct_cells_outside=100*mean(c_<lo|c_>hi),
      smd=(mean(p)-mean(c_))/sd(c_),
      ks_D=suppressWarnings(unname(ks.test(p,c_)$statistic)))
  }))
  # (2) multivariate
  out1 <- Reduce(`|`,lapply(PRED,function(k) v[[k]]<min(d[[k]]) | v[[k]]>max(d[[k]])))
  outT <- Reduce(`|`,lapply(GROUPS$TOPO,function(k) v[[k]]<min(d[[k]]) | v[[k]]>max(d[[k]])))
  pc <- prcomp(v[,PRED],center=TRUE,scale.=TRUE)
  ps <- predict(pc,d[,PRED])[,1:2]; cs <- pc$x[,1:2]
  h <- chull(ps); hull <- vect(list(rbind(ps[h,],ps[h[1],])),type='polygons')
  inside <- is.related(vect(cs,type='points'),hull,'intersects')
  ve <- pc$sdev^2/sum(pc$sdev^2)
  mv[[per]] <- data.frame(period=per,n_cells=nrow(v),pct_cells_outside_any_of_24=100*mean(out1),
    pct_cells_outside_any_TOPO=100*mean(outT),PC1_var_pct=100*ve[1],PC2_var_pct=100*ve[2],
    pct_cells_outside_plot_hull_PC1_PC2=100*mean(!inside))
  set.seed(20261018); s <- sample(nrow(v),min(30000,nrow(v)))
  pcs[[per]] <- list(cells=cs[s,],plots=ps,hull=ps[c(h,h[1]),],ve=ve,v=v[s,],d=d,mv=mv[[per]])
}
cov <- do.call(rbind,cov); mv <- do.call(rbind,mv)
# Share of cells and plots by elevation and slope band (period-invariant TOPO; DEC grid).
BANDS <- list(elevation=c(-Inf,300,500,Inf),slope=c(-Inf,10,20,Inf))
q <- pcs[['DEC']]; full_v <- NULL
band <- do.call(rbind,lapply(names(BANDS),function(k) {
  br <- BANDS[[k]]; lab <- c(sprintf('< %g',br[2]),sprintf('%g-%g',br[2],br[3]),sprintf('>= %g',br[3]))
  cc <- table(cut(grid_all[[k]],br,right=FALSE,labels=lab)); pp <- table(cut(q$d[[k]],br,right=FALSE,labels=lab))
  data.frame(predictor=k,band=lab,pct_cells=as.numeric(100*cc/sum(cc)),n_plots=as.numeric(pp),pct_plots=as.numeric(100*pp/sum(pp)))
}))
write.csv(cov,file.path(OUT,'REP_PREDICTOR_COVERAGE.csv'),row.names=FALSE)
write.csv(mv,file.path(OUT,'REP_MULTIVARIATE_COVERAGE.csv'),row.names=FALSE)
write.csv(band,file.path(OUT,'REP_TOPO_BANDS.csv'),row.names=FALSE)
write.csv(do.call(rbind,check),file.path(OUT,'REP_FOREST_STAND_RASTER_CHECK.csv'),row.names=FALSE)

# Figure: marginal distributions, one per period (6 x 4 panels).
LAB <- c(x_utm='Easting (m)',y_utm='Northing (m)',elevation='Elevation (m)',slope='Slope (deg)',
  tree_density='Tree density',basal_area='Basal area',canopy_cover='Canopy cover')
for(per in names(RASTER)) {
  png(file.path(OUT,sprintf('FIG_REP_PREDICTORS_%s.png',per)),width=3000,height=3900,res=300)
  par(mfrow=c(6,4),mar=c(3.2,1.2,2.2,0.6),mgp=c(2,0.5,0),oma=c(2.5,0,2,0),col.axis=INK,col.lab=INK,col.main=INK,cex.axis=0.8)
  vv <- pcs[[per]]$v; dd <- pcs[[per]]$d
  for(k in PRED) {
    z <- cov[cov$period==per & cov$predictor==k,]
    dc <- density(vv[[k]]); dp <- density(dd[[k]])
    plot(dc,main=sprintf('%s [%s]\n%.1f%% of cells outside',k,GROUP_OF[[k]],z$pct_cells_outside),
      xlab=if(k %in% names(LAB)) LAB[[k]] else k,ylab='',yaxt='n',font.main=1,cex.main=0.85,
      ylim=c(0,max(dc$y,dp$y)),xlim=range(c(vv[[k]],dd[[k]])),zero.line=FALSE,col=NA)
    polygon(dc,col=CELL,border=NA); lines(dp,col=PLOT_COL,lwd=1.6)
    abline(v=c(z$plot_min,z$plot_max),lty=3,col=PLOT_COL); rug(dd[[k]],col=PLOT_COL,ticksize=0.05)
  }
  par(fig=c(0,1,0,1),oma=c(0,0,0,0),mar=c(0,0,0,0),new=TRUE); plot(0,0,type='n',bty='n',xaxt='n',yaxt='n')
  legend('bottom',horiz=TRUE,bty='n',cex=0.9,text.col=INK,legend=c('Study-area cells','119 plots','Plot range'),
    fill=c(CELL,NA,NA),border=NA,col=c(NA,PLOT_COL,PLOT_COL),lty=c(NA,1,3),lwd=c(NA,1.6,1))
  mtext(sprintf('%s | distribution of the 24 predictors: study area vs 119 plots',per),side=3,line=-1.5,outer=TRUE,col=INK)
  invisible(dev.off())
}

# Figure: between-predictor space (PCA of the 24 predictors) and elevation x slope.
png(file.path(OUT,'FIG_REP_PREDICTOR_SPACE.png'),width=3600,height=2500,res=300)
par(mfrow=c(2,2),mar=c(4,4,3,1),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK,col.main=INK)
for(per in names(RASTER)) {
  q <- pcs[[per]]
  plot(q$cells,pch=16,cex=0.25,col=adjustcolor(CELL,0.35),xlab=sprintf('PC1 (%.0f%%)',100*q$ve[1]),
    ylab=sprintf('PC2 (%.0f%%)',100*q$ve[2]),main=sprintf('%s | PCA of the 24 predictors\n%.1f%% of cells outside the plot hull',
    per,q$mv$pct_cells_outside_plot_hull_PC1_PC2),font.main=1,cex.main=0.95)
  polygon(q$hull,border=PLOT_COL,lty=2); points(q$plots,pch=21,bg=PLOT_COL,col='white',cex=0.9)
}
for(per in names(RASTER)) {
  q <- pcs[[per]]
  plot(q$v$elevation,q$v$slope,pch=16,cex=0.25,col=adjustcolor(CELL,0.35),xlab='Elevation (m)',ylab='Slope (deg)',
    main=sprintf('%s | elevation x slope',per),font.main=1,cex.main=0.95)
  points(q$d$elevation,q$d$slope,pch=21,bg=PLOT_COL,col='white',cex=0.9)
}
invisible(dev.off())

cat('\n===== MULTIVARIATE COVERAGE =====\n'); print(mv,row.names=FALSE,digits=3)
cat('\n===== PREDICTORS WITH > 5% OF CELLS OUTSIDE THE PLOT RANGE =====\n')
print(cov[cov$pct_cells_outside>5,c('period','predictor','pct_cells_below','pct_cells_above','smd','ks_D')],row.names=FALSE,digits=3)
cat('\n===== CELLS vs PLOTS BY ELEVATION / SLOPE BAND =====\n'); print(band,row.names=FALSE,digits=3)
cat('\n===== FOREST-STAND RASTER vs INPUT =====\n'); print(do.call(rbind,check),row.names=FALSE,digits=3)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END
############################################################
