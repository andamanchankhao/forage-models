############################################################
# SHARED | OBJECTIVE 3 | STEP 3 | JACCARD TUB vs AFB AND BIAS SENSITIVITY
# CSU style - ASCII source for Windows RStudio
# Runs AFTER 07_objective3_maps.R; reads its GeoTIFFs only.
# Plan v3 (the user's decisions, 2026-10-21):
#  (1) Jaccard overlap of the TUB and AFB maps of the same period and model
#      level, for high priority (top 10/20/30% of study-area cells) and low
#      priority (bottom 10/20/30%), on the raw maps.
#  (2) Bias sensitivity, option (a): priority classes from FIXED kg/ha
#      thresholds (the top/bottom 10/20/30% cut points of the observed values
#      at the 119 plots), on the raw and on the calibrated maps; area of each
#      class, Jaccard TUB vs AFB on each layer, and Jaccard raw vs calibrated.
#      Percentile classes cannot be used here: a + b*raw with b > 0 keeps the
#      rank of every cell, so their Jaccard would not change.
#  (3) Jaccard between the model levels (the user's proposal, 2026-10-23): for each
#      dataset, Overfitted vs Optimal fitted, Overfitted vs Underfitted and Optimal
#      fitted vs Underfitted, same priority classes as (1).
# J = |A n B| / |A u B|; J = NA when both sets are empty.
# Plan v4 (2026-10-23): levels are configurations (13_objective3_config_levels.R);
# maps are maps/<DS>_<config_id>.tif and the calibrated layer uses each
# configuration's Module A OOF calibration line.
# --names: figures with full model names, written to figures_names/.
# --smoke: read and write output/OBJECTIVE3_TEST; cannot be reported.
# Date: 2026-12-28  Version: O3-12 (100 m contours on the overlap maps); O3-11 2026-10-29 (adds the bottom-20% overlap maps FIG_O3_PRIORITY_OVERLAP_LOW_*;
# O3-9 2026-10-23 plan v4 configurations; O3-5 2026-10-23 levels
# Overfitted / Optimal fitted / Underfitted and between-level Jaccard)
############################################################
cat('\nRUNNING 08_objective3_jaccard_bias.R | Version O3-12\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
suppressPackageStartupMessages(library(terra))

# SECTION 1. Settings and inputs.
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
dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
lev <- read.csv(file.path(TAB,'OBJ3_MODEL_LEVELS.csv'),stringsAsFactors=FALSE)
# Configuration label: code (M4: nodesize 5, mtry 1) or, with --names, full name and setting.
lab <- function(ds,cid) { k <- match(paste(ds,cid),paste(lev$dataset,lev$config_id))
  nm <- if(NAMES_MODE) setNames(REG$model,REG$model_id)[[lev$model_id[k]]] else lev$model_id[k]
  if(lev$setting[k]=='none') nm else sprintf('%s (%s)',nm,lev$setting[k]) }
# Legend text of a level's TUB/AFB pair.
pair_lab <- function(per,level,tub,afb) sprintf('%s: TUB %s; AFB %s',lvlab(level),
  mapply(lab,paste0(per,'_TUB'),tub),mapply(lab,paste0(per,'_AFB'),afb))
PERIODS <- c('DEC','JUN')
LEVELS <- c('Overfitted','Optimal fitted','Underfitted')
LEVELS_MAIN <- LEVELS
FRACTIONS <- c(0.1,0.2,0.3)
INFILE <- c(DEC_TUB='../DEC_TUB/input/dec_understory.csv',JUN_TUB='../JUN_TUB/input/jun_understory.csv',
  DEC_AFB='../DEC_AFB/input/dec_forage.csv',JUN_AFB='../JUN_AFB/input/jun_forage.csv')
RESPONSE <- c(TUB='biomass',AFB='available')
jaccard <- function(a,b) { u <- sum(a|b); if(u==0L) NA_real_ else sum(a&b)/u }
model_of <- function(ds,level) lev$config_id[lev$dataset==ds & lev$level==level]
layer_values <- function(ds,id,layer) {
  r <- rast(file.path(MAPS,sprintf('%s_%s.tif',ds,id)))[[layer]]
  values(r,mat=FALSE)
}

# SECTION 2. Percentile priority classes on the raw maps.
pj <- list(); maps_raw <- list()
for(per in PERIODS) for(level in LEVELS) {
  ids <- c(TUB=model_of(paste0(per,'_TUB'),level),AFB=model_of(paste0(per,'_AFB'),level))
  v <- lapply(names(ids),function(tg) layer_values(paste0(per,'_',tg),ids[[tg]],'raw'))
  names(v) <- names(ids)
  ok <- !is.na(v$TUB) & !is.na(v$AFB)
  if(!identical(is.na(v$TUB),is.na(v$AFB))) stop(paste(per,': TUB and AFB maps cover different cells'))
  maps_raw[[paste(per,level)]] <- list(v=v,ok=ok,ids=ids)
  for(p in FRACTIONS) for(side in c('high','low')) {
    cls <- lapply(v,function(x) { x <- x[ok]
      if(side=='high') x>=quantile(x,1-p,names=FALSE) else x<=quantile(x,p,names=FALSE) })
    pj[[length(pj)+1L]] <- data.frame(period=per,level=level,TUB_config=ids[['TUB']],AFB_config=ids[['AFB']],
      priority=side,fraction=p,n_cells=sum(ok),TUB_area_fraction=mean(cls$TUB),
      AFB_area_fraction=mean(cls$AFB),n_both=sum(cls$TUB&cls$AFB),Jaccard=jaccard(cls$TUB,cls$AFB),
      Jaccard_if_independent=p/(2-p))
  }
}
pj <- do.call(rbind,pj)
write.csv(pj,file.path(TAB,'OBJ3_JACCARD_PERCENTILE.csv'),row.names=FALSE)

# SECTION 2b. Jaccard between the model levels of the same dataset (raw maps).
PAIRS <- list(c('Overfitted','Optimal fitted'),c('Overfitted','Underfitted'),c('Optimal fitted','Underfitted'))
pl <- list()
for(ds in names(INFILE)) for(pr in PAIRS) {
  ids <- c(model_of(ds,pr[1]),model_of(ds,pr[2]))
  v <- lapply(ids,function(id) layer_values(ds,id,'raw'))
  if(!identical(is.na(v[[1]]),is.na(v[[2]]))) stop(paste(ds,': level maps cover different cells'))
  ok <- !is.na(v[[1]])
  for(p in FRACTIONS) for(side in c('high','low')) {
    cls <- lapply(v,function(x) { x <- x[ok]
      if(side=='high') x>=quantile(x,1-p,names=FALSE) else x<=quantile(x,p,names=FALSE) })
    pl[[length(pl)+1L]] <- data.frame(dataset=ds,period=sub('_.*','',ds),target=sub('.*_','',ds),
      level_a=pr[1],level_b=pr[2],config_a=ids[1],config_b=ids[2],same_config=ids[1]==ids[2],
      priority=side,fraction=p,n_cells=sum(ok),n_both=sum(cls[[1]]&cls[[2]]),
      Jaccard=jaccard(cls[[1]],cls[[2]]),Jaccard_if_independent=p/(2-p))
  }
}
pl <- do.call(rbind,pl)
write.csv(pl,file.path(TAB,'OBJ3_JACCARD_BETWEEN_LEVELS.csv'),row.names=FALSE)

# SECTION 3. Bias sensitivity: fixed kg/ha thresholds, raw vs calibrated.
cuts <- list()
for(ds in names(INFILE)) {
  tg <- sub('^.*_','',ds)
  obs <- read.csv(INFILE[[ds]],stringsAsFactors=FALSE)[[RESPONSE[[tg]]]]
  for(p in FRACTIONS) cuts[[length(cuts)+1L]] <- data.frame(dataset=ds,fraction=p,
    high_cut=quantile(obs,1-p,names=FALSE),low_cut=quantile(obs,p,names=FALSE))
}
cuts <- do.call(rbind,cuts)
write.csv(cuts,file.path(TAB,'OBJ3_FIXED_THRESHOLDS_KG_HA.csv'),row.names=FALSE)
bs <- list()
for(per in PERIODS) for(level in LEVELS) {
  ids <- c(TUB=model_of(paste0(per,'_TUB'),level),AFB=model_of(paste0(per,'_AFB'),level))
  lay <- list()
  for(tg in names(ids)) for(layer in c('raw','calibrated'))
    lay[[paste(tg,layer)]] <- layer_values(paste0(per,'_',tg),ids[[tg]],layer)
  ok <- Reduce(`&`,lapply(lay,function(x) !is.na(x)))
  for(p in FRACTIONS) for(side in c('high','low')) {
    cls <- list()
    for(tg in names(ids)) {
      ct <- cuts[cuts$dataset==paste0(per,'_',tg) & cuts$fraction==p,]
      for(layer in c('raw','calibrated')) {
        x <- lay[[paste(tg,layer)]][ok]
        cls[[paste(tg,layer)]] <- if(side=='high') x>=ct$high_cut else x<=ct$low_cut
      }
    }
    bs[[length(bs)+1L]] <- data.frame(period=per,level=level,TUB_config=ids[['TUB']],AFB_config=ids[['AFB']],
      priority=side,fraction=p,
      TUB_cut_kg_ha=cuts[cuts$dataset==paste0(per,'_TUB') & cuts$fraction==p,paste0(side,'_cut')],
      AFB_cut_kg_ha=cuts[cuts$dataset==paste0(per,'_AFB') & cuts$fraction==p,paste0(side,'_cut')],
      TUB_area_raw=mean(cls[['TUB raw']]),TUB_area_calibrated=mean(cls[['TUB calibrated']]),
      AFB_area_raw=mean(cls[['AFB raw']]),AFB_area_calibrated=mean(cls[['AFB calibrated']]),
      Jaccard_TUB_AFB_raw=jaccard(cls[['TUB raw']],cls[['AFB raw']]),
      Jaccard_TUB_AFB_calibrated=jaccard(cls[['TUB calibrated']],cls[['AFB calibrated']]),
      Jaccard_raw_vs_calibrated_TUB=jaccard(cls[['TUB raw']],cls[['TUB calibrated']]),
      Jaccard_raw_vs_calibrated_AFB=jaccard(cls[['AFB raw']],cls[['AFB calibrated']]))
  }
}
bs <- do.call(rbind,bs)
write.csv(bs,file.path(TAB,'OBJ3_BIAS_SENSITIVITY.csv'),row.names=FALSE)

# SECTION 4. Figures.
INK <- '#3d3d3a'; GRID <- 'gray88'
LEVEL_COL <- c(Overfitted='#eb6834',`Optimal fitted`='#2a78d6',Underfitted='#1baf7a')
# Field-measured TUB-AFB Jaccard at the 119 plots (script 15, 2026-11-13), drawn when present.
OBS_FILE <- file.path(TAB,'OBJ3_OBSERVED_JACCARD_FRACTIONS.csv')
obsj <- if(file.exists(OBS_FILE)) read.csv(OBS_FILE,stringsAsFactors=FALSE) else NULL
fig_jaccard <- function() {
  layout(rbind(matrix(1:4,2,2,byrow=TRUE),5:6),heights=c(1,1,0.36))
  par(mar=c(4,4.4,2.4,1),mgp=c(2.5,0.6,0),col.axis=INK,col.lab=INK)
  for(per in PERIODS) for(side in c('high','low')) {
    plot(NA,xlim=c(0.08,0.32),ylim=c(0,1),xaxt='n',las=1,xlab='Priority fraction of study-area cells',
      ylab='Jaccard (TUB vs AFB)',main=sprintf('%s | %s priority',per,side),font.main=1,col.main=INK)
    axis(1,at=FRACTIONS,labels=paste0(100*FRACTIONS,'%'))
    abline(h=seq(0,1,0.2),col=GRID,lwd=0.6)
    lines(FRACTIONS,FRACTIONS/(2-FRACTIONS),lty=3,col='gray45',lwd=1.5)
    for(k in seq_along(LEVELS_MAIN)) {
      z <- pj[pj$period==per & pj$priority==side & pj$level==LEVELS_MAIN[k],]
      lines(z$fraction,z$Jaccard,type='b',pch=c(16,17,15)[k],col=LEVEL_COL[k],lwd=2)
    }
    if(!is.null(obsj)) {
      o <- obsj[obsj$period==per & obsj$priority==side,]; xo <- o$fraction+0.008
      arrows(xo,o$CI_low,xo,o$CI_high,angle=90,code=3,length=0.03,col=INK,lwd=1.2)
      points(xo,o$Jaccard,pch=23,bg='white',col=INK,cex=1.3,lwd=1.4)
    }
  }
  # Legend: one block per period, under the panels.
  for(per in PERIODS) {
    par(mar=c(0,0,0,0)); plot.new()
    legend('center',bty='n',cex=0.92,text.col=INK,title=per,
      legend=c(pair_lab(per,LEVELS_MAIN,
        vapply(LEVELS_MAIN,function(l) model_of(paste0(per,'_TUB'),l),''),
        vapply(LEVELS_MAIN,function(l) model_of(paste0(per,'_AFB'),l),'')),'Independent maps',
        if(!is.null(obsj)) 'Observed at 119 plots (95% bootstrap CI)'),
      col=c(LEVEL_COL,'gray45',if(!is.null(obsj)) INK),pch=c(16,17,15,NA,if(!is.null(obsj)) 23),
      lty=c(1,1,1,3,if(!is.null(obsj)) NA),lwd=c(2,2,2,1.5,if(!is.null(obsj)) 1.4),pt.bg='white')
  }
}
png(file.path(FIG,'FIG_O3_JACCARD.png'),width=2800,height=2800,res=280)
fig_jaccard(); invisible(dev.off())

# Jaccard between the levels: rows = datasets, columns = high / low priority.
PAIR_COL <- c('#6250d6','#eda100','#008300')
fig_between <- function() {
  layout(rbind(matrix(1:8,4,2,byrow=TRUE),9:10),heights=c(rep(1,4),0.55))
  par(mar=c(3.6,4.2,2.2,1),mgp=c(2.3,0.6,0),col.axis=INK,col.lab=INK)
  for(ds in names(INFILE)) for(side in c('high','low')) {
    plot(NA,xlim=c(0.08,0.32),ylim=c(0,1),xaxt='n',las=1,xlab='Priority fraction of study-area cells',
      ylab='Jaccard',main=sprintf('%s | %s priority',sub('_','-',ds),side),font.main=1,col.main=INK,cex.main=0.95)
    axis(1,at=FRACTIONS,labels=paste0(100*FRACTIONS,'%'))
    abline(h=seq(0,1,0.2),col=GRID,lwd=0.6)
    lines(FRACTIONS,FRACTIONS/(2-FRACTIONS),lty=3,col='gray45',lwd=1.5)
    for(k in seq_along(PAIRS)) {
      z <- pl[pl$dataset==ds & pl$priority==side & pl$level_a==PAIRS[[k]][1] & pl$level_b==PAIRS[[k]][2],]
      lines(z$fraction,z$Jaccard,type='b',pch=c(16,17,15)[k],col=PAIR_COL[k],lwd=2)
    }
  }
  for(per in PERIODS) {
    par(mar=c(0,0,0,0)); plot.new()
    ds_lab <- paste0(per,'_',c('TUB','AFB'))
    legend('center',bty='n',cex=0.72,text.col=INK,title=paste(per,'pairs (TUB; AFB)'),
      legend=c(vapply(seq_along(PAIRS),function(k) sprintf('%s vs %s: %s; %s',lvlab(PAIRS[[k]][1]),lvlab(PAIRS[[k]][2]),
        paste(lab(ds_lab[1],model_of(ds_lab[1],PAIRS[[k]][1])),lab(ds_lab[1],model_of(ds_lab[1],PAIRS[[k]][2])),sep=' vs '),
        paste(lab(ds_lab[2],model_of(ds_lab[2],PAIRS[[k]][1])),lab(ds_lab[2],model_of(ds_lab[2],PAIRS[[k]][2])),sep=' vs ')),''),
        'Independent maps'),col=c(PAIR_COL,'gray45'),pch=c(16,17,15,NA),lty=c(1,1,1,3),lwd=c(2,2,2,1.5))
  }
}
png(file.path(FIG,'FIG_O3_JACCARD_BETWEEN_LEVELS.png'),width=2800,height=3600,res=280)
fig_between(); invisible(dev.off())

# Overlap of the top-20% (high) or bottom-20% (low) classes: TUB only, AFB only, both.
OVL_COL <- c('#e9e9e6','#2a78d6','#eb6834','#7b2a9e')   # Both = purple (user, 2026-12-03; green 2026-11-21 clashed with the hypsometric tint of Figure 4)
# 100 m elevation contours (the user, 2026-12-28): DEC composite dem band, 3 x 3 mean, on the map grid, within the mapped cells.
MAP1 <- rast(file.path(MAPS,list.files(MAPS,'_TUB_.*[.]tif$')[1]))[['raw']]
DEM_C <- mask(focal(project(rast('raster/2019_dec_Composite.tif')[['dem']],MAP1,method='bilinear'),3,mean,na.rm=TRUE),MAP1)   # study area only: these maps have no background outside it
CONT <- as.contour(DEM_C,levels=seq(100*ceiling(global(DEM_C,'min',na.rm=TRUE)[[1]]/100),100*floor(global(DEM_C,'max',na.rm=TRUE)[[1]]/100),100))
fig_overlap <- function(per,side='high') {
  word <- if(side=='high') 'top' else 'bottom'
  par(mfrow=c(1,3),mar=c(1,1,4.6,1),oma=c(3,0,1.5,0),col.main=INK)
  tmpl <- rast(file.path(MAPS,sprintf('%s_TUB_%s.tif',per,model_of(paste0(per,'_TUB'),'Overfitted'))))[['raw']]
  for(level in LEVELS_MAIN) {
    m <- maps_raw[[paste(per,level)]]
    hi <- lapply(m$v,function(x) if(side=='high') x>=quantile(x[m$ok],0.8,names=FALSE)
      else x<=quantile(x[m$ok],0.2,names=FALSE))
    cls <- rep(NA_integer_,length(m$ok))
    cls[m$ok] <- 1L+hi$TUB[m$ok]+2L*hi$AFB[m$ok]
    r <- tmpl; values(r) <- cls
    plot(r,col=OVL_COL,breaks=0.5:4.5,legend=FALSE,axes=FALSE,box=FALSE,mar=NA)
    lines(CONT,col=adjustcolor('grey15',0.6),lwd=0.5)   # 100 m contours (user, 2026-12-28)
    j <- pj$Jaccard[pj$period==per & pj$level==level & pj$priority==side & pj$fraction==0.2]
    title(main=sprintf('%s (J = %.2f)\nTUB: %s\nAFB: %s',lvlab(level),j,lab(paste0(per,'_TUB'),m$ids[['TUB']]),
      lab(paste0(per,'_AFB'),m$ids[['AFB']])),font.main=1,cex.main=0.8)
  }
  par(fig=c(0,1,0,1),oma=c(0,0,0,0),mar=c(0,0,0,0),new=TRUE)
  plot(0,0,type='n',bty='n',xaxt='n',yaxt='n')
  legend('bottom',horiz=TRUE,bty='n',fill=OVL_COL,border=NA,cex=0.9,text.col=INK,
    legend=c('Neither',sprintf('TUB %s 20%% only',word),sprintf('AFB %s 20%% only',word),'Both'))
  mtext(sprintf('Objective 3 | %s | overlap of the %s-20%% cells of the TUB and AFB maps',per,word),
    side=3,line=-1.5,outer=TRUE,col=INK)
}
for(per in PERIODS) {
  png(file.path(FIG,sprintf('FIG_O3_PRIORITY_OVERLAP_%s.png',per)),width=3300,height=1350,res=250)
  fig_overlap(per,'high'); invisible(dev.off())
  png(file.path(FIG,sprintf('FIG_O3_PRIORITY_OVERLAP_LOW_%s.png',per)),width=3300,height=1350,res=250)
  fig_overlap(per,'low'); invisible(dev.off())
}

# Bias sensitivity: area of the fixed-threshold classes (20%), raw vs calibrated.
fig_bias <- function() {
  par(mfrow=c(2,2),mar=c(5.5,4.4,2.4,1),mgp=c(2.6,0.6,0),col.axis=INK,col.lab=INK)
  for(per in PERIODS) for(side in c('high','low')) {
    z <- bs[bs$period==per & bs$priority==side & bs$fraction==0.2 & bs$level %in% LEVELS_MAIN,]
    z <- z[match(LEVELS_MAIN,z$level),]
    m <- rbind(z$TUB_area_raw,z$TUB_area_calibrated,z$AFB_area_raw,z$AFB_area_calibrated)
    yl <- c(0,max(0.25,max(m)*1.15))
    b <- barplot(m,beside=TRUE,names.arg=lvlab(LEVELS_MAIN),col=c('#2a78d6','#a9c7ef','#eb6834','#f5c2a8'),
      border='white',ylim=yl,las=1,ylab='Fraction of study-area cells',
      main=sprintf('%s | %s class (observed %s 20%% cut point)',per,side,if(side=='high') 'top' else 'bottom'),
      font.main=1,col.main=INK,cex.main=0.95)
    abline(h=0.2,lty=3,col='gray40')
    if(per=='DEC' && side=='high') legend('topright',bty='n',cex=0.75,text.col=INK,border=NA,
      fill=c('#2a78d6','#a9c7ef','#eb6834','#f5c2a8'),
      legend=c('TUB raw','TUB calibrated','AFB raw','AFB calibrated'))
  }
}
png(file.path(FIG,'FIG_O3_BIAS_SENSITIVITY.png'),width=2800,height=2300,res=280)
fig_bias(); invisible(dev.off())

cat('\n===== JACCARD TUB vs AFB, top/bottom 20% (raw maps) =====\n')
print(pj[pj$fraction==0.2,c('period','level','TUB_config','AFB_config','priority','Jaccard')],row.names=FALSE,digits=3)
cat('\n===== JACCARD BETWEEN LEVELS, top/bottom 20% (raw maps) =====\n')
print(pl[pl$fraction==0.2,c('dataset','level_a','level_b','config_a','config_b','priority','Jaccard')],row.names=FALSE,digits=3)
cat('\n===== BIAS SENSITIVITY, fixed 20% cut points =====\n')
print(bs[bs$fraction==0.2,c('period','level','priority','TUB_area_raw','TUB_area_calibrated',
  'AFB_area_raw','AFB_area_calibrated','Jaccard_TUB_AFB_raw','Jaccard_TUB_AFB_calibrated')],row.names=FALSE,digits=3)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 3 STEP 3
############################################################
