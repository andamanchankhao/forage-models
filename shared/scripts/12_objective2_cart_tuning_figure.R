############################################################
# SHARED | OBJECTIVE 2 | CART TUNING FIGURE (manuscript Figure 3)
# CSU style - ASCII source for Windows RStudio
# Runs AFTER Module A of all four datasets; reads saved outputs only, fits nothing.
# Drawn after the advisor's dissertation (Pongpattananurak 2008, Figures 2-6):
# tree size (maximum terminal nodes) on the x axis, one line per minsize
# (rpart minbucket), panels for the G statistic and MSEP. The SMSE and
# coverage panels of the dissertation have no counterpart here (no model-based
# variance). Values come from Module A (repeated 10-fold CV x 5 on all plots),
# so they show the tuning landscape, not nested (validated) accuracy.
# Rows: DEC-TUB, JUN-TUB, DEC-AFB, JUN-AFB. Columns: G and MSEP for
# GLM-TOPO + CART (M3).
# Date: 2026-10-23  Version: F2 (plan v4: one CART pipeline, M3, and Module A
# repeated 10-fold x 30; F1 2026-10-23 had M4 and M6)
############################################################
cat('\nRUNNING 12_objective2_cart_tuning_figure.R | Version F2\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))

# SECTION 1. Settings and inputs.
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),
  label=c('DEC-TUB','JUN-TUB','DEC-AFB','JUN-AFB'),stringsAsFactors=FALSE)
CART <- c(M3='M1')                             # CART pipeline -> its GLM baseline
FIG <- 'output/OBJECTIVE2_TABLES_FIGURES/figures_names'
dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
reg <- read.csv('model_definitions.csv',stringsAsFactors=FALSE)
NAME <- setNames(reg$model,reg$model_id)
MINSIZE <- c(3,5,7,10,15)
# Black and grey line styles, one per minsize, as in the dissertation.
LTY <- c(1,2,3,4,5); PCH <- c(15,16,17,18,1)
COL <- c('black','gray25','gray40','gray55','gray70')
INK <- '#3d3d3a'
path_of <- function(ds,f) file.path('..',ds,'output',paste0('MODULE_A_',ds),f)
grid <- lapply(DS$dataset,function(ds) {
  x <- read.csv(path_of(ds,'TABLE_S1_CART_TUNING.csv'),stringsAsFactors=FALSE)
  if(!all(names(CART) %in% x$model)) stop(paste(ds,': CART tuning rows missing'))
  if(!setequal(x$minbucket,MINSIZE)) stop(paste(ds,': minbucket grid differs from',paste(MINSIZE,collapse='/')))
  x })
names(grid) <- DS$dataset
ref <- lapply(DS$dataset,function(ds) read.csv(path_of(ds,'REFERENCE_PIPELINES_CV.csv'),stringsAsFactors=FALSE))
names(ref) <- DS$dataset

# SECTION 2. Figure.
# MSEP is drawn in 10^3 kg2 ha-2 so that the tick labels stay short.
panel <- function(ds,m,metric,ylab) {
  z <- grid[[ds]][grid[[ds]]$model==m,]
  r <- ref[[ds]][ref[[ds]]$model==CART[[m]],]
  y <- if(metric=='G') z$CV_G else z$mean_CV_MSEP/1000
  yr <- if(metric=='G') r$CV_G else r$mean_CV_MSEP/1000
  xs <- sort(unique(z$max_terminal_nodes))
  plot(NA,xlim=range(xs),ylim=range(c(y,yr)),xaxt='n',las=1,xlab='Tree size (terminal nodes)',
       ylab=ylab,bty='l',cex.axis=0.75,cex.lab=0.8)
  axis(1,at=xs,cex.axis=0.75)
  abline(h=yr,col='gray60',lty=3)
  for(k in seq_along(MINSIZE)) {
    s <- z[z$minbucket==MINSIZE[k],]; s <- s[order(s$max_terminal_nodes),]
    yy <- if(metric=='G') s$CV_G else s$mean_CV_MSEP/1000
    lines(s$max_terminal_nodes,yy,lty=LTY[k],col=COL[k],lwd=1.3)
    points(s$max_terminal_nodes,yy,pch=PCH[k],col=COL[k],cex=0.6)
  }
  sel <- z[z$selected,]
  points(sel$max_terminal_nodes,if(metric=='G') sel$CV_G else sel$mean_CV_MSEP/1000,cex=1.8,lwd=1.2)
}
draw <- function() {
  layout(rbind(matrix(1:8,4,2,byrow=TRUE),9),heights=c(rep(1,4),0.32))
  par(mar=c(3.3,4,0.8,0.6),oma=c(0,2,3.2,0),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK,fg=INK)
  for(i in seq_len(nrow(DS))) {
    ds <- DS$dataset[i]
    for(m in names(CART)) {
      panel(ds,m,'G','G statistic')
      panel(ds,m,'MSEP',expression('MSEP (10'^3*' kg'^2*' ha'^-2*')'))
    }
    mtext(DS$label[i],side=2,outer=TRUE,line=0.4,at=1-(i-0.5)/4.32,cex=0.75,font=2,col=INK)
  }
  for(j in seq_along(CART)) {
    mtext(NAME[[names(CART)[j]]],side=3,outer=TRUE,line=1.7,at=(j-0.5)/length(CART),cex=0.75,font=2,col=INK)
    mtext(c('G','MSEP'),side=3,outer=TRUE,line=0.4,at=(2*j-c(1.5,0.5))/(2*length(CART)),cex=0.68,col=INK)
  }
  par(mar=c(0,0,0,0)); plot.new()
  legend('center',legend=c(paste('minsize',MINSIZE),'GLM baseline','selected'),ncol=4,bty='n',
    lty=c(LTY,3,NA),pch=c(PCH,NA,1),col=c(COL,'gray60','black'),pt.cex=c(rep(0.6,5),NA,1.8),
    lwd=c(rep(1.3,5),1,1.2),cex=0.8,text.col=INK)
}
for(dev in c('png','pdf')) {
  f <- file.path(FIG,paste0('FIG_O2_CART_TUNING_G_MSEP.',dev))
  if(dev=='png') png(f,width=5.2*300,height=8.6*300,res=300) else pdf(f,width=5.2,height=8.6)
  draw(); invisible(dev.off())
  cat('Wrote',normalizePath(f),'\n')
}
############################################################
# END CART TUNING FIGURE
############################################################
