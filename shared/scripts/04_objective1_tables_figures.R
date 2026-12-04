############################################################
# SHARED | OBJECTIVE 1 | TABLES AND FIGURES (4 datasets)
# CSU style - ASCII source for Windows RStudio
# Runs AFTER <DS>_Objective1.R of all four datasets; reads saved outputs only.
#  Tables : O1 AICc ranking, O2 group importance, O3 model-averaged
#           coefficients, O4 high VIF terms (VIF > 10), O5 residual Moran's I
#  Figures: O1 Akaike weights, O2 model-averaged coefficients, O3 group importance
# Date: 2026-10-21  Version: O2T (16 candidates with forest stand F, plan v3)
############################################################
cat('\nRUNNING 04_objective1_tables_figures.R | Version O2T\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))

# SECTION 1. Settings and inputs.
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),
  label=c('DEC-TUB','JUN-TUB','DEC-AFB','JUN-AFB'),period=c('DEC','JUN','DEC','JUN'),
  target=c('TUB','TUB','AFB','AFB'),stringsAsFactors=FALSE)
OUT <- 'output/OBJECTIVE1_TABLES_FIGURES'
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,'figures')
dir.create(TAB,recursive=TRUE,showWarnings=FALSE); dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
INK <- '#3d3d3a'; GRID <- 'gray85'
GROUP_COL <- c(TOPO='#3d3d3a',S2='#2a78d6',S1='#eb6834',IND='#1baf7a',F='#eda100')
path_of <- function(ds,f) file.path('..',ds,'output',paste0('OBJECTIVE1_',ds),f)
need <- c('AICC_MODEL_SELECTION.csv','GROUP_IMPORTANCE.csv','MODEL_AVERAGED_COEFFICIENTS.csv',
  'CANDIDATE_MODEL_VIF.csv','RESIDUAL_MORAN.csv')
for(ds in DS$dataset) for(f in need) if(!file.exists(path_of(ds,f))) stop(paste('Missing',path_of(ds,f)))
stack <- function(f) do.call(rbind,lapply(seq_len(nrow(DS)),function(i)
  cbind(dataset=DS$dataset[i],period=DS$period[i],target=DS$target[i],
        read.csv(path_of(DS$dataset[i],f),stringsAsFactors=FALSE),stringsAsFactors=FALSE)))
aicc <- stack('AICC_MODEL_SELECTION.csv'); gi <- stack('GROUP_IMPORTANCE.csv')
ma <- stack('MODEL_AVERAGED_COEFFICIENTS.csv'); vif <- stack('CANDIDATE_MODEL_VIF.csv')
mor <- stack('RESIDUAL_MORAN.csv')

# SECTION 2. Tables.
write.csv(aicc,file.path(TAB,'TABLE_O1_AICC_RANKING.csv'),row.names=FALSE)
giw <- reshape(gi[,c('dataset','group','sum_of_weights')],idvar='group',timevar='dataset',direction='wide')
names(giw) <- sub('sum_of_weights.','',names(giw),fixed=TRUE)
write.csv(giw,file.path(TAB,'TABLE_O2_GROUP_IMPORTANCE.csv'),row.names=FALSE)
write.csv(ma,file.path(TAB,'TABLE_O3_MODEL_AVERAGED_COEFFICIENTS.csv'),row.names=FALSE)
write.csv(vif[vif$VIF>10,],file.path(TAB,'TABLE_O4_HIGH_VIF_TERMS.csv'),row.names=FALSE)
write.csv(mor,file.path(TAB,'TABLE_O5_RESIDUAL_MORAN.csv'),row.names=FALSE)

# SECTION 3. Figures.
save_fig <- function(name,w,h,fun) {
  png(file.path(FIG,paste0(name,'.png')),width=w*300,height=h*300,res=300); fun(); invisible(dev.off())
  pdf(file.path(FIG,paste0(name,'.pdf')),width=w,height=h); fun(); invisible(dev.off())
}
CAND_ORDER <- unique(aicc$model[order(as.integer(sub('^C','',aicc$candidate_id)))])
fig_weights <- function() {
  par(mfrow=c(2,2),mar=c(3.8,13,2.2,1),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK)
  for(i in seq_len(nrow(DS))) {
    z <- aicc[aicc$dataset==DS$dataset[i],]; z <- z[match(rev(CAND_ORDER),z$model),]
    b <- barplot(z$weight,horiz=TRUE,names.arg=z$model,las=1,col='#2a78d6',border='white',
      xlim=c(0,1),xlab='Akaike weight',cex.names=0.7,main=DS$label[i],font.main=1,col.main=INK)
    abline(v=seq(0,1,0.2),col=GRID,lwd=0.6)
    barplot(z$weight,horiz=TRUE,col='#2a78d6',border='white',add=TRUE,axes=FALSE,names.arg=rep('',nrow(z)))
    text(z$weight,b,sprintf(' %.2f',z$weight),pos=4,cex=0.6,col=INK,xpd=NA)
  }
}
save_fig('FIG_O1_AKAIKE_WEIGHTS',10,9.5,fig_weights)
fig_coef <- function() {
  par(mfrow=c(2,2),mar=c(4,6.2,2.2,1),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK)
  for(i in seq_len(nrow(DS))) {
    m <- ma[ma$dataset==DS$dataset[i],]; m <- m[nrow(m):1,]; y <- seq_len(nrow(m))
    xl <- range(c(m$full_CI_low,m$full_CI_high,0))
    plot(m$full_estimate,y,xlim=xl,ylim=c(0.5,nrow(m)+0.5),yaxt='n',pch=16,col=GROUP_COL[m$group],
      xlab='kg/ha per SD (full average, 95% CI)',ylab='',main=DS$label[i],font.main=1,col.main=INK)
    abline(v=0,lty=2,col='gray50')
    segments(m$full_CI_low,y,m$full_CI_high,y,col=GROUP_COL[m$group],lwd=2)
    axis(2,at=y,labels=m$term,las=1,cex.axis=0.7)
  }
}
save_fig('FIG_O2_MODEL_AVERAGED_COEFFICIENTS',10,9,fig_coef)
fig_gi <- function() {
  par(mar=c(3.2,4.8,1,1),mgp=c(2.6,0.7,0),col.axis=INK,col.lab=INK)
  g <- c('S2','S1','IND','F')
  m <- sapply(DS$dataset,function(ds) gi$sum_of_weights[gi$dataset==ds][match(g,gi$group[gi$dataset==ds])])
  barplot(m,beside=TRUE,col=GROUP_COL[g],border='white',ylim=c(0,1.1),names.arg=DS$label,las=1,
    ylab='Group importance (sum of Akaike weights)',space=c(0.15,1.2))
  abline(h=seq(0,1,0.2),col=GRID,lwd=0.6)
  barplot(m,beside=TRUE,col=GROUP_COL[g],border='white',add=TRUE,axes=FALSE,names.arg=rep('',4),space=c(0.15,1.2))
  legend('topright',legend=c('S2 Sentinel-2 bands','S1 Sentinel-1 SAR','IND indices','F forest stand'),fill=GROUP_COL[g],
    border='white',bty='n',cex=0.8,text.col=INK)
}
save_fig('FIG_O3_GROUP_IMPORTANCE',9,4.8,fig_gi)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 1 TABLES AND FIGURES
############################################################
