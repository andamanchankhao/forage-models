############################################################
# SHARED | OBJECTIVE 2 | TABLES AND FIGURES (README sections 8-9)
# CSU style - ASCII source for Windows RStudio
# Runs AFTER Modules A, B and C of all four datasets.
# Reads only saved outputs; fits no model. Combines DEC/JUN x TUB/AFB.
#  Tables : 1 nested-CV performance, 2 model structure and tuning,
#           3 conditional bias, S1 CART grid, S2 RF grid,
#           S3 outer-fold selections, S4 paired errors, S5 full vs CV
#  Figures: 1 nested-CV RMSEP (and G), 2 OOF observed vs predicted,
#           3 conditional bias, S1 CART curves, S2 RF heatmaps,
#           S3 OOF residuals, S4 training vs nested-CV R2
# --names: figures label models by full name (manuscript; written to figures_names/),
# the default labels them M1-M4 (Thai report).
# Date: 2026-10-23  Version: T6 (plan v4: four models M1 GLM-TOPO, M2 GLM-TOP-RANKED,
# M3 GLM-TOPO + CART, M4 GLM-TOPO + RF; outer x 30. T5 2026-10-23 M3 group "T" no longer
# shown as TRUE; T4 2026-10-22 --names; T3 2026-10-21 plan v3 M1-M7; T1 2026-10-20 M1-M5)
############################################################
cat('\nRUNNING 01_objective2_tables_figures.R | Version T6\n')
# Working directory: the project root Forage_Models_ModuleABC-201026/ (the folder
# holding Forage_Models_ModuleABC.Rproj); the script works inside shared/.
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))

# SECTION 1. Settings.
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),
  period=c('DEC','JUN','DEC','JUN'),target=c('TUB','TUB','AFB','AFB'),
  stringsAsFactors=FALSE)
MODEL_IDS <- paste0('M',1:4)
# Categorical palette (validated: CVD and normal-vision checks pass), slots 1, 2, 3
# and 7, with a distinct symbol per model.
MODEL_COL <- c(M1='#2a78d6',M2='#eb6834',M3='#1baf7a',M4='#6250d6')
MODEL_PCH <- c(M1=16,M2=17,M3=15,M4=18)
CART_IDS <- 'M3'; RF_IDS <- 'M4'
INK <- '#3d3d3a'; GRID <- 'gray85'
OUT <- 'output/OBJECTIVE2_TABLES_FIGURES'
NAMES_MODE <- '--names' %in% commandArgs(trailingOnly=TRUE)
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,if(NAMES_MODE) 'figures_names' else 'figures')
dir.create(TAB,recursive=TRUE,showWarnings=FALSE)
dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
cand <- read.csv('objective1_candidate_models.csv',stringsAsFactors=FALSE)
reg <- read.csv('model_definitions.csv',stringsAsFactors=FALSE)
MODEL_NAMES <- setNames(reg$model,reg$model_id)
# Model label in figures: the code (M1) or, with --names, the full name.
lab <- function(id) if(NAMES_MODE) unname(MODEL_NAMES[id]) else id
lab_long <- function(id) if(NAMES_MODE) unname(MODEL_NAMES[id]) else paste(id,MODEL_NAMES[id])
AXIS_LAS <- if(NAMES_MODE) 2 else 1; AXIS_CEX <- if(NAMES_MODE) 0.62 else 1
BOTTOM <- if(NAMES_MODE) 7.6 else 3.2

# SECTION 2. Read every dataset's saved outputs (stop if any is missing).
path_of <- function(ds,module,file) {
  dir <- switch(module,A=paste0('MODULE_A_',ds),B='MODULE_B_NESTED_CV',
                C=paste0('MODULE_C_FINAL_',ds))
  file.path('..',ds,'output',dir,file)
}
need <- list(A=c('TABLE_S1_CART_TUNING.csv','TABLE_S2_RF_TUNING.csv',
                 'REFERENCE_PIPELINES_CV.csv','BEST_TUNING_PARAMETERS.csv'),
  B=c('NESTED_CV_MODEL_STATISTICS.csv','NESTED_CV_STATISTICS_BY_REPETITION.csv',
      'NESTED_CV_CONDITIONAL_BIAS.csv','SELECTED_INNER_PARAMETERS_BY_OUTER_FOLD.csv',
      'PAIRED_MODEL_ERRORS_BY_PLOT.csv','OUTER_OOF_PREDICTIONS.csv','AUDIT_CHECKS.csv'),
  C=c('TABLE_S5_FULLDATA_VS_NESTED_CV.csv','MODEL_FORMULAS.csv','FINAL_MODEL_PARAMETERS.csv'))
for(ds in DS$dataset) for(m in names(need)) for(f in need[[m]])
  if(!file.exists(path_of(ds,m,f))) stop(paste('Missing',path_of(ds,m,f)))
rd <- function(ds,module,file) read.csv(path_of(ds,module,file),stringsAsFactors=FALSE)
with_keys <- function(x,i) cbind(dataset=DS$dataset[i],period=DS$period[i],
  target=DS$target[i],x,stringsAsFactors=FALSE)
stack <- function(module,file) do.call(rbind,lapply(seq_len(nrow(DS)),function(i)
  with_keys(rd(DS$dataset[i],module,file),i)))
for(ds in DS$dataset) {
  a <- rd(ds,'B','AUDIT_CHECKS.csv')
  if(!all(a$pass %in% c(TRUE,NA)) || !all(a$pass[1:8] %in% TRUE))
    stop(paste(ds,': Module B audits not all TRUE (smoke run?)'))
}
stat <- stack('B','NESTED_CV_MODEL_STATISTICS.csv')
by_rep <- stack('B','NESTED_CV_STATISTICS_BY_REPETITION.csv')
cbias <- stack('B','NESTED_CV_CONDITIONAL_BIAS.csv')
pars <- stack('B','SELECTED_INNER_PARAMETERS_BY_OUTER_FOLD.csv')
# read.csv reads a column holding only the group code "T" (JUN_AFB) as logical TRUE.
pars$M2_groups[pars$M2_groups=='TRUE'] <- 'T'
oof <- stack('B','OUTER_OOF_PREDICTIONS.csv')
s5 <- stack('C','TABLE_S5_FULLDATA_VS_NESTED_CV.csv')
cat('PASS: all four datasets have complete Module A/B/C outputs and passed audits.\n')

# SECTION 3. Table 1 - nested-CV performance (Module B).
t1 <- stat[,c('dataset','period','target','model_id','model','n_plots',
  'outer_repetitions','n_predictions','CV_RMSEP','RMSEP_rep_SD','CV_MAEP',
  'MAEP_rep_SD','CV_R2','R2_rep_SD','CV_G','G_rep_SD','CV_Bias','Bias_rep_SD',
  'Calibration_intercept','Calibration_slope','Calibration_slope_rep_SD',
  'RMSEP_change_vs_M1_pct')]
t1$lowest_RMSEP_in_dataset <- ave(t1$CV_RMSEP,t1$dataset,FUN=function(v) v==min(v))==1
write.csv(t1,file.path(TAB,'TABLE_1_NESTED_CV_PERFORMANCE.csv'),row.names=FALSE)
pm <- function(m,s,d) sprintf(paste0('%.',d,'f (%.',d,'f)'),m,s)
t1f <- data.frame(Period=t1$period,Target=t1$target,Model=paste(t1$model_id,t1$model),
  RMSEP=pm(t1$CV_RMSEP,t1$RMSEP_rep_SD,ifelse(t1$target=='TUB',1,2)),
  MAEP=pm(t1$CV_MAEP,t1$MAEP_rep_SD,ifelse(t1$target=='TUB',1,2)),
  CV_R2=pm(t1$CV_R2,t1$R2_rep_SD,3),G=pm(t1$CV_G,t1$G_rep_SD,3),
  Bias=pm(t1$CV_Bias,t1$Bias_rep_SD,ifelse(t1$target=='TUB',1,2)),
  Calibration_slope=sprintf('%.2f',t1$Calibration_slope),
  RMSEP_vs_M1=sprintf('%+.1f%%',t1$RMSEP_change_vs_M1_pct),
  stringsAsFactors=FALSE)
names(t1f)[4:8] <- c('RMSEP kg/ha (SD)','MAEP kg/ha (SD)','CV-R2 (SD)','G (SD)','Bias obs-pred (SD)')
write.csv(t1f,file.path(TAB,'TABLE_1_NESTED_CV_PERFORMANCE_FORMATTED.csv'),row.names=FALSE)

# SECTION 4. Table 2 - model structure and tuning (Modules A, B, C).
freq_str <- function(v) {
  t <- sort(table(v),decreasing=TRUE)
  paste0(names(t),' (',as.integer(t),'/',length(v),')',collapse='; ')
}
t2 <- list()
for(i in seq_len(nrow(DS))) {
  ds <- DS$dataset[i]
  fo <- rd(ds,'C','MODEL_FORMULAS.csv')
  fp <- rd(ds,'C','FINAL_MODEL_PARAMETERS.csv')
  pv <- setNames(fp$value,fp$parameter)
  p <- pars[pars$dataset==ds,]
  m2_groups <- cand$groups[cand$candidate_id==pv[['M2_full_data_candidate']]]
  full_setting <- c(M1='none',M2=paste0('full-data AICc winner: ',m2_groups,' (reference only)'))
  nested <- c(M1='none',M2=freq_str(p$M2_groups))
  for(id in CART_IDS) {
    full_setting[[id]] <- sprintf('Module A: minbucket %s, max terminal nodes %s (realized %s)',
      pv[[paste0(id,'_minbucket')]],pv[[paste0(id,'_max_terminal_nodes')]],pv[[paste0(id,'_realized_leaves')]])
    nested[[id]] <- paste('cap:',freq_str(p[[paste0(id,'_max_terminal_nodes')]]),
      '| minbucket:',freq_str(p[[paste0(id,'_minbucket')]]))
  }
  for(id in RF_IDS) {
    full_setting[[id]] <- sprintf('Module A: nodesize %s, mtry %s, ntree %s',
      pv[[paste0(id,'_nodesize')]],pv[[paste0(id,'_mtry')]],pv[['ntree']])
    nested[[id]] <- paste('mtry/nodesize:',freq_str(paste0(p[[paste0(id,'_mtry')]],'/',p[[paste0(id,'_nodesize')]])))
  }
  t2[[i]] <- with_keys(data.frame(model_id=fo$model_id,model=fo$model,
    glm_formula=fo$glm_formula,residual_learner=fo$residual_learner,
    residual_predictors=fo$residual_predictors,
    full_data_setting=full_setting[fo$model_id],
    nested_cv_selections_outer_folds=nested[fo$model_id],
    stringsAsFactors=FALSE),i)
}
write.csv(do.call(rbind,t2),file.path(TAB,'TABLE_2_MODEL_STRUCTURE_TUNING.csv'),row.names=FALSE)

# SECTION 5. Table 3 - conditional bias / upper tail (Module B).
write.csv(cbias,file.path(TAB,'TABLE_3_CONDITIONAL_BIAS_LONG.csv'),row.names=FALSE)
t3 <- list()
for(ds in DS$dataset) for(m in MODEL_IDS) {
  z <- cbias[cbias$dataset==ds & cbias$model_id==m,]
  g <- function(s,grp,col) z[[col]][z$scheme==s & z$observed_group==grp]
  row <- data.frame(dataset=ds,period=z$period[1],target=z$target[1],model_id=m,model=MODEL_NAMES[[m]])
  for(q in paste0('Q',1:5)) row[[paste0('Bias_',q)]] <- g('quintile',q,'Bias')
  row$Bias_Top20 <- g('top20','Top20','Bias'); row$RMSEP_Top20 <- g('top20','Top20','RMSEP')
  row$Bias_Lower80 <- g('top20','Lower80','Bias'); row$RMSEP_Lower80 <- g('top20','Lower80','RMSEP')
  for(tg in c('Low','Medium','High')) row[[paste0('Bias_tertile_',tg)]] <- g('tertile',tg,'Bias')
  t3[[length(t3)+1L]] <- row
}
write.csv(do.call(rbind,t3),file.path(TAB,'TABLE_3_CONDITIONAL_BIAS.csv'),row.names=FALSE)

# SECTION 6. Supplementary tables S1-S5.
s1 <- stack('A','TABLE_S1_CART_TUNING.csv'); s2 <- stack('A','TABLE_S2_RF_TUNING.csv')
write.csv(s1,file.path(TAB,'TABLE_S1_CART_TUNING.csv'),row.names=FALSE)
write.csv(s2,file.path(TAB,'TABLE_S2_RF_TUNING.csv'),row.names=FALSE)
write.csv(pars,file.path(TAB,'TABLE_S3_OUTER_FOLD_SELECTIONS.csv'),row.names=FALSE)
write.csv(stack('B','PAIRED_MODEL_ERRORS_BY_PLOT.csv'),
  file.path(TAB,'TABLE_S4_PAIRED_PREDICTION_ERRORS.csv'),row.names=FALSE)
write.csv(s5,file.path(TAB,'TABLE_S5_FULLDATA_VS_NESTED_CV.csv'),row.names=FALSE)

# SECTION 7. Figure helpers.
save_fig <- function(name,w,h,fun) {
  png(file.path(FIG,paste0(name,'.png')),width=w*300,height=h*300,res=300)
  fun(); invisible(dev.off())
  pdf(file.path(FIG,paste0(name,'.pdf')),width=w,height=h)
  fun(); invisible(dev.off())
}
panel_title <- function(i) paste(DS$period[i],DS$target[i])
legend_strip <- function(ncol,...) {
  par(mar=c(0,0,0,0)); plot.new()
  legend('center',ncol=ncol,bty='n',text.col=INK,x.intersp=0.8,...)
}
model_legend <- function() legend_strip(4,legend=lab_long(MODEL_IDS),
  col=MODEL_COL,pch=MODEL_PCH,lwd=2,cex=0.8)
layout_2x2 <- function() layout(matrix(c(1,2,3,4,5,5),ncol=2,byrow=TRUE),heights=c(1,1,0.2))
mean_oof <- aggregate(cbind(predicted,observed)~dataset+target+plot+model_id,data=oof,FUN=mean)
mean_oof$residual <- mean_oof$observed-mean_oof$predicted

# SECTION 8. Figure 1 - nested-CV RMSEP (and G) by model, dataset panels.
# Point = pooled nested-CV value; bar = +/- SD over the outer repetitions (100 in plan v5).
# Each panel has its own y-axis: models are compared within a dataset only.
fig_perf <- function(metric,sdcol,ylab,zero_line) function() {
  layout_2x2()
  for(i in seq_len(nrow(DS))) {
    par(mar=c(BOTTOM,4.6,2.4,1),mgp=c(2.6,0.7,0),col.axis=INK,col.lab=INK)
    z <- t1[t1$dataset==DS$dataset[i],]; z <- z[match(MODEL_IDS,z$model_id),]
    yl <- range(c(z[[metric]]-z[[sdcol]],z[[metric]]+z[[sdcol]],if(zero_line) 0))
    x <- seq_along(MODEL_IDS)
    plot(NA,xlim=c(0.5,4.5),ylim=yl,xaxt='n',las=1,xlab='',ylab=ylab,
         main=panel_title(i),col.main=INK,font.main=1,bty='l')
    abline(h=pretty(yl),col=GRID,lwd=0.6)
    abline(h=if(zero_line) 0 else z[[metric]][1],lty=2,col='gray45')
    axis(1,at=x,labels=lab(MODEL_IDS),las=AXIS_LAS,cex.axis=AXIS_CEX)
    arrows(x,z[[metric]]-z[[sdcol]],x,z[[metric]]+z[[sdcol]],angle=90,code=3,
           length=0.04,col=MODEL_COL[MODEL_IDS],lwd=2)
    points(x,z[[metric]],pch=MODEL_PCH[MODEL_IDS],col=MODEL_COL[MODEL_IDS],cex=1.5)
  }
  model_legend()
}
FIG_H <- if(NAMES_MODE) 8 else 6.4
save_fig('FIG_1_NESTED_CV_RMSEP',8,FIG_H,fig_perf('CV_RMSEP','RMSEP_rep_SD',
  'Nested-CV RMSEP (kg/ha)',FALSE))
save_fig('FIG_1_ALT_NESTED_CV_G',8,FIG_H,fig_perf('CV_G','G_rep_SD',
  'Nested-CV G (skill vs training mean)',TRUE))

# SECTION 9. Figure 2 / S3 - OOF observed vs predicted, OOF residuals.
# Mean OOF prediction per plot over the outer repetitions; same axes within target.
fig_grid <- function(residual) function() {
  par(mfrow=c(4,4),mar=c(3.4,3.6,2,0.6),oma=c(0,1.2,0,0),mgp=c(2.2,0.6,0),
      col.axis=INK,col.lab=INK,cex.axis=0.75)
  for(i in seq_len(nrow(DS))) {
    zt <- mean_oof[mean_oof$target==DS$target[i],]
    lim <- range(c(zt$observed,zt$predicted)); rl <- range(zt$residual)
    xr <- range(zt$predicted)
    for(m in MODEL_IDS) {
      z <- mean_oof[mean_oof$dataset==DS$dataset[i] & mean_oof$model_id==m,]
      if(residual) {
        plot(z$predicted,z$residual,xlim=xr,ylim=rl,pch=MODEL_PCH[[m]],col=MODEL_COL[[m]],
          cex=0.6,las=1,bty='l',xlab=paste('Mean OOF predicted',DS$target[i]),
          ylab='Obs - OOF pred',main=paste(panel_title(i),'|',lab(m)),font.main=1,cex.main=0.85)
        abline(h=0,lty=2,col='gray45')
        lines(stats::lowess(z$predicted,z$residual),col=INK,lwd=1.5)
      } else {
        plot(z$observed,z$predicted,xlim=lim,ylim=lim,pch=MODEL_PCH[[m]],col=MODEL_COL[[m]],
          cex=0.6,las=1,bty='l',xlab=paste('Observed',DS$target[i],'(kg/ha)'),
          ylab='Mean OOF predicted',main=paste(panel_title(i),'|',lab(m)),font.main=1,cex.main=0.85)
        abline(0,1,lty=2,col='gray45')
      }
    }
  }
}
save_fig('FIG_2_OOF_OBSERVED_VS_PREDICTED',11,11,fig_grid(FALSE))
save_fig('FIG_S3_OOF_RESIDUAL_VS_PREDICTED',11,11,fig_grid(TRUE))

# SECTION 10. Figure 3 - conditional bias by observed quintile.
fig_cbias <- function() {
  layout_2x2()
  for(i in seq_len(nrow(DS))) {
    par(mar=c(4.2,4.6,2.4,1),mgp=c(2.6,0.7,0),col.axis=INK,col.lab=INK)
    z <- cbias[cbias$dataset==DS$dataset[i] & cbias$scheme=='quintile',]
    zt <- cbias[cbias$target==DS$target[i] & cbias$scheme=='quintile',]
    yl <- range(c(zt$Bias,0))
    plot(NA,xlim=c(0.7,5.3),ylim=yl,xaxt='n',las=1,bty='l',
      xlab='Observed biomass quintile',ylab='Bias = observed - OOF predicted (kg/ha)',
      main=panel_title(i),font.main=1,col.main=INK)
    abline(h=pretty(yl),col=GRID,lwd=0.6); abline(h=0,lty=2,col='gray45')
    axis(1,at=1:5,labels=paste0('Q',1:5))
    for(k in seq_along(MODEL_IDS)) {
      m <- MODEL_IDS[k]; zm <- z[z$model_id==m,]
      zm <- zm[match(paste0('Q',1:5),zm$observed_group),]
      xx <- 1:5+(k-2.5)*0.06
      lines(xx,zm$Bias,col=MODEL_COL[[m]],lwd=2)
      points(xx,zm$Bias,pch=MODEL_PCH[[m]],col=MODEL_COL[[m]],cex=1.1)
    }
  }
  model_legend()
}
save_fig('FIG_3_CONDITIONAL_BIAS_QUINTILES',8,6.4,fig_cbias)

# SECTION 11. Figure S1 - CART tuning curves (Module A, repeated 10-fold x 100 in plan v5).
MB <- sort(unique(s1$minbucket))
MB_COL <- grDevices::hcl.colors(length(MB)+2,'Blues 3')[seq_along(MB)]  # one hue, dark to light
fig_s1 <- function(id) function() {
  layout_2x2()
  for(i in seq_len(nrow(DS))) {
    par(mar=c(4.2,4.6,2.4,1),mgp=c(2.6,0.7,0),col.axis=INK,col.lab=INK)
    ds <- DS$dataset[i]
    z <- s1[s1$dataset==ds & s1$model==id,]
    ref <- rd(ds,'A','REFERENCE_PIPELINES_CV.csv')
    r1 <- ref$pooled_CV_RMSEP[ref$model=='M1']
    yl <- range(c(z$pooled_CV_RMSEP,r1))
    caps <- sort(unique(z$max_terminal_nodes))
    plot(NA,xlim=range(caps),ylim=yl,xaxt='n',las=1,bty='l',
      xlab='Maximum terminal nodes',ylab='CV-RMSEP (kg/ha)',
      main=paste(panel_title(i),'|',lab_long(id)),font.main=1,col.main=INK,cex.main=0.9)
    axis(1,at=caps)
    abline(h=r1,lty=2,col='gray35',lwd=1.5)
    for(j in seq_along(MB)) {
      zz <- z[z$minbucket==MB[j],]; zz <- zz[order(zz$max_terminal_nodes),]
      lines(zz$max_terminal_nodes,zz$pooled_CV_RMSEP,col=MB_COL[j],lwd=2,lty=j)
      points(zz$max_terminal_nodes,zz$pooled_CV_RMSEP,col=MB_COL[j],pch=14+j,cex=0.8)
    }
    b <- z[z$selected %in% TRUE,]
    points(b$max_terminal_nodes,b$pooled_CV_RMSEP,pch=21,cex=2.2,col=INK,lwd=1.5)
  }
  legend_strip(3,legend=c(paste('minbucket',MB),lab_long('M1')),
    col=c(MB_COL,'gray35'),lty=c(seq_along(MB),2),
    pch=c(14+seq_along(MB),NA),lwd=2,cex=0.7)
}
save_fig('FIG_S1_CART_TUNING',8,6.4,fig_s1('M3'))

# SECTION 12. Figure S2 - RF tuning heatmaps (Module A); own colour scale per panel.
fig_s2 <- function(id) function() {
  par(mfrow=c(2,2),mar=c(4,4.4,3,1),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK)
  pal <- grDevices::hcl.colors(100,'Blues 3',rev=TRUE)       # light = low error
  for(i in seq_len(nrow(DS))) {
    z <- s2[s2$dataset==DS$dataset[i] & s2$model==id,]
    mm <- sort(unique(z$mtry)); nn <- sort(unique(z$nodesize))
    zl <- range(z$pooled_CV_RMSEP); if(diff(zl)<1e-10) zl <- zl+c(-0.5,0.5)
    plot(NA,xlim=c(0.5,length(mm)+0.5),ylim=c(0.5,length(nn)+0.5),xaxt='n',yaxt='n',
      xlab='mtry',ylab='nodesize',main=paste(panel_title(i),'|',lab_long(id)),
      font.main=1,col.main=INK,cex.main=0.9)
    axis(1,at=seq_along(mm),labels=mm); axis(2,at=seq_along(nn),labels=nn,las=1)
    for(r in seq_len(nrow(z))) {
      ci <- max(1L,min(100L,1L+as.integer(99*(z$pooled_CV_RMSEP[r]-zl[1])/diff(zl))))
      j <- match(z$mtry[r],mm); k <- match(z$nodesize[r],nn)
      rect(j-0.5,k-0.5,j+0.5,k+0.5,col=pal[ci],border='white')
      text(j,k,sprintf(if(DS$target[i]=='TUB') '%.1f' else '%.2f',z$pooled_CV_RMSEP[r]),
        cex=0.55,col=if(ci>60) 'white' else INK)
    }
    b <- z[z$selected %in% TRUE,]
    rect(match(b$mtry,mm)-0.48,match(b$nodesize,nn)-0.48,
         match(b$mtry,mm)+0.48,match(b$nodesize,nn)+0.48,border=INK,lwd=2.5)
  }
}
save_fig('FIG_S2_RF_TUNING',10,7,fig_s2('M4'))

# SECTION 13. Figure S4 - full-data (training) R2 vs nested-CV R2.
fig_s4 <- function() {
  layout_2x2()
  yl <- range(c(s5$Training_R2,s5$CV_R2,0))
  for(i in seq_len(nrow(DS))) {
    par(mar=c(BOTTOM,4.6,2.4,1),mgp=c(2.6,0.7,0),col.axis=INK,col.lab=INK)
    z <- s5[s5$dataset==DS$dataset[i],]; z <- z[match(MODEL_IDS,z$model_id),]
    x <- seq_along(MODEL_IDS)
    plot(NA,xlim=c(0.5,4.5),ylim=yl,xaxt='n',las=1,bty='l',xlab='',
      ylab=expression(R^2),main=panel_title(i),font.main=1,col.main=INK)
    abline(h=pretty(yl),col=GRID,lwd=0.6); abline(h=0,lty=2,col='gray45')
    axis(1,at=x,labels=lab(MODEL_IDS),las=AXIS_LAS,cex.axis=AXIS_CEX)
    segments(x,z$CV_R2,x,z$Training_R2,col=MODEL_COL[MODEL_IDS],lwd=2)
    points(x,z$Training_R2,pch=21,bg='white',col=MODEL_COL[MODEL_IDS],cex=1.5,lwd=2)
    points(x,z$CV_R2,pch=MODEL_PCH[MODEL_IDS],col=MODEL_COL[MODEL_IDS],cex=1.5)
  }
  legend_strip(2,legend=c('Open circle: full-data training fit (Module C)',
    'Filled symbol: nested-CV OOF (Module B)'),pch=c(21,16),col=INK,pt.bg='white',cex=0.75)
}
save_fig('FIG_S4_TRAINING_VS_NESTED_CV_R2',8,FIG_H,fig_s4)

# SECTION 13b. README-style summary figures (same forms as README Figures 2-4).
bar_axis <- function(yl) { abline(h=pretty(yl),col=GRID,lwd=0.6); abline(h=0,col=INK,lwd=1) }
fig_readme2 <- function() {
  par(mar=c(3.2,4.8,1,1),mgp=c(2.8,0.7,0),col.axis=INK,col.lab=INK)
  m <- sapply(DS$dataset,function(ds) t1$CV_R2[t1$dataset==ds][match(MODEL_IDS,t1$model_id[t1$dataset==ds])])
  s <- sapply(DS$dataset,function(ds) t1$R2_rep_SD[t1$dataset==ds][match(MODEL_IDS,t1$model_id[t1$dataset==ds])])
  yl <- range(c(m-s,m+s,0)); yl[2] <- yl[2]+diff(yl)*0.25
  x <- barplot(m,beside=TRUE,col=MODEL_COL,border='white',ylim=yl,names.arg=gsub('_','-',DS$dataset),
    las=1,ylab='Nested-CV R2',space=c(0.15,1.2))
  bar_axis(yl)
  barplot(m,beside=TRUE,col=MODEL_COL,border='white',add=TRUE,axes=FALSE,names.arg=rep('',4),space=c(0.15,1.2))
  arrows(x,m-s,x,m+s,angle=90,code=3,length=0.025,col=INK,lwd=1)
  legend('topleft',legend=lab_long(MODEL_IDS),fill=MODEL_COL,border='white',
    bty='n',ncol=4,cex=0.7,text.col=INK)
}
save_fig('FIG_README2_NESTED_CV_R2',10,4.8,fig_readme2)
fig_readme3 <- function() {
  par(mar=c(3.2,4.8,1,1),mgp=c(2.8,0.7,0),col.axis=INK,col.lab=INK)
  ids <- MODEL_IDS[-1]
  m <- sapply(DS$dataset,function(ds) t1$RMSEP_change_vs_M1_pct[t1$dataset==ds][match(ids,t1$model_id[t1$dataset==ds])])
  yl <- range(c(m,0)); yl[2] <- yl[2]+diff(yl)*0.3
  barplot(m,beside=TRUE,col=MODEL_COL[ids],border='white',ylim=yl,names.arg=gsub('_','-',DS$dataset),
    las=1,ylab='% change in nested-CV RMSEP vs M1 GLM-TOPO',space=c(0.15,1.2))
  bar_axis(yl)
  barplot(m,beside=TRUE,col=MODEL_COL[ids],border='white',add=TRUE,axes=FALSE,names.arg=rep('',4),space=c(0.15,1.2))
  legend('topleft',legend=lab_long(ids),fill=MODEL_COL[ids],border='white',
    bty='n',ncol=3,cex=0.7,text.col=INK)
}
save_fig('FIG_README3_RMSEP_CHANGE_VS_M1',10,4.8,fig_readme3)
fig_readme4 <- function() {
  par(mar=c(3.2,4.8,1,1),mgp=c(2.8,0.7,0),col.axis=INK,col.lab=INK)
  z4 <- s5[s5$model_id=='M4',]; z4 <- z4[match(DS$dataset,z4$dataset),]
  m <- rbind(z4$Training_R2,z4$CV_R2)
  yl <- range(c(m,0)); yl[2] <- yl[2]+diff(yl)*0.2
  cols <- c('#c9c9c4',MODEL_COL[['M4']])
  barplot(m,beside=TRUE,col=cols,border='white',ylim=yl,names.arg=gsub('_','-',DS$dataset),
    las=1,ylab='R2 of the residual-RF pipeline',space=c(0.15,1.2))
  bar_axis(yl)
  barplot(m,beside=TRUE,col=cols,border='white',add=TRUE,axes=FALSE,names.arg=rep('',4),space=c(0.15,1.2))
  legend('topright',legend=c(paste(lab('M4'),'full-data training R2'),paste(lab('M4'),'nested-CV R2')),
    fill=cols,border='white',bty='n',cex=0.75,ncol=2,text.col=INK)
}
save_fig('FIG_README4_RF_TRAINING_VS_NESTED_CV_R2',9,4.8,fig_readme4)

# SECTION 14. Index of outputs (README sections 8-9).
write.csv(data.frame(item=c('Table 1','Table 1 (formatted)','Table 2','Table 3','Table 3 (long)',
  'Table S1','Table S2','Table S3','Table S4','Table S5','Figure 1','Figure 1 (alt.)','Figure 2',
  'Figure 3','Figure S1 (M3)','Figure S2 (M4)','Figure S3','Figure S4'),
  file=c(file.path('tables',c('TABLE_1_NESTED_CV_PERFORMANCE.csv','TABLE_1_NESTED_CV_PERFORMANCE_FORMATTED.csv',
    'TABLE_2_MODEL_STRUCTURE_TUNING.csv','TABLE_3_CONDITIONAL_BIAS.csv','TABLE_3_CONDITIONAL_BIAS_LONG.csv',
    'TABLE_S1_CART_TUNING.csv','TABLE_S2_RF_TUNING.csv','TABLE_S3_OUTER_FOLD_SELECTIONS.csv',
    'TABLE_S4_PAIRED_PREDICTION_ERRORS.csv','TABLE_S5_FULLDATA_VS_NESTED_CV.csv')),
    file.path('figures',paste0(c('FIG_1_NESTED_CV_RMSEP','FIG_1_ALT_NESTED_CV_G',
    'FIG_2_OOF_OBSERVED_VS_PREDICTED','FIG_3_CONDITIONAL_BIAS_QUINTILES','FIG_S1_CART_TUNING',
    'FIG_S2_RF_TUNING',
    'FIG_S3_OOF_RESIDUAL_VS_PREDICTED','FIG_S4_TRAINING_VS_NESTED_CV_R2'),'.png'))),
  source=c('Module B','Module B','Modules A/B/C','Module B','Module B','Module A','Module A',
    'Module B','Module B','Modules B/C','Module B','Module B','Module B','Module B','Module A',
    'Module A','Module B','Modules B/C')),
  file.path(OUT,'OUTPUT_INDEX.csv'),row.names=FALSE)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END TABLES AND FIGURES
############################################################
