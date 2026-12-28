############################################################
# SHARED | OBJECTIVES 2-3 | MAIN TABLES AND FIGURES (v7)
# CSU style - ASCII source for Windows RStudio
# Version O23-1 | 2026-11-13 | the advisor's revision (Objective 2 and 3 recommendations), run on the
# user's command of 2026-11-13. Reads saved outputs only and fits nothing:
#   v5 Module B/C (nested CV, full data) and the v6 Objective 3 folder (levels, maps' Jaccard).
# Objective 3 main analysis = bottom 20% (the user, 2026-11-13: "เดิมเป็น 20% High-priority ให้เปลี่ยน
# เป็น low"); top 20% and 10/30% are kept as sensitivity tables. Level label "Optimal fitted" is
# written as "CV-selected" (advisor).
# Usage: Rscript shared/scripts/18_objective2_3_main_outputs.R --v5=<package root> --out=<dir>
############################################################
cat('\nRUNNING 18_objective2_3_main_outputs.R | Version O23-1\n')
args <- commandArgs(trailingOnly=TRUE)
arg_val <- function(key) { a <- grep(paste0('^--',key,'='),args,value=TRUE)
  if(!length(a)) stop(paste0('Give --',key,'=<dir>')); sub(paste0('^--',key,'='),'',a[1]) }
V5 <- normalizePath(arg_val('v5'),winslash='/',mustWork=TRUE); OUT <- arg_val('out')
O2 <- file.path(OUT,'OBJECTIVE2'); O3 <- file.path(OUT,'OBJECTIVE3')
for(p in c(O2,O3)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
DS <- c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB')
MODEL <- c(M1='GLM-TOPO',M2='GLM-TOP-RANKED',M3='GLM-TOPO + CART',M4='GLM-TOPO + RF')
LEV <- c('Overfitted','Optimal fitted','Underfitted'); LEVLAB <- c(Overfitted='Overfitted',`Optimal fitted`='CV-selected',Underfitted='Underfitted')
INK <- '#3d3d3a'; GRID <- 'gray88'

# SECTION 1. Objective 2: predictive performance against apparent fit.
nt <- read.csv(file.path(V5,'shared/output/OBJECTIVE2_TABLES_FIGURES/tables/TABLE_1_NESTED_CV_PERFORMANCE.csv'),stringsAsFactors=FALSE)
full <- do.call(rbind,lapply(DS,function(ds) { f <- read.csv(file.path(V5,ds,'output',paste0('MODULE_C_FINAL_',ds),
  'FULL_DATA_MODEL_STATISTICS.csv'),stringsAsFactors=FALSE); data.frame(dataset=ds,model_id=f$model_id,Full_R2=f$Training_R2) }))
m <- merge(nt,full,by=c('dataset','model_id')); m <- m[order(match(m$dataset,DS),m$model_id),]
main <- data.frame(dataset=m$dataset,model_id=m$model_id,model=MODEL[m$model_id],Full_R2=m$Full_R2,CV_R2=m$CV_R2,
  CV_R2_rep_SD=m$R2_rep_SD,CV_RMSEP=m$CV_RMSEP,CV_RMSEP_rep_SD=m$RMSEP_rep_SD,
  Delta_RMSEP_pct=m$RMSEP_change_vs_M1_pct,Optimism=m$Full_R2-m$CV_R2,row.names=NULL)
main$Best_Model <- ave(main$CV_RMSEP,main$dataset,FUN=function(x) x==min(x))==1
write.csv(main,file.path(O2,'OBJ2_PREDICTIVE_PERFORMANCE_MAIN.csv'),row.names=FALSE)
# Paired comparison with GLM-TOPO within each outer repetition (stability, not significance).
reps <- do.call(rbind,lapply(DS,function(ds) { r <- read.csv(file.path(V5,ds,'output/MODULE_B_NESTED_CV/NESTED_CV_STATISTICS_BY_REPETITION.csv'),stringsAsFactors=FALSE)
  w <- reshape(r[,c('model_id','outer_repetition','RMSEP')],idvar='outer_repetition',timevar='model_id',direction='wide')
  do.call(rbind,lapply(c('M2','M3','M4'),function(k) { d <- w[[paste0('RMSEP.',k)]]-w$RMSEP.M1
    data.frame(dataset=ds,model_id=k,model=MODEL[[k]],n_repetitions=length(d),mean_RMSEP_difference_vs_M1=mean(d),
      SD_difference=sd(d),n_repetitions_better_than_M1=sum(d<0)) })) }))
write.csv(reps,file.path(O2,'OBJ2_OUTER_REPETITION_COMPARISONS.csv'),row.names=FALSE)
cb <- read.csv(file.path(V5,'shared/output/OBJECTIVE2_TABLES_FIGURES/tables/TABLE_3_CONDITIONAL_BIAS.csv'),stringsAsFactors=FALSE)
write.csv(cb,file.path(O2,'OBJ2_CONDITIONAL_BIAS.csv'),row.names=FALSE)
write.csv(nt[,c('dataset','model_id','model','Calibration_intercept','Calibration_slope','Calibration_slope_rep_SD')],
  file.path(O2,'OBJ2_CALIBRATION.csv'),row.names=FALSE)
# Figure: apparent R2 against nested-CV R2 (dumbbell per model).
png(file.path(O2,'FIG_OBJ2_FULL_R2_vs_CV_R2.png'),width=3000,height=2500,res=300)
layout(rbind(matrix(1:4,2,2,byrow=TRUE),5),heights=c(1,1,0.16))
par(mar=c(3.2,4.4,2.4,1),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK)
for(ds in DS) { z <- main[main$dataset==ds,]; x <- seq_len(nrow(z))
  plot(NA,xlim=c(0.5,4.5),ylim=c(-0.1,1),xaxt='n',las=1,xlab='',ylab=expression(R^2),main=sub('_','-',ds),font.main=1,col.main=INK)
  abline(h=seq(0,1,0.2),col=GRID,lwd=0.6); abline(h=0,col='gray55',lwd=0.8)
  axis(1,at=x,labels=sub(' \\+ ','\n+ ',z$model),cex.axis=0.62,padj=0.4,tick=FALSE)
  segments(x,z$CV_R2,x,z$Full_R2,col='gray60',lwd=2)
  points(x,z$Full_R2,pch=21,bg='white',col='#2a78d6',cex=1.5,lwd=1.8); points(x,z$CV_R2,pch=19,col='#eb6834',cex=1.4) }
par(mar=c(0,0,0,0)); plot.new()
legend('center',horiz=TRUE,bty='n',legend=c('Full-data apparent R2','Nested-CV R2'),pch=c(21,19),pt.bg='white',col=c('#2a78d6','#eb6834'),pt.cex=1.4,text.col=INK)
invisible(dev.off())
file.copy(file.path(V5,'shared/output/OBJECTIVE2_TABLES_FIGURES/figures_names/FIG_1_NESTED_CV_RMSEP.png'),file.path(O2,'FIG_OBJ2_RMSEP.png'),overwrite=TRUE)

# SECTION 2. Objective 3: model-selection sensitivity (main = bottom 20%) and TUB-AFB agreement.
T6 <- file.path(V5,'shared/output/OBJECTIVE3_v6/tables')
jb <- read.csv(file.path(T6,'OBJ3_JACCARD_BETWEEN_LEVELS.csv'),stringsAsFactors=FALSE)
jp <- read.csv(file.path(T6,'OBJ3_JACCARD_PERCENTILE.csv'),stringsAsFactors=FALSE)
ob <- read.csv(file.path(T6,'OBJ3_OBSERVED_JACCARD_FRACTIONS.csv'),stringsAsFactors=FALSE)
lv <- read.csv(file.path(T6,'OBJ3_MODEL_LEVELS.csv'),stringsAsFactors=FALSE)
shared <- function(j) 200*j/(1+j)
PAIRS <- list(c('Overfitted','Optimal fitted'),c('Optimal fitted','Underfitted'),c('Overfitted','Underfitted'))
PLAB <- vapply(PAIRS,function(p) paste(LEVLAB[[p[1]]],'vs',LEVLAB[[p[2]]]),'')
jb$pair <- NA_character_
for(k in seq_along(PAIRS)) { a <- PAIRS[[k]]
  w <- (jb$level_a==a[1] & jb$level_b==a[2]) | (jb$level_a==a[2] & jb$level_b==a[1]); jb$pair[w] <- PLAB[k] }
if(anyNA(jb$pair)) stop('unmatched level pair')
jb$priority_class <- ifelse(jb$priority=='low','Bottom','Top')
sens <- data.frame(dataset=jb$dataset,pair=jb$pair,priority_class=jb$priority_class,fraction=jb$fraction,
  config_a=jb$config_a,config_b=jb$config_b,Jaccard=jb$Jaccard,Jaccard_if_independent=jb$fraction/(2-jb$fraction),
  shared_priority_pct=shared(jb$Jaccard))
sens <- sens[order(match(sens$dataset,DS),-(sens$priority_class=='Bottom'),match(sens$pair,PLAB),sens$fraction),]
write.csv(sens,file.path(O3,'OBJ3_MODEL_LEVEL_JACCARD_SENSITIVITY_10_20_30.csv'),row.names=FALSE)
s20 <- sens[abs(sens$fraction-0.2)<1e-9,]
write.csv(s20,file.path(O3,'OBJ3_MODEL_LEVEL_JACCARD_20pct.csv'),row.names=FALSE)
ta <- data.frame(period=jp$period,level=LEVLAB[jp$level],priority_class=ifelse(jp$priority=='low','Bottom','Top'),fraction=jp$fraction,
  TUB_config=jp$TUB_config,AFB_config=jp$AFB_config,Jaccard=jp$Jaccard,Jaccard_if_independent=jp$Jaccard_if_independent,
  shared_priority_pct=shared(jp$Jaccard))
obs <- data.frame(period=ob$period,level='Observed (119 plots)',priority_class=ifelse(ob$priority=='low','Bottom','Top'),
  fraction=ob$fraction,TUB_config=NA,AFB_config=NA,Jaccard=ob$Jaccard,Jaccard_if_independent=ob$Jaccard_if_independent,
  shared_priority_pct=shared(ob$Jaccard),CI_low=ob$CI_low,CI_high=ob$CI_high,permutation_p=ob$null_p_one_sided)
ta$CI_low <- NA; ta$CI_high <- NA; ta$permutation_p <- NA
ta <- rbind(ta,obs); ta <- ta[order(ta$period,-(ta$priority_class=='Bottom'),ta$fraction,match(ta$level,c(LEVLAB,'Observed (119 plots)'))),]
write.csv(ta,file.path(O3,'OBJ3_TUB_AFB_JACCARD.csv'),row.names=FALSE)
write.csv(rbind(data.frame(analysis='model-selection sensitivity',id=paste(s20$dataset,s20$pair),priority_class=s20$priority_class,
    Jaccard=s20$Jaccard,shared_priority_pct=s20$shared_priority_pct),
  with(ta[abs(ta$fraction-0.2)<1e-9,],data.frame(analysis='TUB-AFB agreement',id=paste(period,level),priority_class=priority_class,
    Jaccard=Jaccard,shared_priority_pct=shared_priority_pct))),file.path(O3,'OBJ3_SHARED_PRIORITY_PERCENT.csv'),row.names=FALSE)
# Figure: Jaccard among model-selection scenarios, bottom 20% (main) beside top 20%.
PCOL <- c('#6250d6','#1baf7a','#eb6834')
png(file.path(O3,'FIG_OBJ3_MODEL_SELECTION_JACCARD.png'),width=3000,height=2600,res=300)
layout(rbind(matrix(1:4,2,2,byrow=TRUE),5),heights=c(1,1,0.2))
par(mar=c(3,4.4,2.4,1),mgp=c(2.4,0.6,0),col.axis=INK,col.lab=INK)
for(ds in DS) { z <- s20[s20$dataset==ds,]
  M <- rbind(Bottom=z$Jaccard[z$priority_class=='Bottom'][match(PLAB,z$pair[z$priority_class=='Bottom'])],
             Top=z$Jaccard[z$priority_class=='Top'][match(PLAB,z$pair[z$priority_class=='Top'])])
  b <- barplot(t(M),beside=TRUE,ylim=c(0,1),las=1,names.arg=c('Bottom 20%','Top 20%'),col=NA,border=NA,ylab='Jaccard',
    main=sub('_','-',ds),font.main=1,col.main=INK,axes=TRUE)
  abline(h=seq(0,1,0.2),col=GRID,lwd=0.6)
  barplot(t(M),beside=TRUE,add=TRUE,col=PCOL,border=NA,axes=FALSE,names.arg=rep('',2))
  abline(h=0.2/1.8,lty=3,col='gray35',lwd=1.6)
  bb <- barplot(t(M),beside=TRUE,plot=FALSE); text(bb,t(M),sprintf('%.2f',t(M)),pos=3,cex=0.62,col=INK) }
par(mar=c(0,0,0,0)); plot.new()
legend('center',horiz=TRUE,bty='n',cex=0.85,legend=c(gsub('Underfitted','AICc-GLM',gsub('CV-selected','CV-hybrid',gsub('Overfitted','AF-selected',PLAB))),'Independent maps (0.11)'),fill=c(PCOL,NA),border=NA,
  lty=c(NA,NA,NA,3),col=c(NA,NA,NA,'gray35'),text.col=INK)
invisible(dev.off())
file.copy(file.path(V5,'shared/output/OBJECTIVE3_v6/figures_names/FIG_O3_JACCARD.png'),file.path(O3,'FIG_OBJ3_TUB_AFB_JACCARD.png'),overwrite=TRUE)
print(main,digits=3,row.names=FALSE); print(s20[,c('dataset','pair','priority_class','Jaccard','shared_priority_pct')],digits=3,row.names=FALSE)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
