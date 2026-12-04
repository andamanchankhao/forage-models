############################################################
# SHARED | OBJECTIVE 1 | A PRIORI 8-MODEL AICc RANKING (all four datasets)
# CSU style - ASCII source for Windows RStudio
# Version O1-A8-1 | 2026-11-13 | the advisor's revision ("คำแนะนำสำหรับการปรับปรุงการวิเคราะห์ Objective 1"),
# run on the user's command of 2026-11-13. Replaces the exhaustive 16-model set of <DS>_Objective1.R
# (O2) as the main Objective 1 analysis; the 16-model results stay as a sensitivity analysis.
# Candidates (shared/objective1_candidate_models_apriori8.csv, fixed before ranking):
#   M0 null, M1 TOPO, M2 +S1, M3 +S2, M4 +IND, M5 +F, M6 +S1+S2+IND, M7 +S1+S2+IND+F.
# Same conventions as O2: gaussian GLM on kg/ha, all 119 plots, predictors standardized over the
# 119 plots, S1/S2/IND = VIF-selected members (shared/selected_predictors.csv), F = all three.
# Reproduction check: the six candidates shared with the 16-model set (TOPO .. +all) must give the
# AICc of the v5 run (<DS>/output/OBJECTIVE1_<DS>).
# Usage (from inside Forage_Models_ModuleABC-201026/):
#   Rscript shared/scripts/17_objective1_apriori8.R --v5=<package root> --out=<dir>
############################################################
cat('\nRUNNING 17_objective1_apriori8.R | Version O1-A8-1\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
for(pkg in c('MuMIn','spdep','car'))
  if(!requireNamespace(pkg,quietly=TRUE)) stop(paste0('Install package: install.packages("',pkg,'")'))
args <- commandArgs(trailingOnly=TRUE)
arg_val <- function(key) { a <- grep(paste0('^--',key,'='),args,value=TRUE)
  if(!length(a)) stop(paste0('Give --',key,'=<dir>')); sub(paste0('^--',key,'='),'',a[1]) }
V5 <- normalizePath(arg_val('v5'),winslash='/',mustWork=TRUE)
OUT <- arg_val('out'); TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,'figures')
for(p in c(TAB,FIG)) dir.create(p,recursive=TRUE,showWarnings=FALSE)

# SECTION 1. Settings.
SEED <- 20261018L; MORAN_K <- 4L; MORAN_NSIM <- 999L
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),period=c('DEC','JUN','DEC','JUN'),
  infile=c('../DEC_TUB/input/dec_understory.csv','../JUN_TUB/input/jun_understory.csv',
           '../DEC_AFB/input/dec_forage.csv','../JUN_AFB/input/jun_forage.csv'),
  response=c('biomass','biomass','available','available'),stringsAsFactors=FALSE)
TOPO <- c('x_utm','y_utm','slope','elevation'); GROUPS_ALL <- c('S1','S2','IND','F')
sel_all <- read.csv('selected_predictors.csv',stringsAsFactors=FALSE)
cand <- read.csv('objective1_candidate_models_apriori8.csv',stringsAsFactors=FALSE)
if(!identical(cand$model_id,paste0('M',0:7)) || cand$groups[1]!='0')
  stop('objective1_candidate_models_apriori8.csv must hold M0 (null) to M7')
parts <- strsplit(cand$groups,'+',fixed=TRUE)

rank_rows <- list(); coef_rows <- list(); grp_rows <- list(); vs_topo <- list(); vif_rows <- list(); moran_rows <- list(); checks <- list()
for(i in seq_len(nrow(DS))) {
  ds <- DS$dataset[i]; resp <- DS$response[i]
  sel <- sel_all[sel_all$period==DS$period[i] & sel_all$selected,]
  G <- lapply(split(sel$predictor,factor(sel$group,levels=GROUPS_ALL)),as.character)
  if(any(lengths(G)==0L)) stop(paste(ds,': a group has no selected predictor'))
  terms_of <- lapply(parts,function(g) if(identical(g,'0')) character(0) else
    c(TOPO,unlist(G[setdiff(g,'T')],use.names=FALSE)))
  names(terms_of) <- cand$model_id
  allx <- unique(unlist(terms_of)); group_of <- setNames(c(rep('TOPO',4),rep(names(G),lengths(G))),c(TOPO,unlist(G)))
  d <- read.csv(DS$infile[i],stringsAsFactors=FALSE,check.names=FALSE)
  if(nrow(d)!=119L || anyDuplicated(d$plot) || anyNA(d[,c(resp,allx)])) stop(paste(ds,': input check failed'))
  z <- d; for(v in allx) z[[v]] <- (d[[v]]-mean(d[[v]]))/sd(d[[v]])
  fits <- lapply(terms_of,function(tt) glm(if(length(tt)) reformulate(tt,response=resp) else
    as.formula(paste(resp,'~ 1')),data=z,family=gaussian(),na.action=na.fail))
  coords <- as.matrix(d[,c('x_utm','y_utm')])
  lw <- spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(coords,k=MORAN_K)),style='W')
  tab <- do.call(rbind,lapply(seq_along(fits),function(k) { f <- fits[[k]]
    v <- if(length(terms_of[[k]])>1) car::vif(f) else NA_real_
    if(length(terms_of[[k]])>1) vif_rows[[length(vif_rows)+1L]] <<- data.frame(dataset=ds,model_id=names(fits)[k],
      model=cand$model[k],term=names(v),group=group_of[names(v)],VIF=as.numeric(v))
    set.seed(SEED+k); m <- spdep::moran.mc(residuals(f,type='response'),lw,nsim=MORAN_NSIM,alternative='greater')
    data.frame(dataset=ds,model_id=names(fits)[k],model=cand$model[k],groups=cand$groups[k],
      n_predictors=length(terms_of[[k]]),K=attr(logLik(f),'df'),logLik=as.numeric(logLik(f)),
      AICc=MuMIn::AICc(f),R2=1-deviance(f)/f$null.deviance,max_VIF=max(v),
      residual_Moran_I=unname(m$statistic),residual_Moran_p=m$p.value) }))
  tab$delta_AICc <- tab$AICc-min(tab$AICc)
  tab$weight <- exp(-tab$delta_AICc/2)/sum(exp(-tab$delta_AICc/2))
  tab$rank <- rank(tab$AICc,ties.method='first')
  o <- order(tab$AICc); tab$cumulative_weight <- NA; tab$cumulative_weight[o] <- cumsum(tab$weight[o])
  tab$n_models_within_2 <- sum(tab$delta_AICc<2)
  rank_rows[[ds]] <- tab
  # Support beyond topography: each one-group model and the combined models against GLM-TOPO.
  a1 <- tab$AICc[tab$model_id=='M1']
  vs_topo[[ds]] <- data.frame(dataset=ds,model_id=tab$model_id,model=tab$model,
    delta_AICc_vs_TOPO=tab$AICc-a1,evidence_ratio_vs_TOPO=exp(-(tab$AICc-a1)/2),
    R2_gain_vs_TOPO=tab$R2-tab$R2[tab$model_id=='M1'])
  # Summed Akaike weight of the models containing each group.
  grp_rows[[ds]] <- data.frame(dataset=ds,group=c('TOPO',GROUPS_ALL),
    sum_of_weights=vapply(c('T',GROUPS_ALL),function(g) sum(tab$weight[vapply(parts,function(p) g %in% p,logical(1))]),numeric(1)),
    n_models_containing=vapply(c('T',GROUPS_ALL),function(g) sum(vapply(parts,function(p) g %in% p,logical(1))),integer(1)))
  # Model averaging over the 8 candidates (secondary result).
  avg <- MuMIn::model.avg(fits); s <- summary(avg)
  if(abs(sum(MuMIn::Weights(avg))-1)>1e-8) stop('weights')
  wv <- setNames(tab$weight,tab$model_id)
  if(max(abs(sort(as.numeric(MuMIn::Weights(avg)))-sort(as.numeric(wv))))>1e-8) stop(paste(ds,': weights differ from MuMIn'))
  cf <- s$coefmat.full; ci <- confint(avg,full=TRUE); ci_c <- confint(avg,full=FALSE); cs <- s$coefmat.subset
  tt <- setdiff(rownames(cf),'(Intercept)')
  coef_rows[[ds]] <- data.frame(dataset=ds,term=tt,group=group_of[tt],full_estimate=cf[tt,'Estimate'],
    full_CI_low=ci[tt,1],full_CI_high=ci[tt,2],conditional_estimate=cs[tt,'Estimate'],
    conditional_CI_low=ci_c[tt,1],conditional_CI_high=ci_c[tt,2],
    sum_of_weights=vapply(tt,function(x) sum(wv[vapply(terms_of,function(y) x %in% y,logical(1))]),numeric(1)),
    full_CI_excludes_zero=ci[tt,1]>0 | ci[tt,2]<0,row.names=NULL)
  pa <- as.numeric(predict(avg,full=TRUE)); set.seed(SEED+100L)
  mm <- spdep::moran.mc(d[[resp]]-pa,lw,nsim=MORAN_NSIM,alternative='greater')
  moran_rows[[ds]] <- data.frame(dataset=ds,model='Model-averaged (full)',residual_Moran_I=unname(mm$statistic),residual_Moran_p=mm$p.value)
  # Reproduction check against the v5 16-model run.
  v5 <- read.csv(file.path(V5,ds,'output',paste0('OBJECTIVE1_',ds),'AICC_MODEL_SELECTION.csv'),stringsAsFactors=FALSE)
  key <- function(g) vapply(strsplit(g,'+',fixed=TRUE),function(p) paste(sort(p),collapse='+'),'')
  m <- match(key(tab$groups),key(v5$groups)); ok <- !is.na(m)
  dev <- max(abs(tab$AICc[ok]-v5$AICc[m[ok]]))
  checks[[ds]] <- data.frame(dataset=ds,n_shared_with_16=sum(ok),max_abs_AICc_difference=dev)
  if(sum(ok)!=7L || dev>1e-6) stop(paste(ds,': AICc does not reproduce the v5 16-model run'))
}
rk <- do.call(rbind,rank_rows); rownames(rk) <- NULL
write.csv(rk,file.path(TAB,'OBJ1_APRIORI8_AICC_RANKING.csv'),row.names=FALSE)
write.csv(do.call(rbind,vs_topo),file.path(TAB,'OBJ1_APRIORI8_SUPPORT_VS_TOPO.csv'),row.names=FALSE)
write.csv(do.call(rbind,grp_rows),file.path(TAB,'OBJ1_APRIORI8_GROUP_SUPPORT.csv'),row.names=FALSE)
write.csv(do.call(rbind,coef_rows),file.path(TAB,'OBJ1_APRIORI8_MODEL_AVERAGED_COEFFICIENTS.csv'),row.names=FALSE)
write.csv(do.call(rbind,vif_rows),file.path(TAB,'OBJ1_APRIORI8_CANDIDATE_VIF.csv'),row.names=FALSE)
write.csv(rbind(rk[,c('dataset','model','residual_Moran_I','residual_Moran_p')],do.call(rbind,moran_rows)),
  file.path(TAB,'OBJ1_APRIORI8_RESIDUAL_MORAN.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(TAB,'OBJ1_APRIORI8_CHECKS.csv'),row.names=FALSE)
cat('PASS: the seven candidates shared with the 16-model set reproduce the v5 AICc.\n')

# SECTION 2. Figure: Akaike weights of M0-M7, four panels.
INK <- '#3d3d3a'
png(file.path(FIG,'FIG_OBJ1_AKAIKE_WEIGHTS_APRIORI8.png'),width=3000,height=2400,res=300)
par(mfrow=c(2,2),mar=c(4,13.5,2.4,1.2),col.axis=INK,col.lab=INK)
for(ds in DS$dataset) {
  z <- rk[rk$dataset==ds,]; z <- z[rev(seq_len(nrow(z))),]
  b <- barplot(z$weight,horiz=TRUE,names.arg=z$model,las=1,xlim=c(0,1.08),col='#2a78d6',border=NA,
    cex.names=0.72,xlab='Akaike weight',main=sub('_','-',ds),font.main=1,col.main=INK)
  abline(v=seq(0,1,0.2),col='gray88',lwd=0.6); barplot(z$weight,horiz=TRUE,add=TRUE,col='#2a78d6',border=NA,axes=FALSE,names.arg=rep('',nrow(z)))
  text(z$weight,b,sprintf(' %.2f',z$weight),pos=4,cex=0.65,col=INK,xpd=NA)
}
invisible(dev.off())
print(rk[,c('dataset','model','AICc','delta_AICc','weight','R2','max_VIF')],row.names=FALSE,digits=3)
print(do.call(rbind,grp_rows),row.names=FALSE,digits=3)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
