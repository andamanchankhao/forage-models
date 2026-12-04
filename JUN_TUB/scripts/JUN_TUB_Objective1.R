############################################################
# JUN-TUB | OBJECTIVE 1 | EXPLANATORY AICc RANKING + MODEL AVERAGING
# CSU style - ASCII source for Windows RStudio
# Version O2 | 2026-10-21 | plan v3 (O1 2026-10-20 had 8 candidates, no F)
# Hypothesis-driven explanatory analysis on ALL 119 plots (no CV):
# which predictor group explains TUB best? Gaussian GLM on kg/ha.
# Candidates (the user's set, plan v3): GLM-TOPO alone and GLM-TOPO + every
# combination of S1, S2, IND and F = forest stand (16 models;
# shared/objective1_candidate_models_16.csv). No NDBI. M3 in Objective 2
# keeps the 8 candidates without F (shared/objective1_candidate_models.csv).
# S2/S1/IND use their VIF-selected members and F all three
# (shared/selected_predictors.csv).
# Predictors are standardized (z-scores over the 119 plots), so the
# coefficients are kg/ha per SD and comparable; AICc is unaffected.
# Run in RStudio, or: Rscript JUN_TUB/scripts/JUN_TUB_Objective1.R
############################################################
cat('\nRUNNING JUN_TUB_Objective1.R | Version O2\n')
# Working directory: the project root Forage_Models_ModuleABC-201026/ (the folder
# holding Forage_Models_ModuleABC.Rproj); the script works inside JUN_TUB/.
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'JUN_TUB'))
for(pkg in c('MuMIn','spdep','car')) {
  if(!requireNamespace(pkg,quietly=TRUE))
    stop(paste0('Install package: install.packages("',pkg,'")'))
}

# SECTION 1. Settings.
SEED <- 20261018L
PERIOD <- 'JUN'
RESPONSE <- 'biomass'
LABEL <- 'TUB'
INFILE <- 'input/jun_understory.csv'
SELECTION_FILE <- '../shared/selected_predictors.csv'
CANDIDATE_FILE <- '../shared/objective1_candidate_models_16.csv'
OUT <- 'output/OBJECTIVE1_JUN_TUB'
MORAN_K <- 4L          # k-nearest-neighbour weights (row-standardized) on UTM
MORAN_NSIM <- 999L     # permutations of spdep::moran.mc
TOPO <- c('x_utm','y_utm','slope','elevation')
GROUPS_ALL <- c('S2','S1','IND','F')
GROUP_COL <- c(TOPO='#3d3d3a',S2='#2a78d6',S1='#eb6834',IND='#1baf7a',F='#eda100')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

# SECTION 2. Selected predictors and the candidate set.
if(!file.exists(SELECTION_FILE))
  stop('Run shared/scripts/00_VIF_screening.R and fill selected_predictors.csv first')
sel <- read.csv(SELECTION_FILE,stringsAsFactors=FALSE)
if(!all(c('period','predictor','group','selected') %in% names(sel)))
  stop('selected_predictors.csv: unexpected columns')
sel <- sel[sel$period==PERIOD,,drop=FALSE]
if(nrow(sel)!=19L || !is.logical(sel$selected) || anyNA(sel$selected) ||
   !all(sel$group %in% GROUPS_ALL))
  stop('selected_predictors.csv: need TRUE/FALSE for all 19 predictors of this period')
GROUPS <- lapply(split(sel$predictor[sel$selected],
  factor(sel$group[sel$selected],levels=GROUPS_ALL)),as.character)
if(any(lengths(GROUPS)==0L)) stop('Every group (S2, S1, IND, F) needs a selected predictor')
ALL_X <- c(TOPO,unlist(GROUPS,use.names=FALSE))
GROUP_OF <- setNames(c(rep('TOPO',length(TOPO)),rep(names(GROUPS),lengths(GROUPS))),ALL_X)
cand <- read.csv(CANDIDATE_FILE,stringsAsFactors=FALSE)
cand_parts <- strsplit(cand$groups,'+',fixed=TRUE)
if(nrow(cand)!=16L || anyDuplicated(cand$candidate_id) ||
   !all(vapply(cand_parts,function(g) g[1]=='T' && !anyDuplicated(g) &&
     all(g %in% c('T',names(GROUPS))),logical(1))) ||
   anyDuplicated(vapply(cand_parts,function(g) paste(sort(g),collapse='+'),'')))
  stop('objective1_candidate_models_16.csv: 16 distinct candidates, groups T(+S2)(+S1)(+IND)(+F)')
CAND_TERMS <- setNames(lapply(cand_parts,function(g)
  c(TOPO,unlist(GROUPS[setdiff(g,'T')],use.names=FALSE))),cand$candidate_id)
LABEL_OF <- setNames(paste0('GLM-TOPO',ifelse(cand$groups=='T','',
  paste0(' + ',gsub('+',' + ',sub('^T\\+','',cand$groups),fixed=TRUE)))),cand$candidate_id)

# SECTION 3. Validate the data (do not silently discard plots).
d <- read.csv(INFILE,stringsAsFactors=FALSE,check.names=FALSE)
needed <- c('plot',RESPONSE,ALL_X)
if(length(setdiff(needed,names(d)))>0L)
  stop(paste('Missing columns:',paste(setdiff(needed,names(d)),collapse=', ')))
if(nrow(d)!=119L) stop(paste('Expected 119 plots, found',nrow(d)))
if(anyDuplicated(d$plot) || anyNA(d[,needed,drop=FALSE])) stop('Missing values or duplicate plot IDs')
if(any(!is.finite(as.matrix(d[,c(RESPONSE,ALL_X),drop=FALSE])))) stop('Non-finite response or predictors')
if(any(d[[RESPONSE]]<0)) stop('Negative biomass found')

# SECTION 4. Standardize predictors; fit the 16 candidates on all plots.
mu <- vapply(d[,ALL_X,drop=FALSE],mean,numeric(1))
sdv <- vapply(d[,ALL_X,drop=FALSE],sd,numeric(1))
if(any(sdv<=0)) stop('Constant predictor')
z <- d
for(v in ALL_X) z[[v]] <- (d[[v]]-mu[[v]])/sdv[[v]]
write.csv(data.frame(predictor=ALL_X,group=GROUP_OF[ALL_X],mean=mu,sd=sdv),
  file.path(OUT,'PREDICTOR_STANDARDIZATION.csv'),row.names=FALSE)
fits <- lapply(CAND_TERMS,function(tt)
  glm(reformulate(tt,response=RESPONSE),data=z,family=gaussian(),na.action=na.fail))
names(fits) <- cand$candidate_id

# SECTION 5. AICc ranking, Akaike weights, fit statistics and VIF.
obs <- d[[RESPONSE]]
coords <- as.matrix(d[,c('x_utm','y_utm')])
lw <- spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(coords,k=MORAN_K)),style='W')
moran_of <- function(res,seed) {
  set.seed(seed)
  m <- spdep::moran.mc(res,lw,nsim=MORAN_NSIM,alternative='greater')
  c(I=unname(m$statistic),p=m$p.value)
}
rows <- list(); vifs <- list()
for(k in seq_along(fits)) {
  f <- fits[[k]]; id <- names(fits)[k]
  v <- car::vif(f)
  vifs[[k]] <- data.frame(candidate_id=id,model=LABEL_OF[[id]],term=names(v),
    group=GROUP_OF[names(v)],VIF=as.numeric(v))
  mi <- moran_of(residuals(f,type='response'),SEED+k)
  rows[[k]] <- data.frame(candidate_id=id,model=LABEL_OF[[id]],groups=cand$groups[k],
    n_predictors=length(CAND_TERMS[[id]]),K=attr(logLik(f),'df'),
    logLik=as.numeric(logLik(f)),AICc=MuMIn::AICc(f),
    R2=1-deviance(f)/f$null.deviance,
    adj_R2=1-(deviance(f)/f$df.residual)/(f$null.deviance/f$df.null),
    RMSE_fit=sqrt(mean(residuals(f,type='response')^2)),
    max_VIF=max(v),residual_Moran_I=mi[['I']],residual_Moran_p=mi[['p']])
}
tab <- do.call(rbind,rows)
tab$delta_AICc <- tab$AICc-min(tab$AICc)
tab$weight <- exp(-tab$delta_AICc/2)/sum(exp(-tab$delta_AICc/2))
tab <- tab[order(tab$AICc,tab$n_predictors),]
tab$rank <- seq_len(nrow(tab))
tab$evidence_ratio_vs_best <- tab$weight[1]/tab$weight
tab$cumulative_weight <- cumsum(tab$weight)
tab <- tab[,c('rank','candidate_id','model','groups','n_predictors','K','logLik','AICc',
  'delta_AICc','weight','cumulative_weight','evidence_ratio_vs_best','R2','adj_R2',
  'RMSE_fit','max_VIF','residual_Moran_I','residual_Moran_p')]
write.csv(tab,file.path(OUT,'AICC_MODEL_SELECTION.csv'),row.names=FALSE)
write.csv(do.call(rbind,vifs),file.path(OUT,'CANDIDATE_MODEL_VIF.csv'),row.names=FALSE)

# SECTION 6. Model averaging over all 16 candidates (MuMIn), full and conditional.
avg <- MuMIn::model.avg(fits)
s <- summary(avg)
w_check <- MuMIn::Weights(avg)
if(abs(sum(w_check)-1)>1e-8) stop('Akaike weights do not sum to 1')
cf <- s$coefmat.full; cs <- s$coefmat.subset
ci_f <- confint(avg,full=TRUE); ci_c <- confint(avg,full=FALSE)
terms <- setdiff(rownames(cf),'(Intercept)')
# Term importance computed directly from the ranking (checked against MuMIn::sw).
w_of <- setNames(tab$weight,tab$candidate_id)
imp <- vapply(terms,function(t) sum(w_of[names(CAND_TERMS)[vapply(CAND_TERMS,
  function(tt) t %in% tt,logical(1))]]),numeric(1))
attr(imp,'n.models') <- vapply(terms,function(t) sum(vapply(CAND_TERMS,
  function(tt) t %in% tt,logical(1))),integer(1))
sw_mumin <- MuMIn::sw(avg)
if(max(abs(imp-as.numeric(sw_mumin[terms])))>1e-8) stop('Term importance disagrees with MuMIn::sw')
ma <- data.frame(term=terms,group=GROUP_OF[terms],
  full_estimate=cf[terms,'Estimate'],full_adjusted_SE=cf[terms,'Adjusted SE'],
  full_CI_low=ci_f[terms,1],full_CI_high=ci_f[terms,2],
  conditional_estimate=cs[terms,'Estimate'],conditional_adjusted_SE=cs[terms,'Adjusted SE'],
  conditional_CI_low=ci_c[terms,1],conditional_CI_high=ci_c[terms,2],
  sum_of_weights=as.numeric(imp[terms]),
  n_models_containing=as.integer(attr(imp,'n.models')[terms]),row.names=NULL)
ma$conditional_CI_excludes_zero <- ma$conditional_CI_low>0 | ma$conditional_CI_high<0
ma <- ma[order(match(ma$group,c('TOPO',GROUPS_ALL)),-ma$sum_of_weights),]
write.csv(ma,file.path(OUT,'MODEL_AVERAGED_COEFFICIENTS.csv'),row.names=FALSE)
gi <- data.frame(group=c('TOPO',GROUPS_ALL))
gi$sum_of_weights <- vapply(gi$group,function(g) if(g=='TOPO') 1 else
  sum(tab$weight[grepl(paste0('(^|\\+)',g,'(\\+|$)'),tab$groups)]),numeric(1))
gi$n_models_containing <- vapply(gi$group,function(g) if(g=='TOPO') nrow(tab) else
  sum(grepl(paste0('(^|\\+)',g,'(\\+|$)'),tab$groups)),integer(1))
write.csv(gi,file.path(OUT,'GROUP_IMPORTANCE.csv'),row.names=FALSE)

# SECTION 7. Top-ranked model: coefficients (Wald 95% CI) and residual diagnostics.
best <- tab$candidate_id[1]; fb <- fits[[best]]
sb <- summary(fb)$coefficients; cib <- confint.default(fb)
write.csv(data.frame(candidate_id=best,model=LABEL_OF[[best]],term=rownames(sb),
  group=c('Intercept',GROUP_OF[rownames(sb)[-1]]),estimate=sb[,1],SE=sb[,2],
  CI_low=cib[,1],CI_high=cib[,2],t=sb[,3],p=sb[,4],row.names=NULL),
  file.path(OUT,'TOP_MODEL_COEFFICIENTS.csv'),row.names=FALSE)
pred_avg <- as.numeric(predict(avg,full=TRUE))
write.csv(data.frame(plot=d$plot,x_utm=d$x_utm,y_utm=d$y_utm,observed=obs,
  top_model_fitted=fitted(fb),top_model_residual=obs-fitted(fb),
  model_averaged_fitted=pred_avg,model_averaged_residual=obs-pred_avg),
  file.path(OUT,'FITTED_AND_RESIDUALS.csv'),row.names=FALSE)
mi_avg <- moran_of(obs-pred_avg,SEED+100L)
write.csv(rbind(data.frame(model=tab$model,residual_Moran_I=tab$residual_Moran_I,
    residual_Moran_p=tab$residual_Moran_p),
  data.frame(model='Model-averaged (full)',residual_Moran_I=mi_avg[['I']],residual_Moran_p=mi_avg[['p']])),
  file.path(OUT,'RESIDUAL_MORAN.csv'),row.names=FALSE)
saveRDS(list(version='O2',dataset='JUN_TUB',fits=fits,average=avg,ranking=tab,
  standardization=data.frame(predictor=ALL_X,mean=mu,sd=sdv),session=sessionInfo()),
  file.path(OUT,'OBJECTIVE1_MODELS.rds'))

# SECTION 8. Figures.
INK <- '#3d3d3a'
fig_weights <- function() {
  par(mar=c(4,14,2.5,1),col.axis=INK,col.lab=INK)
  z2 <- tab[order(tab$weight),]
  b <- barplot(z2$weight,horiz=TRUE,names.arg=z2$model,las=1,col='#2a78d6',border='white',
    xlim=c(0,max(1,max(z2$weight))),xlab='Akaike weight',cex.names=0.8,
    main='Objective 1 | JUN-TUB | AICc ranking of the 16 candidates',font.main=1,col.main=INK)
  text(z2$weight,b,sprintf('  dAICc %.1f',z2$delta_AICc),pos=4,cex=0.7,col=INK,xpd=NA)
}
png(file.path(OUT,'FIG_O1_AKAIKE_WEIGHTS.png'),width=2400,height=2000,res=250)
fig_weights(); invisible(dev.off())
fig_coef <- function() {
  par(mar=c(4.5,7,2.5,1),col.axis=INK,col.lab=INK)
  m <- ma[nrow(ma):1,]; y <- seq_len(nrow(m))
  xl <- range(c(m$full_CI_low,m$full_CI_high,0))
  plot(m$full_estimate,y,xlim=xl,ylim=c(0.5,nrow(m)+0.5),yaxt='n',pch=16,
    col=GROUP_COL[m$group],xlab='Model-averaged coefficient (kg/ha per SD), full average, 95% CI',
    ylab='',main='Objective 1 | JUN-TUB | model-averaged coefficients',font.main=1,col.main=INK)
  abline(v=0,lty=2,col='gray50')
  segments(m$full_CI_low,y,m$full_CI_high,y,col=GROUP_COL[m$group],lwd=2)
  axis(2,at=y,labels=sprintf('%s (w=%.2f)',m$term,m$sum_of_weights),las=1,cex.axis=0.75)
  legend('bottomright',legend=names(GROUP_COL),col=GROUP_COL,pch=16,lwd=2,bty='n',cex=0.8)
}
png(file.path(OUT,'FIG_O1_MODEL_AVERAGED_COEFFICIENTS.png'),width=2200,height=1900,res=250)
fig_coef(); invisible(dev.off())
fig_resid <- function() {
  par(mfrow=c(1,2),mar=c(4.5,4.8,2.5,1),col.axis=INK,col.lab=INK)
  r <- obs-fitted(fb)
  plot(fitted(fb),r,pch=16,col='#2a78d6',cex=0.8,xlab='Fitted TUB (kg/ha)',
    ylab='Residual (kg/ha)',main=paste('Top model:',LABEL_OF[[best]]),font.main=1,cex.main=0.9)
  abline(h=0,lty=2,col='gray50'); lines(stats::lowess(fitted(fb),r),col=INK,lwd=2)
  qqnorm(r,pch=16,col='#2a78d6',cex=0.8,main='Normal Q-Q of residuals',font.main=1,cex.main=0.9)
  qqline(r,col=INK,lwd=1.5)
}
png(file.path(OUT,'FIG_O1_TOP_MODEL_RESIDUALS.png'),width=2600,height=1200,res=250)
fig_resid(); invisible(dev.off())

# SECTION 9. Console summary.
cat('\n===== OBJECTIVE 1 | AICc RANKING (ALL 119 PLOTS, EXPLANATORY) =====\n')
print(tab[,c('rank','model','K','AICc','delta_AICc','weight','R2','max_VIF','residual_Moran_I')],
  row.names=FALSE,digits=3)
cat('\nGroup importance (sum of Akaike weights):\n'); print(gi,row.names=FALSE,digits=3)
cat(sprintf('\nModel-averaged residual Moran I = %.3f (p = %.3f)\n',mi_avg[['I']],mi_avg[['p']]))
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 1
############################################################
