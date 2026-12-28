############################################################
# SHARED | OBJECTIVE 3 | STEP 1 (levels v6) | CONVENTIONAL MODEL LEVELS
# CSU style - ASCII source for Windows RStudio
# The advisor's revision of 2026-11-04, the user's choices of the same day.
# Replaces the level rules of 13_objective3_config_levels.R (O3-8) without
# refitting the 67 configurations: it reads 13's v5 outputs
# (OBJ3_CONFIG_CANDIDATES.csv, OBJ3_CONFIG_FULLFIT_PLOTS.csv), whose metrics
# come from Module A (repeated 10-fold x 100 on all plots) and from the
# full-data refits of every configuration.
#  - Overfitted     = the highest full-data R2 among the 67 configurations,
#                     the conventional choice of the "best" model by apparent
#                     fit (a GLM-TOPO + RF in every dataset).
#  - Optimal fitted = the lowest CV-MSEP among the configurations other than
#                     GLM-TOPO and those equivalent to it (13's baseline_equivalent:
#                     CART with one leaf in every CV fold, or any configuration whose
#                     full-data fit equals GLM-TOPO's); the user, 2026-11-04: "Optimal
#                     must not be GLM-TOPO". Ties follow Module A's rules (GLMs before
#                     CART before RF; CART fewer leaves then larger minbucket; RF
#                     larger nodesize then smaller mtry).
#  - Underfitted    = GLM-TOP-RANKED (M2), whose full-data model is GLM-TOPO in
#                     three datasets and GLM-TOPO + S2 in DEC-TUB.
# Source of each level's model (O3-L6-2, the user's choice of 2026-11-04):
#  - GLMs come from the v5 Module C bundle; a v5 level forest or tree stored in
#    13's OBJ3_LEVEL_MODELS.rds is reused as it is. Both must reproduce 13's
#    full-data fitted values (stop otherwise).
#  - A forest not stored in v5 is refitted here with Module C's definitions and
#    seed. Across platforms RF reproduces at mtry 1 but not at mtry >= 2 (arm64
#    macOS against the v5 Windows run, measured over all 35 RF settings), so a
#    refit with mtry 1 must reproduce 13 and one with mtry >= 2 is kept with its
#    difference recorded. Its fitted values replace 13's in this folder, and
#    Full_R2 is that of the mapped forest; Full_R2_v5 is the value that chose the
#    level. CV metrics and the calibration line remain the v5 values of the setting.
# The optimism-based levels of 13 (Overfitted = a deep CART) are dropped (the user).
# Usage (from inside Forage_Models_ModuleABC-201026/):
#   Rscript shared/scripts/14_objective3_levels_v6.R --v5=<package root> --out=<dir>
#   then 07, 08 and 09 with the same --out=<dir> (and again with --names).
# --names: redraw the figure with full model names only.
# Date: 2026-11-04  Version: O3-L6-3
############################################################
cat('\nRUNNING 14_objective3_levels_v6.R | Version O3-L6-3\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
for(pkg in c('rpart','randomForest'))
  if(!requireNamespace(pkg,quietly=TRUE)) stop(paste0('Install package: install.packages("',pkg,'")'))
args <- commandArgs(trailingOnly=TRUE)
arg_val <- function(key) { a <- grep(paste0('^--',key,'='),args,value=TRUE)
  if(!length(a)) stop(paste0('Give --',key,'=<dir>')); sub(paste0('^--',key,'='),'',a[1]) }
V5 <- normalizePath(arg_val('v5'),winslash='/',mustWork=TRUE)
OUT <- arg_val('out')
NAMES_MODE <- '--names' %in% args
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,if(NAMES_MODE) 'figures_names' else 'figures')
for(p in c(TAB,FIG)) dir.create(p,recursive=TRUE,showWarnings=FALSE)

# SECTION 1. Settings (as in 13).
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),
  period=c('DEC','JUN','DEC','JUN'),target=c('TUB','TUB','AFB','AFB'),
  infile=c('../DEC_TUB/input/dec_understory.csv','../JUN_TUB/input/jun_understory.csv',
           '../DEC_AFB/input/dec_forage.csv','../JUN_AFB/input/jun_forage.csv'),
  response=c('biomass','biomass','available','available'),stringsAsFactors=FALSE)
SEED <- 20261018L
RF_SEED_FINAL <- 300001L
NTREE <- 100L
TOPO <- c('x_utm','y_utm','slope','elevation')
RESID_X <- c(TOPO,'B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12','VV','VH','bsi','evi','mndwi','ndvi')
LEVELS <- c('Overfitted','Optimal fitted','Underfitted')
REG <- read.csv('model_definitions.csv',stringsAsFactors=FALSE)
MODEL_NAMES <- setNames(REG$model,REG$model_id)
v5_tab <- function(f) file.path(V5,'shared','output','OBJECTIVE3','tables',f)
a_file <- function(ds,f) file.path(V5,ds,'output',paste0('MODULE_A_',ds),f)
c_file <- function(ds,f) file.path(V5,ds,'output',paste0('MODULE_C_FINAL_',ds),f)
config_label <- function(model,minbucket,cap,nodesize,mtry) ifelse(model=='M3',
  sprintf('minbucket %d, cap %d',minbucket,cap),ifelse(model=='M4',
  sprintf('nodesize %d, mtry %d',nodesize,mtry),'none'))
count_leaves <- function(tree) sum(as.character(tree$frame$var)=='<leaf>')
prune_to_cap <- function(tree,cap) {
  cps <- as.numeric(tree$cptable[,'CP'])
  cps <- cps[is.finite(cps) & cps>=0]
  root_cp <- max(cps,0) + max(1,abs(max(cps,0)))
  candidates <- sort(unique(c(0,cps,root_cp)))
  best <- NULL; best_size <- -1L
  for(cp_value in candidates) {
    z <- rpart::prune(tree,cp=cp_value); nleaf <- count_leaves(z)
    if(nleaf<=cap && nleaf>best_size) { best <- z; best_size <- nleaf }
  }
  best
}

if(!NAMES_MODE) {
cand_all <- read.csv(v5_tab('OBJ3_CONFIG_CANDIDATES.csv'),stringsAsFactors=FALSE)
fits_v5 <- read.csv(v5_tab('OBJ3_CONFIG_FULLFIT_PLOTS.csv'),stringsAsFactors=FALSE)
v5_models <- readRDS(v5_tab('OBJ3_LEVEL_MODELS.rds'))
level_rows <- list(); level_models <- list(); checks <- list(); cand_out <- list()
for(i in seq_len(nrow(DS))) {
  ds <- DS$dataset[i]; resp <- DS$response[i]
  d <- read.csv(DS$infile[i],stringsAsFactors=FALSE,check.names=FALSE)
  cand <- cand_all[cand_all$dataset==ds,]
  if(nrow(cand)!=67L) stop(paste(ds,': expected 67 configurations'))
  f5 <- fits_v5[fits_v5$dataset==ds & fits_v5$config_id=='M1',]
  if(!identical(f5$plot,d$plot) || max(abs(f5$observed-d[[resp]]))>1e-9)
    stop(paste(ds,': local input differs from the v5 run'))
  bundle <- readRDS(c_file(ds,'FINAL_MODEL_BUNDLE.rds'))
  if(!identical(bundle$residual_predictors,RESID_X)) stop(paste(ds,': residual predictors differ'))
  # SECTION 2. The three levels.
  tie <- order(cand$CV_MSEP,match(cand$model_id,REG$model_id),cand$max_terminal_nodes,-cand$minbucket,
    -cand$nodesize,cand$mtry)
  k_lev <- c(Overfitted=which.max(cand$Full_R2),   # the v5 values: nothing is overwritten yet
   `Optimal fitted`=tie[!as.logical(cand$baseline_equivalent[tie])][1],
    Underfitted=match('M2',cand$config_id))
  if(cand$model_id[k_lev[['Overfitted']]]!='M4') warning(paste(ds,': highest full-data R2 is not an RF'))
  rule <- c(Overfitted='highest full-data R2 among the 67 configurations (conventional selection by apparent fit)',
    `Optimal fitted`='lowest CV-MSEP (Module A) among the configurations other than GLM-TOPO and those equivalent to it',
    Underfitted='GLM-TOP-RANKED (M2)')
  # SECTION 3. Refit the level configurations with Module C's definitions.
  base_hat <- as.numeric(predict(bundle$m1$fit,newdata=d,type='response'))
  resid_b <- d[[resp]]-base_hat
  cart_grid <- read.csv(a_file(ds,'CART_TUNING_GRID.csv')); cart_grid$configuration <- seq_len(nrow(cart_grid))
  rf_grid <- read.csv(a_file(ds,'RF_TUNING_GRID.csv')); rf_grid$configuration <- seq_len(nrow(rf_grid))
  mods <- list(m1=bundle$m1,m2=bundle$m2,residual_predictors=RESID_X)
  obs <- d[[resp]]; sst <- sum((obs-mean(obs))^2)
  cand$Full_R2_v5 <- cand$Full_R2; cand$model_source <- ''
  for(k in unique(k_lev)) {
    m <- cand$model_id[k]; g <- cand$configuration[k]; id <- cand$config_id[k]
    learner <- NULL; source_k <- 'v5 Module C'; must_match <- TRUE
    stored <- v5_models[[ds]][[id]]
    if(m=='M1') yhat <- base_hat else if(m=='M2') yhat <- as.numeric(predict(bundle$m2,newdata=d,type='response')) else if(!is.null(stored)) {
      learner <- stored$learner; source_k <- 'v5 Windows fit, stored'
      yhat <- base_hat+as.numeric(predict(learner,newdata=d[,RESID_X,drop=FALSE]))
    } else if(m=='M3') {
      s <- cart_grid[cart_grid$configuration==g,]
      cart_data <- d[,RESID_X,drop=FALSE]; cart_data$glm_resid <- resid_b
      tree <- rpart::rpart(reformulate(RESID_X,response='glm_resid'),data=cart_data,method='anova',
        control=rpart::rpart.control(minbucket=s$minbucket,minsplit=2L*s$minbucket,cp=0,xval=0,maxdepth=30))
      learner <- prune_to_cap(tree,s$max_terminal_nodes); source_k <- 'refit here'
      yhat <- base_hat+as.numeric(predict(learner,newdata=d[,RESID_X,drop=FALSE]))
    } else {
      s <- rf_grid[rf_grid$configuration==g,]
      if(s$nodesize!=cand$nodesize[k] || s$mtry!=cand$mtry[k]) stop(paste(ds,id,': RF grid mismatch'))
      set.seed(SEED+RF_SEED_FINAL)
      learner <- randomForest::randomForest(x=d[,RESID_X,drop=FALSE],y=resid_b,ntree=NTREE,
        nodesize=s$nodesize,mtry=s$mtry,importance=TRUE,keep.forest=TRUE)
      yhat <- base_hat+as.numeric(predict(learner,newdata=d[,RESID_X,drop=FALSE]))
      must_match <- s$mtry==1L
      source_k <- paste0('refit here (',R.version$platform,')')
    }
    ref <- fits_v5[fits_v5$dataset==ds & fits_v5$config_id==id,]
    dev <- max(abs(yhat-ref$fitted[match(d$plot,ref$plot)]))
    r2_here <- 1-sum((obs-yhat)^2)/sst
    checks[[length(checks)+1L]] <- data.frame(dataset=ds,config_id=id,model_source=source_k,
      must_reproduce_v5=must_match,max_abs_difference_kg_ha=dev,Full_R2_v5=cand$Full_R2_v5[k],Full_R2_mapped=r2_here)
    if(must_match && dev>1e-6) stop(paste(ds,id,': does not reproduce the v5 fitted values, max diff',dev))
    cand$model_source[k] <- source_k; cand$Full_R2[k] <- r2_here
    if(!must_match) {
      w <- fits_v5$dataset==ds & fits_v5$config_id==id
      fits_v5$fitted[w] <- yhat[match(fits_v5$plot[w],d$plot)]
    }
    if(m %in% c('M3','M4')) mods[[id]] <- list(model_id=m,configuration=g,learner=learner)
  }
  level_models[[ds]] <- mods
  for(level in LEVELS) {
    k <- k_lev[[level]]
    level_rows[[length(level_rows)+1L]] <- data.frame(dataset=ds,period=DS$period[i],target=DS$target[i],
      level=level,rule=rule[[level]],model_id=cand$model_id[k],model=cand$model[k],
      config_id=cand$config_id[k],configuration=cand$configuration[k],
      setting=config_label(cand$model_id[k],cand$minbucket[k],cand$max_terminal_nodes[k],cand$nodesize[k],cand$mtry[k]),
      Full_R2=cand$Full_R2[k],Full_R2_v5=cand$Full_R2_v5[k],model_source=cand$model_source[k],CV_MSEP=cand$CV_MSEP[k],CV_RMSEP=cand$CV_RMSEP[k],
      CV_R2=cand$CV_R2[k],CV_G=cand$CV_G[k],optimism=cand$optimism[k],Top20_Bias=cand$Top20_Bias[k],
      Calibration_intercept=cand$Calibration_intercept[k],Calibration_slope=cand$Calibration_slope[k],
      within_1SE_of_lowest=cand$within_1SE_of_lowest[k],module_A_selected=cand$module_A_selected[k],
      full_fit_equals_M1=cand$full_fit_equals_M1[k],
      rank_CV_MSEP=match(k,tie),rank_Full_R2_v5=rank(-cand$Full_R2_v5,ties.method='min')[k],
      stringsAsFactors=FALSE)
  }
  cand$level <- ''
  for(level in LEVELS) cand$level[k_lev[[level]]] <- ifelse(cand$level[k_lev[[level]]]=='',level,
    paste(cand$level[k_lev[[level]]],level,sep='; '))
  cand$rank_CV_MSEP <- match(seq_len(nrow(cand)),tie)
  cand$rank_Full_R2_v5 <- rank(-cand$Full_R2_v5,ties.method='min')
  cand_out[[ds]] <- cand
  cat(sprintf('%s: Overfitted %s | Optimal fitted %s | Underfitted %s\n',ds,
    cand$config_id[k_lev[1]],cand$config_id[k_lev[2]],cand$config_id[k_lev[3]]))
}
lev <- do.call(rbind,level_rows)
lev$same_config_as <- vapply(seq_len(nrow(lev)),function(k) {
  o <- lev$level[lev$dataset==lev$dataset[k] & lev$level!=lev$level[k] & lev$config_id==lev$config_id[k]]
  if(length(o)) paste(o,collapse='; ') else '' },'')
# Same map as another level although a different configuration (M2 = M1 in three datasets).
lev$same_fit_as <- vapply(seq_len(nrow(lev)),function(k) {
  o <- lev$level[lev$dataset==lev$dataset[k] & lev$level!=lev$level[k] &
    (lev$config_id==lev$config_id[k] | (lev$full_fit_equals_M1 & lev$full_fit_equals_M1[k]))]
  if(length(o)) paste(o,collapse='; ') else '' },'')
cand <- do.call(rbind,cand_out); rownames(cand) <- NULL
write.csv(cand,file.path(TAB,'OBJ3_CONFIG_CANDIDATES.csv'),row.names=FALSE)
write.csv(lev,file.path(TAB,'OBJ3_MODEL_LEVELS.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(TAB,'OBJ3_CONFIG_CHECKS.csv'),row.names=FALSE)
write.csv(fits_v5,file.path(TAB,'OBJ3_CONFIG_FULLFIT_PLOTS.csv'),row.names=FALSE)
saveRDS(level_models,file.path(TAB,'OBJ3_LEVEL_MODELS.rds'))
cat('PASS: models with must_reproduce_v5 reproduce the v5 fitted values; see OBJ3_CONFIG_CHECKS.csv.\n')
}

# SECTION 4. Figure: full-data R2 (v5 values, the basis of the selection) against CV-MSEP.
cand <- read.csv(file.path(TAB,'OBJ3_CONFIG_CANDIDATES.csv'),stringsAsFactors=FALSE)
lev <- read.csv(file.path(TAB,'OBJ3_MODEL_LEVELS.csv'),stringsAsFactors=FALSE)
INK <- '#3d3d3a'; GRID <- 'gray88'
MODEL_COL <- c(M1='#2a78d6',M2='#eb6834',M3='#1baf7a',M4='#6250d6')
MODEL_PCH <- c(M1=16,M2=17,M3=15,M4=18)
LEVEL_MARK <- c(Overfitted='O',`Optimal fitted`='Opt',Underfitted='U')
if(NAMES_MODE) LEVEL_MARK[] <- c('AF','CV','IC')   # advisor C2 (2026-12-09): AF-selected, CV-hybrid, AICc-GLM
lab_long <- function(id) if(NAMES_MODE) unname(MODEL_NAMES[id]) else paste(id,MODEL_NAMES[id])
fig_cfg <- function() {
  layout(rbind(matrix(1:4,2,2,byrow=TRUE),5),heights=c(1,1,0.22))
  for(i in seq_len(nrow(DS))) {
    par(mar=c(4.2,4.8,2.4,1),mgp=c(2.7,0.7,0),col.axis=INK,col.lab=INK)
    z <- cand[cand$dataset==DS$dataset[i],]
    sc <- if(DS$target[i]=='TUB') 1000 else 1
    y <- z$CV_MSEP/sc
    plot(z$Full_R2_v5,y,type='n',las=1,bty='l',xlab='Full-data R2',
      ylab=if(sc>1) expression('CV-MSEP (10'^3*' kg'^2*' ha'^-2*')') else expression('CV-MSEP (kg'^2*' ha'^-2*')'),
      main=sub('_','-',DS$dataset[i]),font.main=1,col.main=INK)
    abline(h=pretty(y),v=pretty(z$Full_R2_v5),col=GRID,lwd=0.6)
    b <- which.min(z$CV_MSEP)
    abline(h=(z$CV_MSEP[b]+z$fold_MSEP_SE[b])/sc,lty=3,col='gray45')
    points(z$Full_R2_v5,y,pch=MODEL_PCH[z$model_id],col=MODEL_COL[z$model_id],cex=ifelse(z$model_id %in% c('M1','M2'),1.4,1))
    l <- lev[lev$dataset==DS$dataset[i],]
    k <- match(l$config_id,z$config_id)
    points(z$Full_R2_v5[k],y[k],pch=21,cex=2.4,col=INK,lwd=1.4)
    text(z$Full_R2_v5[k],y[k],LEVEL_MARK[l$level],pos=c(2,3,4),offset=0.9,cex=0.8,col=INK,font=2)
  }
  par(mar=c(0,0,0,0)); plot.new()
  legend('center',ncol=3,bty='n',text.col=INK,cex=0.8,
    legend=c(lab_long(names(MODEL_COL)),if(NAMES_MODE) 'scenario (AF, CV, IC)' else 'level (O, Opt, U)','1 SE above the lowest CV-MSEP'),
    col=c(MODEL_COL,INK,'gray45'),pch=c(MODEL_PCH,21,NA),lty=c(NA,NA,NA,NA,NA,3),pt.cex=c(1.2,1.2,1,1,2,NA))
}
for(dev in c('png','pdf')) {
  f <- file.path(FIG,paste0('FIG_O3_CONFIG_R2_MSEP.',dev))
  if(dev=='png') png(f,width=8*300,height=7.4*300,res=300) else pdf(f,width=8,height=7.4)
  fig_cfg(); invisible(dev.off())
}
cat('\n===== OBJECTIVE 3 | MODEL LEVELS v6 =====\n')
print(lev[,c('dataset','level','config_id','setting','model_source','Full_R2_v5','Full_R2','CV_RMSEP','CV_R2','rank_CV_MSEP','rank_Full_R2_v5')],
  row.names=FALSE,digits=3)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 3 STEP 1 (levels v6)
############################################################
