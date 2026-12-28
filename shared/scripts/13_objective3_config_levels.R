############################################################
# SHARED | OBJECTIVE 3 | STEP 1 | MODEL LEVELS AT CONFIGURATION LEVEL
# CSU style - ASCII source for Windows RStudio
# Runs AFTER Modules A and C of all four datasets. Replaces
# 06_objective3_model_levels.R (model-level picks, plan v3).
# Plan v4 (the user's decisions, 2026-10-23): the levels are chosen among
# every tuned configuration, not among the selected models, so one learner
# can be Overfitted and Optimal fitted at different settings. Per dataset the
# candidates are 67: M1 GLM-TOPO, M2 GLM-TOP-RANKED, M3 GLM-TOPO + CART at
# 30 settings (minbucket x cap) and M4 GLM-TOPO + RF at 35 (nodesize x mtry).
#  - Out-of-sample metrics come from Module A's OOF predictions (repeated
#    10-fold x 100 on all plots = 1000 folds, plan v5): CV-MSEP (mean over repetitions,
#    as Module A ranks), CV-R2 (pooled), G, the SE of the fold MSEPs,
#    calibration line (observed ~ OOF predicted) and top-20% bias. These are
#    tuning-CV values, not nested CV: the setting is not selected inside an
#    outer loop (the configuration is fixed per row).
#  - Every configuration is refitted on all 119 plots with Module C's
#    definitions and seed (RF: SEED + 300001, importance = TRUE), giving the
#    full-data R2 and optimism = full-data R2 - CV-R2. The refit of the
#    configuration Module A selected must reproduce Module C exactly.
#  - Overfitted     = the largest optimism (Hastie et al. 2009; Harrell 2015).
#  - Optimal fitted = the lowest CV-MSEP among the tuned configurations,
#                     leaving out GLM-TOPO and configurations equivalent to it:
#                     CART with one leaf in every CV fold, or any configuration
#                     whose full-data fit equals GLM-TOPO's (a one-leaf CART, or
#                     GLM-TOP-RANKED whose full-data winner is T alone), because
#                     its map would equal GLM-TOPO's. Ties follow Module A's rules.
#  - Underfitted    = GLM-TOPO (M1), the reference (the user; no null model).
#  - The calibration line of each level (bias sensitivity, script 08) is the
#    Module A OOF line of that configuration, because a configuration may not
#    be the one Module B validated (the user, 2026-10-23).
# Writes OBJ3_CONFIG_CANDIDATES.csv, OBJ3_MODEL_LEVELS.csv,
# OBJ3_CONFIG_FULLFIT_PLOTS.csv, OBJ3_LEVEL_MODELS.rds (fitted level models
# for the maps) and FIG_O3_CONFIG_MSEP_OPTIMISM.
# --names: the figure labels models by full name (figures_names/); fits nothing.
# --smoke: code check on the Module A/C smoke outputs (1 repetition), written to
# output/OBJECTIVE3_TEST; cannot be reported.
# O3-8 2026-10-24: plan v5, Module A with 100 repetitions (REPS 100; O3-7 had 30).
# Date: 2026-10-23  Version: O3-7
############################################################
cat('\nRUNNING 13_objective3_config_levels.R | Version O3-8\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))
for(pkg in c('rpart','randomForest','MuMIn'))
  if(!requireNamespace(pkg,quietly=TRUE)) stop(paste0('Install package: install.packages("',pkg,'")'))

# SECTION 1. Settings and inputs.
DS <- data.frame(dataset=c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB'),
  period=c('DEC','JUN','DEC','JUN'),target=c('TUB','TUB','AFB','AFB'),
  infile=c('../DEC_TUB/input/dec_understory.csv','../JUN_TUB/input/jun_understory.csv',
           '../DEC_AFB/input/dec_forage.csv','../JUN_AFB/input/jun_forage.csv'),
  response=c('biomass','biomass','available','available'),stringsAsFactors=FALSE)
SEED <- 20261018L
RF_SEED_FINAL <- 300001L                 # Module C's final RF seed (M4)
NTREE <- 100L
SMOKE <- '--smoke' %in% commandArgs(trailingOnly=TRUE)
REPS <- if(SMOKE) 1L else 100L; K <- 10L   # plan v5 (O3-7: 30)
UPPER_FRACTION <- 0.2
TOPO <- c('x_utm','y_utm','slope','elevation')
RESID_X <- c(TOPO,'B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12','VV','VH','bsi','evi','mndwi','ndvi')
UNDERFITTED <- 'M1'
LEVELS <- c('Overfitted','Optimal fitted','Underfitted')
OUT <- if(SMOKE) 'output/OBJECTIVE3_TEST' else 'output/OBJECTIVE3'
NAMES_MODE <- '--names' %in% commandArgs(trailingOnly=TRUE)
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,if(NAMES_MODE) 'figures_names' else 'figures')
for(p in c(TAB,FIG)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
REG <- read.csv('model_definitions.csv',stringsAsFactors=FALSE)
MODEL_NAMES <- setNames(REG$model,REG$model_id)
if(!identical(REG$model_id,paste0('M',1:4)) || !identical(REG$residual_learner,c('none','none','CART','RF')))
  stop('model_definitions.csv must hold the plan v4 models M1-M4')
TEST <- if(SMOKE) '_TEST' else ''
a_file <- function(ds,f) file.path('..',ds,'output',paste0('MODULE_A_',ds,TEST),f)
c_file <- function(ds,f) file.path('..',ds,'output',paste0('MODULE_C_FINAL_',ds,TEST),f)

# Same definitions as Modules A and C.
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
  if(is.null(best) || count_leaves(best)>cap) stop('CART pruning violates maximum terminal nodes')
  best
}
config_id <- function(model,g) ifelse(model %in% c('M1','M2'),model,sprintf('%sc%02d',model,g))
config_label <- function(model,minbucket,cap,nodesize,mtry) ifelse(model=='M3',
  sprintf('minbucket %d, cap %d',minbucket,cap),ifelse(model=='M4',
  sprintf('nodesize %d, mtry %d',nodesize,mtry),'none'))

if(!NAMES_MODE) {
# SECTION 2. Per dataset: CV metrics per configuration, full-data refits, levels.
cand_rows <- list(); level_rows <- list(); fit_rows <- list(); level_models <- list(); checks <- list()
for(i in seq_len(nrow(DS))) {
  ds <- DS$dataset[i]; resp <- DS$response[i]
  d <- read.csv(DS$infile[i],stringsAsFactors=FALSE,check.names=FALSE)
  obs <- d[[resp]]
  oof <- read.csv(a_file(ds,'ALL_TUNING_OOF_PREDICTIONS.csv'),stringsAsFactors=FALSE)
  audit <- read.csv(a_file(ds,'AUDIT_CHECKS.csv'),stringsAsFactors=FALSE)
  if(!all(audit$pass %in% c(TRUE,NA)) || !all(audit$pass[1:2] %in% TRUE)) stop(paste(ds,': Module A audits not all TRUE'))
  if(max(oof$repetition)!=REPS) stop(paste(ds,': Module A must have',REPS,'repetitions'))
  cart_grid <- read.csv(a_file(ds,'CART_TUNING_GRID.csv')); cart_grid$configuration <- seq_len(nrow(cart_grid))
  rf_grid <- read.csv(a_file(ds,'RF_TUNING_GRID.csv')); rf_grid$configuration <- seq_len(nrow(rf_grid))
  best_a <- read.csv(a_file(ds,'BEST_TUNING_PARAMETERS.csv'),stringsAsFactors=FALSE)
  bundle <- readRDS(c_file(ds,'FINAL_MODEL_BUNDLE.rds'))
  cfit <- read.csv(c_file(ds,'FULL_DATA_PLOT_PREDICTIONS.csv'),stringsAsFactors=FALSE)
  if(!identical(cfit$plot,d$plot) || !identical(bundle$residual_predictors,RESID_X))
    stop(paste(ds,': Module C plot order or residual predictors differ'))
  upper_cut <- quantile(obs,1-UPPER_FRACTION,names=FALSE)
  sst <- sum((obs-mean(obs))^2)
  # Full-data pieces shared by every configuration (Module C's M1 and M2).
  base_hat <- as.numeric(predict(bundle$m1$fit,newdata=d,type='response'))
  resid_b <- obs-base_hat
  m2_hat <- as.numeric(predict(bundle$m2,newdata=d,type='response'))
  cart_data <- d[,RESID_X,drop=FALSE]; cart_data$glm_resid <- resid_b
  grown <- list()
  keys <- unique(oof[,c('model','configuration')])
  keys <- keys[order(match(keys$model,REG$model_id),keys$configuration),]
  fits_ds <- data.frame(plot=d$plot,observed=obs)
  for(k in seq_len(nrow(keys))) {
    m <- keys$model[k]; g <- keys$configuration[k]
    z <- oof[oof$model==m & oof$configuration==g,]
    # CV metrics (Module A definitions: MSEP per repetition, then mean).
    rep_msep <- tapply((z$observed-z$predicted)^2,z$repetition,mean)
    rep_ref <- tapply((z$observed-z$reference)^2,z$repetition,mean)
    fold_msep <- tapply((z$observed-z$predicted)^2,paste(z$repetition,z$fold),mean)
    if(length(rep_msep)!=REPS || length(fold_msep)!=REPS*K) stop(paste(ds,m,g,': incomplete OOF'))
    e <- z$observed-z$predicted
    cal <- coef(lm(observed~predicted,data=z))
    up <- z$observed>upper_cut
    # Full-data refit with Module C's definitions.
    s_cart <- cart_grid[cart_grid$configuration==g,]; s_rf <- rf_grid[rf_grid$configuration==g,]
    learner <- NULL; full_leaves <- NA_integer_
    if(m=='M1') yhat <- base_hat else if(m=='M2') yhat <- m2_hat else if(m=='M3') {
      b <- as.character(s_cart$minbucket)
      if(is.null(grown[[b]])) grown[[b]] <- rpart::rpart(reformulate(RESID_X,response='glm_resid'),
        data=cart_data,method='anova',control=rpart::rpart.control(minbucket=s_cart$minbucket,
          minsplit=2L*s_cart$minbucket,cp=0,xval=0,maxdepth=30))
      learner <- prune_to_cap(grown[[b]],s_cart$max_terminal_nodes)
      full_leaves <- count_leaves(learner)
      yhat <- base_hat+as.numeric(predict(learner,newdata=d[,RESID_X,drop=FALSE]))
    } else {
      set.seed(SEED+RF_SEED_FINAL)
      learner <- randomForest::randomForest(x=d[,RESID_X,drop=FALSE],y=resid_b,ntree=NTREE,
        nodesize=s_rf$nodesize,mtry=s_rf$mtry,importance=TRUE,keep.forest=TRUE)
      yhat <- base_hat+as.numeric(predict(learner,newdata=d[,RESID_X,drop=FALSE]))
    }
    id <- config_id(m,g)
    fits_ds[[id]] <- yhat
    level_models[[ds]][[id]] <- list(model_id=m,configuration=g,learner=learner)
    cand_rows[[length(cand_rows)+1L]] <- data.frame(dataset=ds,period=DS$period[i],target=DS$target[i],
      model_id=m,model=MODEL_NAMES[[m]],configuration=g,config_id=id,
      minbucket=if(m=='M3') s_cart$minbucket else NA_integer_,
      max_terminal_nodes=if(m=='M3') s_cart$max_terminal_nodes else NA_integer_,
      nodesize=if(m=='M4') s_rf$nodesize else NA_integer_,mtry=if(m=='M4') s_rf$mtry else NA_integer_,
      CV_MSEP=mean(rep_msep),CV_RMSEP=sqrt(mean(rep_msep)),CV_MAE=mean(abs(e)),CV_Bias=mean(e),
      CV_R2=1-sum(e^2)/(REPS*sst),CV_G=1-mean(rep_msep)/mean(rep_ref),
      fold_MSEP_SE=sd(fold_msep)/sqrt(length(fold_msep)),
      Calibration_intercept=unname(cal[1]),Calibration_slope=unname(cal[2]),
      Top20_Bias=mean(e[up]),
      cv_mean_leaves=if(m=='M3') mean(z$realized_leaves) else NA_real_,
      cv_no_split_all=if(m=='M3') all(z$realized_leaves==1L) else FALSE,
      full_leaves=full_leaves,full_no_split=if(m=='M3') full_leaves==1L else FALSE,
      full_fit_equals_M1=max(abs(yhat-base_hat))<1e-8,
      Full_R2=1-sum((obs-yhat)^2)/sst,Full_RMSE=sqrt(mean((obs-yhat)^2)),
      module_A_selected=m %in% c('M1','M2') || (m %in% best_a$model_id &&
        ((m=='M3' && s_cart$minbucket==best_a$minbucket[best_a$model_id=='M3'] &&
          s_cart$max_terminal_nodes==best_a$max_terminal_nodes[best_a$model_id=='M3']) ||
         (m=='M4' && s_rf$nodesize==best_a$nodesize[best_a$model_id=='M4'] &&
          s_rf$mtry==best_a$mtry[best_a$model_id=='M4']))),stringsAsFactors=FALSE)
  }
  cand <- do.call(rbind,cand_rows[vapply(cand_rows,function(x) x$dataset[1]==ds,logical(1))])
  if(nrow(cand)!=67L) stop(paste(ds,': expected 67 configurations'))
  # The refit of each Module A selection must reproduce Module C exactly.
  for(k in which(cand$module_A_selected)) {
    dev <- max(abs(fits_ds[[cand$config_id[k]]]-cfit[[paste0(cand$model_id[k],'_fullfit')]]))
    checks[[length(checks)+1L]] <- data.frame(dataset=ds,config_id=cand$config_id[k],
      check='refit equals Module C fitted values',max_abs_difference=dev)
    if(dev>1e-8) stop(paste(ds,cand$config_id[k],': refit does not reproduce Module C'))
  }
  # Module A's own summary must match the recomputed CV-MSEP.
  ta <- rbind(read.csv(a_file(ds,'REFERENCE_PIPELINES_CV.csv'))[,c('model','configuration','mean_CV_MSEP')],
    read.csv(a_file(ds,'TABLE_S1_CART_TUNING.csv'))[,c('model','configuration','mean_CV_MSEP')],
    read.csv(a_file(ds,'TABLE_S2_RF_TUNING.csv'))[,c('model','configuration','mean_CV_MSEP')])
  mm <- merge(cand[,c('model_id','configuration','CV_MSEP')],ta,by.x=c('model_id','configuration'),
    by.y=c('model','configuration'))
  if(nrow(mm)!=67L || max(abs(mm$CV_MSEP-mm$mean_CV_MSEP))>1e-6) stop(paste(ds,': CV-MSEP differs from Module A'))
  checks[[length(checks)+1L]] <- data.frame(dataset=ds,config_id='all 67',
    check='CV-MSEP equals Module A tuning tables',max_abs_difference=max(abs(mm$CV_MSEP-mm$mean_CV_MSEP)))

  # SECTION 3. The three levels.
  cand$optimism <- cand$Full_R2-cand$CV_R2
  best <- which.min(cand$CV_MSEP)
  cand$within_1SE_of_lowest <- cand$CV_MSEP<=cand$CV_MSEP[best]+cand$fold_MSEP_SE[best]
  cand$baseline_equivalent <- cand$model_id=='M1' | cand$cv_no_split_all | cand$full_fit_equals_M1
  # Module A's tie rules: CART fewer leaves then larger minbucket; RF larger nodesize then smaller mtry;
  # GLMs before CART before RF.
  tie <- order(cand$CV_MSEP,match(cand$model_id,REG$model_id),cand$max_terminal_nodes,-cand$minbucket,
    -cand$nodesize,cand$mtry)
  opt_pool <- tie[!cand$baseline_equivalent[tie]]
  opt_narrow <- tie[!(cand$model_id=='M1' | cand$cv_no_split_all)[tie]][1]
  k_lev <- c(Overfitted=which.max(cand$optimism),`Optimal fitted`=opt_pool[1],
    Underfitted=match(UNDERFITTED,cand$config_id))
  rule <- c(Overfitted='largest optimism (full-data R2 - CV-R2) among the 67 configurations',
    `Optimal fitted`='lowest CV-MSEP among the configurations, excluding GLM-TOPO and configurations equivalent to it',
    Underfitted='GLM-TOPO (reference)')
  for(level in LEVELS) {
    k <- k_lev[[level]]
    level_rows[[length(level_rows)+1L]] <- data.frame(dataset=ds,period=DS$period[i],target=DS$target[i],
      level=level,rule=rule[[level]],model_id=cand$model_id[k],model=cand$model[k],
      config_id=cand$config_id[k],configuration=cand$configuration[k],
      setting=config_label(cand$model_id[k],cand$minbucket[k],cand$max_terminal_nodes[k],cand$nodesize[k],cand$mtry[k]),
      Full_R2=cand$Full_R2[k],CV_RMSEP=cand$CV_RMSEP[k],CV_R2=cand$CV_R2[k],CV_G=cand$CV_G[k],
      optimism=cand$optimism[k],Top20_Bias=cand$Top20_Bias[k],
      Calibration_intercept=cand$Calibration_intercept[k],Calibration_slope=cand$Calibration_slope[k],
      within_1SE_of_lowest=cand$within_1SE_of_lowest[k],module_A_selected=cand$module_A_selected[k],
      full_leaves=cand$full_leaves[k],
      optimal_if_only_cv_no_split_excluded=if(level=='Optimal fitted') cand$config_id[opt_narrow] else NA_character_,
      stringsAsFactors=FALSE)
  }
  cand$level <- ''
  for(level in LEVELS) cand$level[k_lev[[level]]] <- ifelse(cand$level[k_lev[[level]]]=='',level,
    paste(cand$level[k_lev[[level]]],level,sep='; '))
  cand_rows[vapply(cand_rows,function(x) x$dataset[1]==ds,logical(1))] <- NULL
  cand_rows[[length(cand_rows)+1L]] <- cand
  fit_rows[[ds]] <- fits_ds
  level_models[[ds]] <- c(list(m1=bundle$m1,m2=bundle$m2,residual_predictors=RESID_X),
    level_models[[ds]][cand$config_id[k_lev]])
  cat(sprintf('%s: Overfitted %s | Optimal fitted %s | Underfitted %s\n',ds,
    cand$config_id[k_lev[1]],cand$config_id[k_lev[2]],cand$config_id[k_lev[3]]))
}
cand <- do.call(rbind,cand_rows); rownames(cand) <- NULL
lev <- do.call(rbind,level_rows)
lev$same_config_as <- vapply(seq_len(nrow(lev)),function(k) {
  o <- lev$level[lev$dataset==lev$dataset[k] & lev$level!=lev$level[k] & lev$config_id==lev$config_id[k]]
  if(length(o)) paste(o,collapse='; ') else '' },'')
write.csv(cand,file.path(TAB,'OBJ3_CONFIG_CANDIDATES.csv'),row.names=FALSE)
write.csv(lev,file.path(TAB,'OBJ3_MODEL_LEVELS.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(TAB,'OBJ3_CONFIG_CHECKS.csv'),row.names=FALSE)
# Full-data fitted values of every configuration at the 119 plots (long form).
fit_long <- do.call(rbind,lapply(names(fit_rows),function(ds) {
  f <- fit_rows[[ds]]; ids <- setdiff(names(f),c('plot','observed'))
  data.frame(dataset=ds,plot=rep(f$plot,length(ids)),observed=rep(f$observed,length(ids)),
    config_id=rep(ids,each=nrow(f)),fitted=unlist(f[ids],use.names=FALSE)) }))
write.csv(fit_long,file.path(TAB,'OBJ3_CONFIG_FULLFIT_PLOTS.csv'),row.names=FALSE)
saveRDS(level_models,file.path(TAB,'OBJ3_LEVEL_MODELS.rds'))
cat('PASS: Module A selections refitted equal Module C; CV-MSEP equals Module A tables.\n')
}

# SECTION 4. Figure: CV-MSEP against optimism for all 67 configurations.
cand <- read.csv(file.path(TAB,'OBJ3_CONFIG_CANDIDATES.csv'),stringsAsFactors=FALSE)
lev <- read.csv(file.path(TAB,'OBJ3_MODEL_LEVELS.csv'),stringsAsFactors=FALSE)
INK <- '#3d3d3a'; GRID <- 'gray88'
MODEL_COL <- c(M1='#2a78d6',M2='#eb6834',M3='#1baf7a',M4='#6250d6')
MODEL_PCH <- c(M1=16,M2=17,M3=15,M4=18)
LEVEL_MARK <- c(Overfitted='O',`Optimal fitted`='Opt',Underfitted='U')
lab_long <- function(id) if(NAMES_MODE) unname(MODEL_NAMES[id]) else paste(id,MODEL_NAMES[id])
fig_cfg <- function() {
  layout(rbind(matrix(1:4,2,2,byrow=TRUE),5),heights=c(1,1,0.22))
  for(i in seq_len(nrow(DS))) {
    par(mar=c(4.2,4.8,2.4,1),mgp=c(2.7,0.7,0),col.axis=INK,col.lab=INK)
    z <- cand[cand$dataset==DS$dataset[i],]
    sc <- if(DS$target[i]=='TUB') 1000 else 1
    y <- z$CV_MSEP/sc
    plot(z$optimism,y,type='n',las=1,bty='l',xlab='Optimism (full-data R2 - CV-R2)',
      ylab=if(sc>1) expression('CV-MSEP (10'^3*' kg'^2*' ha'^-2*')') else expression('CV-MSEP (kg'^2*' ha'^-2*')'),
      main=sub('_','-',DS$dataset[i]),font.main=1,col.main=INK)
    abline(h=pretty(y),v=pretty(z$optimism),col=GRID,lwd=0.6)
    b <- which.min(z$CV_MSEP)
    abline(h=(z$CV_MSEP[b]+z$fold_MSEP_SE[b])/sc,lty=3,col='gray45')
    points(z$optimism,y,pch=MODEL_PCH[z$model_id],col=MODEL_COL[z$model_id],cex=ifelse(z$model_id %in% c('M1','M2'),1.4,1))
    l <- lev[lev$dataset==DS$dataset[i],]
    k <- match(l$config_id,z$config_id)
    points(z$optimism[k],y[k],pch=21,cex=2.4,col=INK,lwd=1.4)
    text(z$optimism[k],y[k],LEVEL_MARK[l$level],pos=c(2,3,4),offset=0.9,cex=0.8,col=INK,font=2)
  }
  par(mar=c(0,0,0,0)); plot.new()
  legend('center',ncol=3,bty='n',text.col=INK,cex=0.8,
    legend=c(lab_long(names(MODEL_COL)),'level (O, Opt, U)','1 SE above the lowest CV-MSEP'),
    col=c(MODEL_COL,INK,'gray45'),pch=c(MODEL_PCH,21,NA),lty=c(NA,NA,NA,NA,NA,3),pt.cex=c(1.2,1.2,1,1,2,NA))
}
for(dev in c('png','pdf')) {
  f <- file.path(FIG,paste0('FIG_O3_CONFIG_MSEP_OPTIMISM.',dev))
  if(dev=='png') png(f,width=8*300,height=7.4*300,res=300) else pdf(f,width=8,height=7.4)
  fig_cfg(); invisible(dev.off())
}

cat('\n===== OBJECTIVE 3 | MODEL LEVELS (configuration level) =====\n')
print(lev[,c('dataset','level','config_id','setting','Full_R2','CV_RMSEP','CV_R2','optimism','Calibration_slope')],
  row.names=FALSE,digits=3)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 3 STEP 1
############################################################
