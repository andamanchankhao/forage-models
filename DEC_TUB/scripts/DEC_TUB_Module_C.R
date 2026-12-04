############################################################
# DEC-TUB | MODULE C | FINAL FULL-DATA FITTING (M1-M4)
# CSU style - ASCII only for Windows RStudio
# Version C-R5 | 2026-10-24 | plan v5: Module A with 100 repetitions picks the
# settings; the code is C-R4's. Section 13 checks the fits against C-R4 (the v4
# archive): M1/M2 always, M3/M4 when Module A chose the same settings.
# C-R4 | 2026-10-23 | plan v4: four models (C-R3 2026-10-21 had
# M1-M7; C-R2 VIF set, ntree 500; C-R1 2026-10-20 had M1-M5)
# Changes from C-R3: the GLM-TOPO-Q family (old M2, M6, M7) is dropped;
# M1 GLM-TOPO, M2 GLM-TOP-RANKED (old M3), M3 GLM-TOPO + CART (old M4),
# M4 GLM-TOPO + RF (old M5, same final seed). Section 13 checks the fits
# against C-R3: M1/M2 always, M3/M4 when Module A chose the same settings.
# Based on Version C1 (2026-10-18; _archive/received_2026-10-20).
# Follows Module A tuning and Module B nested validation.
# THIS IS NOT A NEW CROSS-VALIDATION PROCEDURE: every statistic here
# is apparent (training/full-data) fit, never predictive accuracy.
# Changes from C1: four registry pipelines; CART/RF (M3/M4) on the M1
# baseline, with all 20 predictors (no F, no NDBI), ntree 100;
# M2 = full-data AICc ranking (reference; Module B re-ranks per fold);
# formulas, scaling, settings, package versions and script hash exported;
# plot file joins full-data fits, Module B OOF and bias groups.
# Run in RStudio, or: Rscript DEC_TUB/scripts/DEC_TUB_Module_C.R [--smoke]
############################################################
cat('\nRUNNING DEC_TUB_Module_C.R | Version C-R5\n')
# Working directory: the project root Forage_Models_ModuleABC-201026/ (the folder
# holding Forage_Models_ModuleABC.Rproj); the script works inside DEC_TUB/.
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'DEC_TUB'))
for (pkg in c('rpart','randomForest','MuMIn')) {
  if (!requireNamespace(pkg,quietly=TRUE))
    stop(paste('Please install package:',pkg))
}

# 1. Input and output locations (--smoke reads the smoke outputs of A and B).
SMOKE <- '--smoke' %in% commandArgs(trailingOnly=TRUE)
PERIOD <- 'DEC'
RESPONSE <- 'biomass'
LABEL <- 'TUB'
INFILE <- 'input/dec_understory.csv'
SELECTION_FILE <- '../shared/selected_predictors.csv'
REGISTRY_FILE <- '../shared/model_definitions.csv'
CANDIDATE_FILE <- '../shared/objective1_candidate_models.csv'
MODULE_A <- if(SMOKE) 'output/MODULE_A_DEC_TUB_TEST/BEST_TUNING_PARAMETERS.csv' else
  'output/MODULE_A_DEC_TUB/BEST_TUNING_PARAMETERS.csv'
MODULE_B_DIR <- if(SMOKE) 'output/MODULE_B_SMOKE_TEST' else 'output/MODULE_B_NESTED_CV'
MODULE_B <- file.path(MODULE_B_DIR,'NESTED_CV_MODEL_STATISTICS.csv')
MODULE_B_OOF <- file.path(MODULE_B_DIR,'OUTER_OOF_PREDICTIONS.csv')
OUT <- if(SMOKE) 'output/MODULE_C_FINAL_DEC_TUB_TEST' else 'output/MODULE_C_FINAL_DEC_TUB'
ARCHIVE_C <- '../_archive/v4_reps30_2026-10-24/DEC_TUB/output/MODULE_C_FINAL_DEC_TUB'
ARCHIVE_A <- '../_archive/v4_reps30_2026-10-24/DEC_TUB/output/MODULE_A_DEC_TUB'
OLD_ID <- c(M1='M1',M2='M2',M3='M3',M4='M4')
SEED <- 20261018L
NTREE <- 100L                                  # plan v3 (C-R2: 500)
SAVE_PDF <- TRUE
MINBUCKET_GRID <- c(3L,5L,7L,10L,15L)
MAX_LEAVES_GRID <- c(1L,2L,3L,5L,8L,12L)
NODESIZE_GRID <- c(3L,5L,7L,10L,15L)
MTRY_GRID <- c(1L,2L,3L,4L,5L,7L,12L)          # grid of Modules A and B
TOPO <- c('x_utm','y_utm','slope','elevation')
# FALSE means show raw fitted biomass, including any negative values.
# We avoid changing model predictions after tuning without validation.
CLIP_AT_ZERO <- FALSE
if(CLIP_AT_ZERO) stop('CLIP_AT_ZERO must be FALSE for consistency with Modules A/B')
if(!file.exists(MODULE_A)) stop(paste('Module A tuning file missing:',MODULE_A))
if(!SMOKE && !file.exists(MODULE_B)) stop(paste('Module B statistics missing:',MODULE_B))
dir.create(OUT,showWarnings=FALSE,recursive=TRUE)

# 2. Shared definitions: predictors, registry, M2 candidates.
# Residual CART/RF: all 20 predictors (plan v3), independent of the VIF picks.
ALL_GROUPS <- list(
  S2=c('B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12'),
  S1=c('VV','VH'),
  IND=c('bsi','evi','mndwi','ndvi'))
RESID_X <- c(TOPO,unlist(ALL_GROUPS,use.names=FALSE))
if(length(RESID_X)!=20L || anyDuplicated(RESID_X)) stop('Expected 20 distinct residual predictors')
# M2 candidates: VIF-selected members of S2, S1 and IND only.
sel <- read.csv(SELECTION_FILE,stringsAsFactors=FALSE)
if(!all(c('period','predictor','group','selected') %in% names(sel)))
  stop('selected_predictors.csv: unexpected columns')
sel <- sel[sel$period==PERIOD & sel$group %in% names(ALL_GROUPS),,drop=FALSE]
if(nrow(sel)!=16L || !is.logical(sel$selected) || anyNA(sel$selected) ||
   !setequal(sel$predictor,unlist(ALL_GROUPS)))
  stop('selected_predictors.csv: need TRUE/FALSE for the 16 S2/S1/IND predictors of this period')
GROUPS <- lapply(split(sel$predictor[sel$selected],
  factor(sel$group[sel$selected],levels=names(ALL_GROUPS))),as.character)
if(any(lengths(GROUPS)==0L)) stop('Every group (S2, S1, IND) needs a selected predictor')
SELECTED <- unlist(GROUPS,use.names=FALSE)
reg <- read.csv(REGISTRY_FILE,stringsAsFactors=FALSE)
# Residual-learner pipelines: M3 (CART) and M4 (RF) correct M1 (GLM-TOPO).
HYBRIDS <- data.frame(model_id=c('M3','M4'),base=c('TOPO','TOPO'),
  learner=c('CART','RF'),stringsAsFactors=FALSE)
if(!identical(reg$model_id,paste0('M',1:4)) ||
   !identical(reg$baseline,c('TOPO','AICC_RANKED',HYBRIDS$base)) ||
   !identical(reg$residual_learner,c('none','none',HYBRIDS$learner)))
  stop('model_definitions.csv does not match the M1-M4 pipelines coded here')
if(!identical(reg$formula[3:4],rep(reg$formula[1],2L)))
  stop('M3/M4 baseline formula must equal M1')
CART_IDS <- HYBRIDS$model_id[HYBRIDS$learner=='CART']
RF_IDS <- HYBRIDS$model_id[HYBRIDS$learner=='RF']
# Final RF seed: M4 keeps that of C-R3's M5 (same pipeline).
RF_SEED_FINAL <- c(M4=300001L)
MODEL_IDS <- reg$model_id
MODEL_NAMES <- setNames(reg$model,reg$model_id)
BASE_FORMULA <- as.formula(paste(RESPONSE,'~',reg$formula[1]))
if(!identical(all.vars(BASE_FORMULA)[-1],TOPO))
  stop('Registry baseline formula must use TOPO only')
cand <- read.csv(CANDIDATE_FILE,stringsAsFactors=FALSE)
cand_parts <- strsplit(cand$groups,'+',fixed=TRUE)
if(nrow(cand)!=8L || anyDuplicated(cand$candidate_id) ||
   !all(vapply(cand_parts,function(g) g[1]=='T' && !anyDuplicated(g) &&
     all(g %in% c('T',names(GROUPS))),logical(1))))
  stop('objective1_candidate_models.csv: 8 candidates, groups T(+S2)(+S1)(+IND)')
CAND_TERMS <- setNames(lapply(cand_parts,function(g)
  c(TOPO,unlist(GROUPS[setdiff(g,'T')],use.names=FALSE))),cand$candidate_id)
if(any(MTRY_GRID>length(RESID_X))) stop('mtry grid exceeds the number of residual predictors')

# 3. Data audit: never silently discard plots
if(!file.exists(INFILE)) stop(paste('Input missing:',INFILE))
d <- read.csv(INFILE,stringsAsFactors=FALSE,check.names=FALSE)
needed <- c('plot',RESPONSE,RESID_X)
missing_cols <- setdiff(needed,names(d))
if(length(missing_cols)) stop(paste('Missing columns:',paste(missing_cols,collapse=', ')))
if(nrow(d)!=119L) stop(paste('Expected 119 plots but found',nrow(d)))
if(anyDuplicated(d$plot)) stop('Duplicate plot IDs')
if(anyNA(d[,needed,drop=FALSE])) stop('Missing plot, response, or predictors')
if(!all(vapply(d[,c(RESPONSE,RESID_X),drop=FALSE],is.numeric,logical(1))))
  stop('Response and predictors must be numeric')
if(any(!is.finite(as.matrix(d[,c(RESPONSE,RESID_X),drop=FALSE]))))
  stop('Non-finite response or predictors')
if(any(d[[RESPONSE]]<0)) stop('Negative biomass encountered')
if(any(vapply(d[,RESID_X,drop=FALSE],function(z) length(unique(z))<2L,logical(1))))
  stop('Constant predictor encountered')
obs <- d[[RESPONSE]]
cat('Validated',nrow(d),'plots; response biomass in kg/ha.\n')

# 4. Use Module A selections. Never choose parameters from Module B test errors.
selected <- read.csv(MODULE_A,stringsAsFactors=FALSE)
if(nrow(selected)!=nrow(HYBRIDS) || !setequal(selected$model_id,HYBRIDS$model_id))
  stop('Unexpected Module A tuning selection structure (need M3-M4)')
spec <- lapply(setNames(HYBRIDS$model_id,HYBRIDS$model_id),function(id)
  selected[selected$model_id==id,,drop=FALSE])
for(id in CART_IDS) {
  s <- spec[[id]]
  if(anyNA(c(s$minbucket,s$max_terminal_nodes)) || !(s$minbucket %in% MINBUCKET_GRID) ||
     !(s$max_terminal_nodes %in% MAX_LEAVES_GRID))
    stop(paste('Module A selection outside the agreed CART grid:',id))
  cat(sprintf('Module A %s CART: minbucket=%d, maximum leaves=%d\n',id,s$minbucket,s$max_terminal_nodes))
}
for(id in RF_IDS) {
  s <- spec[[id]]
  if(anyNA(c(s$nodesize,s$mtry)) || !(s$nodesize %in% NODESIZE_GRID) || !(s$mtry %in% MTRY_GRID))
    stop(paste('Module A selection outside the agreed RF grid:',id))
  cat(sprintf('Module A %s RF: nodesize=%d, mtry=%d, ntree=%d\n',id,s$nodesize,s$mtry,NTREE))
}
write.csv(selected,file.path(OUT,'FINAL_TUNING_FROM_MODULE_A.csv'),row.names=FALSE)

# 5. Functions: exact same model definitions as Modules A and B.
fit_base <- function(training)
  list(code='TOPO',fit=glm(BASE_FORMULA,data=training,family=gaussian(link='identity')))
pred_base <- function(b,newdata)
  as.numeric(predict(b$fit,newdata=newdata,type='response'))
rank_m2 <- function(training) {
  out <- data.frame(candidate_id=cand$candidate_id,groups=cand$groups,
    n_terms=lengths(CAND_TERMS),AICc=NA_real_)
  for(i in seq_len(nrow(out))) {
    fit <- glm(reformulate(CAND_TERMS[[i]],response=RESPONSE),
               data=training,family=gaussian())
    out$AICc[i] <- MuMIn::AICc(fit)
  }
  out <- out[order(out$AICc,out$n_terms,seq_len(nrow(out))),]
  out$delta_AICc <- out$AICc-out$AICc[1]
  out$rank <- seq_len(nrow(out))
  rownames(out) <- NULL
  out
}
count_leaves <- function(tree) sum(as.character(tree$frame$var)=='<leaf>')
prune_to_cap <- function(tree,cap) {
  cps <- as.numeric(tree$cptable[,'CP'])
  cps <- cps[is.finite(cps) & cps>=0]
  root_cp <- max(cps,0) + max(1,abs(max(cps,0)))
  candidates <- sort(unique(c(0,cps,root_cp)))
  best <- NULL
  best_size <- -1L
  for(cp_value in candidates) {
    z <- rpart::prune(tree,cp=cp_value)
    nleaf <- count_leaves(z)
    if(nleaf<=cap && nleaf>best_size) {
      best <- z
      best_size <- nleaf
    }
  }
  if(is.null(best) || count_leaves(best)>cap)
    stop('CART pruning violates maximum terminal nodes')
  best
}

# 6. M1 on ALL 119 plots; M2 = full-data AICc winner (reference only).
m1_final <- fit_base(d)
yhat <- list(M1=pred_base(m1_final,d))
m2_ranking <- rank_m2(d)
m2_choice <- m2_ranking$candidate_id[1]
m2_final <- glm(reformulate(CAND_TERMS[[m2_choice]],response=RESPONSE),
                data=d,family=gaussian(link='identity'))
yhat$M2 <- as.numeric(predict(m2_final,newdata=d,type='response'))
write.csv(m2_ranking,file.path(OUT,'M2_AICC_RANKING_FULL_DATA.csv'),row.names=FALSE)
cat('\n=== FINAL M1 GLM-TOPO ===\n')
print(summary(m1_final$fit))
cat('\nM2 full-data AICc winner (reference only):',m2_choice,
    cand$groups[cand$candidate_id==m2_choice],'\n')

# 7-8. M3-M4: CART/RF on the M1 residuals, all 20 predictors, with the
# Module A settings.
base_hat <- list(TOPO=yhat$M1)
final <- list(); adjustment <- list(); realized <- list()
for(h in seq_len(nrow(HYBRIDS))) {
  id <- HYBRIDS$model_id[h]; bk <- HYBRIDS$base[h]; s <- spec[[id]]
  resid_b <- obs-base_hat[[bk]]
  if(id %in% CART_IDS) {
    cart_data <- d[,RESID_X,drop=FALSE]
    cart_data$glm_resid <- resid_b
    grown <- rpart::rpart(reformulate(RESID_X,response='glm_resid'),
      data=cart_data,method='anova',
      control=rpart::rpart.control(minbucket=s$minbucket,
        minsplit=2L*s$minbucket,cp=0,xval=0,maxdepth=30))
    final[[id]] <- prune_to_cap(grown,s$max_terminal_nodes)
    realized[[id]] <- count_leaves(final[[id]])
    if(realized[[id]]>s$max_terminal_nodes) stop(paste('CART cap violated after final fit:',id))
    adjustment[[id]] <- as.numeric(predict(final[[id]],newdata=d[,RESID_X,drop=FALSE]))
    cat(sprintf('\n=== FINAL CART (%s %s) ===\n',id,MODEL_NAMES[[id]]))
    cat('Requested cap:',s$max_terminal_nodes,' Realized leaves:',realized[[id]],'\n')
    print(final[[id]])
  } else {
    set.seed(SEED+RF_SEED_FINAL[[id]])
    final[[id]] <- randomForest::randomForest(x=d[,RESID_X,drop=FALSE],y=resid_b,
       ntree=NTREE,nodesize=s$nodesize,mtry=s$mtry,importance=TRUE,keep.forest=TRUE)
    # Explicit newdata produces IN-SAMPLE fitted predictions, not OOB predictions.
    adjustment[[id]] <- as.numeric(predict(final[[id]],newdata=d[,RESID_X,drop=FALSE]))
    cat(sprintf('\n=== FINAL RF (%s %s) ===\n',id,MODEL_NAMES[[id]]))
    print(final[[id]])
  }
  yhat[[id]] <- base_hat[[bk]]+adjustment[[id]]
}
yhat <- yhat[MODEL_IDS]

# 9. Plot file: observed, full-data fits, Module B OOF and bias groups.
fits <- data.frame(plot=d$plot,x_utm=d$x_utm,y_utm=d$y_utm,observed=obs)
for(m in MODEL_IDS) fits[[paste0(m,'_fullfit')]] <- yhat[[m]]
for(m in MODEL_IDS) fits[[paste0(m,'_fullfit_residual')]] <- obs-yhat[[m]]
for(id in HYBRIDS$model_id) fits[[paste0(id,'_residual_correction')]] <- adjustment[[id]]
SCHEMES <- list(
  tertile=list(probs=c(0,1/3,2/3,1),labels=c('Low','Medium','High')),
  quintile=list(probs=seq(0,1,0.2),labels=paste0('Q',1:5)),
  top20=list(probs=c(0,0.8,1),labels=c('Lower80','Top20')))
for(s in names(SCHEMES)) {
  cuts <- quantile(obs,SCHEMES[[s]]$probs,names=FALSE)
  if(anyDuplicated(cuts)) stop(paste('Cannot create biomass',s,'groups'))
  fits[[paste0('observed_',s)]] <- cut(obs,breaks=cuts,include.lowest=TRUE,
    labels=SCHEMES[[s]]$labels)
}
if(file.exists(MODULE_B_OOF)) {
  oof <- read.csv(MODULE_B_OOF,stringsAsFactors=FALSE)
  if(!setequal(unique(oof$model_id),MODEL_IDS)) stop('Module B OOF models differ from M1-M4')
  for(m in MODEL_IDS) {
    z <- oof[oof$model_id==m,]
    mean_pred <- tapply(z$predicted,z$plot,mean)
    n_pred <- tapply(z$predicted,z$plot,length)
    fits[[paste0(m,'_ModuleB_OOF_mean')]] <- as.numeric(mean_pred[as.character(d$plot)])
    fits[[paste0(m,'_ModuleB_n_OOF')]] <- as.integer(n_pred[as.character(d$plot)])
  }
} else cat('\nModule B OOF file not found; OOF columns omitted.\n')
if(any(!is.finite(as.matrix(fits[,paste0(MODEL_IDS,'_fullfit')]))))
  stop('Non-finite fitted predictions')
write.csv(fits,file.path(OUT,'FULL_DATA_PLOT_PREDICTIONS.csv'),row.names=FALSE)

ref_msep_full <- mean((obs-mean(obs))^2)
model_stats <- function(m,pred) {
  e <- obs-pred
  data.frame(model_id=m,model=MODEL_NAMES[[m]],n_plots=nrow(d),
    Training_R2=1-sum(e^2)/sum((obs-mean(obs))^2),
    Training_MSEP=mean(e^2),
    Training_RMSEP=sqrt(mean(e^2)),
    Training_MAEP=mean(abs(e)),
    Training_Bias=mean(e),
    Full_reference_MSEP=ref_msep_full,
    Full_G=1-mean(e^2)/ref_msep_full)
}
full_stats <- do.call(rbind,lapply(MODEL_IDS,function(m) model_stats(m,yhat[[m]])))
write.csv(full_stats,file.path(OUT,'FULL_DATA_MODEL_STATISTICS.csv'),row.names=FALSE)
cat('\n=== FULL-DATA APPARENT FIT STATISTICS (NOT CV) ===\n')
print(full_stats,row.names=FALSE,digits=5)

# 10. Formulas, coefficients, settings, model objects (README 7.1).
glm_coef <- function(m,fit) {
  s <- summary(fit)$coefficients
  data.frame(model_id=m,term=rownames(s),estimate=s[,1],std_error=s[,2],row.names=NULL)
}
write.csv(rbind(glm_coef('M1',m1_final$fit),glm_coef('M2',m2_final)),
  file.path(OUT,'GLM_COEFFICIENTS.csv'),row.names=FALSE)
write.csv(data.frame(model_id=MODEL_IDS,model=unname(MODEL_NAMES[MODEL_IDS]),
  glm_formula=c(deparse1(formula(m1_final$fit)),deparse1(formula(m2_final)),
    rep(deparse1(formula(m1_final$fit)),2)),
  residual_learner=reg$residual_learner,
  residual_predictors=c('','',rep(paste(RESID_X,collapse=' + '),2))),
  file.path(OUT,'MODEL_FORMULAS.csv'),row.names=FALSE)
par_rows <- data.frame(parameter='M2_full_data_candidate',value=m2_choice)
for(id in CART_IDS) par_rows <- rbind(par_rows,data.frame(
  parameter=paste0(id,c('_minbucket','_max_terminal_nodes','_realized_leaves')),
  value=c(spec[[id]]$minbucket,spec[[id]]$max_terminal_nodes,realized[[id]])))
for(id in RF_IDS) par_rows <- rbind(par_rows,data.frame(
  parameter=paste0(id,c('_nodesize','_mtry')),value=c(spec[[id]]$nodesize,spec[[id]]$mtry)))
par_rows <- rbind(par_rows,data.frame(parameter=c('ntree','seed'),value=c(NTREE,SEED)))
write.csv(par_rows,file.path(OUT,'FINAL_MODEL_PARAMETERS.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(CART_IDS,function(id) { ff <- final[[id]]$frame
  data.frame(model_id=id,node=rownames(ff),variable=as.character(ff$var),n=ff$n,
    residual_mean=ff$yval,row.names=NULL) })),
  file.path(OUT,'CART_FINAL_STRUCTURE.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(RF_IDS,function(id) { imp <- randomForest::importance(final[[id]])
  data.frame(model_id=id,variable=rownames(imp),imp,row.names=NULL,check.names=FALSE) })),
  file.path(OUT,'RF_RESIDUAL_VARIABLE_IMPORTANCE.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(RF_IDS,function(id) data.frame(model_id=id,
  tree=seq_along(final[[id]]$forest$ndbigtree),
  terminal_nodes=as.integer(final[[id]]$forest$ndbigtree+1L)/2))),
  file.path(OUT,'RF_TREE_TERMINAL_NODE_COUNTS.csv'),row.names=FALSE)
# Raster-ready predictor specification: every predictor needs a wall-to-wall layer.
spec_group <- c(rep('TOPO',length(TOPO)),rep(names(ALL_GROUPS),lengths(ALL_GROUPS)))
write.csv(data.frame(predictor=RESID_X,group=spec_group,
  source=c('UTM easting of the cell','UTM northing of the cell',
    'slope from the GLO-30 DEM','GLO-30 DEM elevation',
    c(S2='Sentinel-2 composite band',S1='Sentinel-1 composite backscatter',
      IND='index derived from the Sentinel-2 composite')[spec_group[-(1:4)]]),
  wall_to_wall=TRUE,
  used_by=ifelse(RESID_X %in% TOPO,'M1-M4',ifelse(RESID_X %in% SELECTED,'M2 candidates, M3-M4','M3-M4'))),
  file.path(OUT,'PREDICTOR_SPECIFICATION.csv'),row.names=FALSE)
saveRDS(m1_final,file.path(OUT,'FINAL_M1_GLM_TOPO.rds'))
saveRDS(m2_final,file.path(OUT,'FINAL_M2_GLM_TOP_RANKED_FULLDATA.rds'))
for(id in HYBRIDS$model_id) saveRDS(final[[id]],file.path(OUT,sprintf('FINAL_%s_%s_RESIDUAL_%s.rds',
  id,HYBRIDS$base[HYBRIDS$model_id==id],HYBRIDS$learner[HYBRIDS$model_id==id])))
script_arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
script_md5 <- if(length(script_arg))
  unname(tools::md5sum(sub('^--file=','',script_arg[1]))) else NA_character_
saveRDS(list(version='C-R5',dataset='DEC_TUB',response=RESPONSE,
  m1=m1_final,m2=m2_final,m2_candidate=m2_choice,
  residual_learners=final,hybrids=HYBRIDS,topo=TOPO,selected_predictors=SELECTED,
  residual_predictors=RESID_X,parameters=list(module_A=selected,ntree=NTREE,seed=SEED),
  script_md5=script_md5,session=sessionInfo()),
  file.path(OUT,'FINAL_MODEL_BUNDLE.rds'))
writeLines(c(paste('script md5:',script_md5),capture.output(sessionInfo())),
  file.path(OUT,'SESSION_INFO.txt'))

# 11. Comparison with Module B outer-held-out statistics (Table S5).
if(file.exists(MODULE_B)) {
  nested <- read.csv(MODULE_B,stringsAsFactors=FALSE)
  if(!all(c('model_id','CV_MSEP','CV_RMSEP','CV_MAEP','CV_Bias','CV_R2','CV_G') %in% names(nested)))
    stop('Module B nested statistics file missing expected columns')
  if(!setequal(nested$model_id,MODEL_IDS)) stop('Module B must have exactly M1-M4')
  comparison <- merge(full_stats,nested[,setdiff(names(nested),'model')],
                      by='model_id',all.x=TRUE,sort=FALSE)
  comparison <- comparison[match(MODEL_IDS,comparison$model_id),]
  comparison$Descriptive_MSEP_Difference <- comparison$CV_MSEP-comparison$Training_MSEP
  write.csv(comparison,file.path(OUT,'TABLE_S5_FULLDATA_VS_NESTED_CV.csv'),row.names=FALSE)
  cat('\n=== FULL FIT VS NESTED CV (DIFFERENT TRAINING SIZES) ===\n')
  print(comparison[,c('model_id','model','Training_R2','Training_RMSEP','CV_R2','CV_RMSEP',
    'CV_G','Descriptive_MSEP_Difference')],row.names=FALSE)
} else {
  cat('\nModule B summary not found (smoke run). Comparison skipped.\n')
}

# 12. Figures. Each graph uses the same axis limits across models.
lims <- range(c(obs,unlist(yhat)),finite=TRUE)
pad <- diff(lims)*0.025
lims <- lims+c(-pad,pad)
plot_obs <- function() {
  op <- par(mfrow=c(2,2),mar=c(4.3,4.6,3,1),oma=c(0,0,1.5,0))
  on.exit(par(op))
  for(m in MODEL_IDS) {
    plot(obs,yhat[[m]],xlim=lims,ylim=lims,pch=16,
      col='#2C6FA3',cex=0.75,xlab='Observed TUB (kg/ha)',
      ylab='Full-data fitted TUB (kg/ha)',main=paste(m,MODEL_NAMES[[m]]))
    abline(0,1,col='red',lty=2,lwd=1.5)
  }
  mtext('TRAINING / FULL-DATA FIT - not validation',outer=TRUE,cex=0.9,font=2)
}
plot_resid <- function() {
  op <- par(mfrow=c(2,2),mar=c(4.3,4.6,3,1),oma=c(0,0,1.5,0))
  on.exit(par(op))
  resids <- lapply(yhat,function(pred) obs-pred)
  yl <- range(unlist(resids),finite=TRUE)
  for(m in MODEL_IDS) {
    xx <- yhat[[m]]; yy <- resids[[m]]
    plot(xx,yy,xlim=lims,ylim=yl,pch=16,col='#2C6FA3',cex=0.75,
      xlab='Full-data fitted TUB (kg/ha)',
      ylab='Observed - fitted (kg/ha)',main=paste(m,MODEL_NAMES[[m]]))
    abline(h=0,col='red',lty=2,lwd=1.5)
    if(length(unique(xx))>=5L) lines(stats::lowess(xx,yy,f=2/3),col='#167A41',lwd=2)
  }
  mtext('TRAINING / FULL-DATA FIT - not validation',outer=TRUE,cex=0.9,font=2)
}
png(file.path(OUT,'FIG_FULL_OBS_VS_FITTED.png'),width=2400,height=2300,res=220)
plot_obs(); invisible(dev.off())
png(file.path(OUT,'FIG_FULL_RESIDUAL_VS_FITTED.png'),width=2400,height=2300,res=220)
plot_resid(); invisible(dev.off())
if(SAVE_PDF) {
  pdf(file.path(OUT,'FIG_FULL_OBS_VS_FITTED.pdf'),width=11,height=10.5)
  plot_obs(); invisible(dev.off())
  pdf(file.path(OUT,'FIG_FULL_RESIDUAL_VS_FITTED.pdf'),width=11,height=10.5)
  plot_resid(); invisible(dev.off())
}

# 13. Dataset and prediction integrity report, with the check against C-R4:
# M1 and M2 must reproduce C-R4; M3/M4 must too when Module A chose the same
# settings as A-R4.
repro <- c(M1=NA,M2=NA,M3=NA,M4=NA)
if(!SMOKE && file.exists(file.path(ARCHIVE_C,'FULL_DATA_PLOT_PREDICTIONS.csv'))) {
  old_fit <- read.csv(file.path(ARCHIVE_C,'FULL_DATA_PLOT_PREDICTIONS.csv'))
  old_best <- read.csv(file.path(ARCHIVE_A,'BEST_TUNING_PARAMETERS.csv'))
  if(!identical(old_fit$plot,d$plot)) stop('C-R4 plot order differs')
  for(m in MODEL_IDS) {
    same_spec <- if(m %in% HYBRIDS$model_id) {
      o <- old_best[old_best$model_id==OLD_ID[[m]],]
      isTRUE(all.equal(c(o$minbucket,o$max_terminal_nodes,o$nodesize,o$mtry),
        c(spec[[m]]$minbucket,spec[[m]]$max_terminal_nodes,spec[[m]]$nodesize,spec[[m]]$mtry)))
    } else TRUE
    if(same_spec) {
      repro[[m]] <- max(abs(old_fit[[paste0(OLD_ID[[m]],'_fullfit')]]-yhat[[m]]))<1e-8
      if(!repro[[m]]) stop(paste(m,'does not reproduce C-R4 with the same settings'))
    }
  }
  cat('Check against C-R4 (NA = Module A chose other settings):',
    paste(names(repro),repro,collapse=' '),'\n')
}
audit <- data.frame(check=c('n_plots','distinct_plot_ids','n_residual_predictors',
   paste0(CART_IDS,'_cart_realized_leaves'),paste0(CART_IDS,'_cart_max_leaves'),
   'no_missing_predictions','smoke_run',paste0(MODEL_IDS,'_reproduces_C-R4')),
 value=c(nrow(d),length(unique(d$plot)),length(RESID_X),unlist(realized[CART_IDS]),
         vapply(CART_IDS,function(id) spec[[id]]$max_terminal_nodes,numeric(1)),
         all(is.finite(unlist(yhat))),SMOKE,repro))
write.csv(audit,file.path(OUT,'FINAL_DATA_AUDIT.csv'),row.names=FALSE)
cat('\nPASS: Module C final fitting complete. Output:',normalizePath(OUT),'\n')
cat('Note: all FULL_DATA statistics are apparent training fit, not unbiased prediction accuracy.\n')
