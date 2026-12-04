############################################################
# JUN-TUB | MODULE A | DATA CHECK AND JOINT TUNING
# CSU style - ASCII source for Windows RStudio
# Repeated 10-fold CV x 100; NO outer CV or final full-data fit
# Version A-R5 | 2026-10-24 | plan v5: 100 repetitions (the user's choice)
# Changes from A-R4 (2026-10-23, plan v4, 30 repetitions):
#  - REPS 100 (was 30). Folds are drawn in sequence after set.seed(SEED) and
#    the RF seeds (SEED + 100000*r + 1000*f + g) are unchanged, so repetitions
#    1-30 reproduce A-R4 exactly (checked against the v4 archive in SECTION 7).
# A-R4 2026-10-23 | plan v4: four models, 30 repetitions
# (A-R3 2026-10-21 had M1-M7 and 5 repetitions; A-R2 VIF set, ntree 500;
# A-R1 2026-10-20 had M1-M5)
# Changes from A-R3:
#  - the GLM-TOPO-Q family (old M2, M6, M7) is dropped; renumbered registry
#    M1 GLM-TOPO, M2 GLM-TOP-RANKED (old M3), M3 GLM-TOPO + CART (old M4),
#    M4 GLM-TOPO + RF (old M5);
#  - REPS 30 (was 5). Folds are drawn in sequence after set.seed(SEED) and
#    the RF seeds keep the old M5 offset, so repetitions 1-5 reproduce A-R3
#    exactly (checked against the archive in SECTION 7).
# Based on Version A1 (2026-10-18; _archive/received_2026-10-20).
# Changes from A1:
#  - CART/RF use ALL 20 predictors: TOPO + B2-B12 (with B8A) + VV/VH +
#    bsi/evi/mndwi/ndvi; no NDBI, no forest stand (plan v3);
#  - M2 candidates use the VIF picks of shared/selected_predictors.csv
#    (groups S2, S1, IND; the F rows there are for Objective 1 only);
#  - residual learners (registry in shared/model_definitions.csv):
#    M3/M4 = CART/RF on M1 GLM-TOPO residuals (numbering of plan v4);
#  - M1, M2 scored as reference pipelines (M2 re-ranked by AICc
#    inside each training fold; full-data ranking is reference only);
#  - RF ntree 100; mtry grid fixed at 1/2/3/4/5/7/12 (the A-R1/A-R2 grid);
#  - upper-tail (top 20%) bias reported as a diagnostic only.
# Run in RStudio, or: Rscript JUN_TUB/scripts/JUN_TUB_Module_A.R [--smoke]
############################################################
cat('\nRUNNING JUN_TUB_Module_A.R | Version A-R5\n')
# Working directory: the project root Forage_Models_ModuleABC-201026/ (the folder
# holding Forage_Models_ModuleABC.Rproj); the script works inside JUN_TUB/.
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'JUN_TUB'))
for(pkg in c('rpart','randomForest','MuMIn')) {
  if(!requireNamespace(pkg, quietly=TRUE))
    stop(paste('Install package first: install.packages("',pkg,'")',sep=''))
}

# SECTION 1. Settings. Production unless the Rscript argument --smoke is given.
PRODUCTION <- !('--smoke' %in% commandArgs(trailingOnly=TRUE))
SEED <- 20261018L
K <- 10L
REPS <- if(PRODUCTION) 100L else 1L           # plan v5 (A-R4: 30, A-R3: 5)
NTREE <- 100L                               # plan v3 (A-R2: 500)
PERIOD <- 'JUN'
RESPONSE <- 'biomass'
LABEL <- 'TUB'
INFILE <- 'input/jun_understory.csv'
SELECTION_FILE <- '../shared/selected_predictors.csv'
REGISTRY_FILE <- '../shared/model_definitions.csv'
CANDIDATE_FILE <- '../shared/objective1_candidate_models.csv'
OUT <- if(PRODUCTION) 'output/MODULE_A_JUN_TUB' else 'output/MODULE_A_JUN_TUB_TEST'
# Repetitions 1-30 must reproduce the archived A-R4 run (plan v4, same model IDs).
ARCHIVE_A <- '../_archive/v4_reps30_2026-10-24/JUN_TUB/output/MODULE_A_JUN_TUB'
OLD_ID <- c(M1='M1',M2='M2',M3='M3',M4='M4')
OLD_REPS <- 30L
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
MINBUCKET_GRID <- c(3L,5L,7L,10L,15L)
MAX_LEAVES_GRID <- c(1L,2L,3L,5L,8L,12L)
NODESIZE_GRID <- c(3L,5L,7L,10L,15L)
MTRY_GRID <- c(1L,2L,3L,4L,5L,7L,12L)       # A-R1/A-R2 grid, kept unchanged (plan v3)
TOPO <- c('x_utm','y_utm','slope','elevation')
UPPER_FRACTION <- 0.2                        # top 20% of observed biomass

# SECTION 2. Shared definitions: predictors, registry, M2 candidates.
# Residual CART/RF: all 20 predictors (plan v3), independent of the VIF picks.
ALL_GROUPS <- list(
  S2=c('B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12'),
  S1=c('VV','VH'),
  IND=c('bsi','evi','mndwi','ndvi'))
RESID_X <- c(TOPO,unlist(ALL_GROUPS,use.names=FALSE))
if(length(RESID_X)!=20L || anyDuplicated(RESID_X)) stop('Expected 20 distinct residual predictors')
# M2 candidates: VIF-selected members of S2, S1 and IND only.
if(!file.exists(SELECTION_FILE))
  stop('Run shared/scripts/00_VIF_screening.R and fill selected_predictors.csv first')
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
# RF seed offset: M4 keeps the offset of A-R3's M5 (same pipeline).
RF_SEED_OFFSET <- c(M4=0L)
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

P <- length(RESID_X)
if(any(MTRY_GRID>P)) stop('mtry grid exceeds the number of residual predictors')
CART_GRID <- expand.grid(minbucket=MINBUCKET_GRID,
                         max_terminal_nodes=MAX_LEAVES_GRID)
RF_GRID <- expand.grid(nodesize=NODESIZE_GRID,mtry=MTRY_GRID)
CART_GRID <- CART_GRID[order(CART_GRID$minbucket,CART_GRID$max_terminal_nodes),,drop=FALSE]
RF_GRID <- RF_GRID[order(RF_GRID$nodesize,RF_GRID$mtry),,drop=FALSE]
stopifnot(nrow(CART_GRID)==30L,
          nrow(RF_GRID)==length(NODESIZE_GRID)*length(MTRY_GRID))
write.csv(CART_GRID,file.path(OUT,'CART_TUNING_GRID.csv'),row.names=FALSE)
write.csv(RF_GRID,file.path(OUT,'RF_TUNING_GRID.csv'),row.names=FALSE)
write.csv(data.frame(predictor=RESID_X,
  group=c(rep('TOPO',length(TOPO)),rep(names(ALL_GROUPS),lengths(ALL_GROUPS))),
  used_by=ifelse(RESID_X %in% TOPO,'M1-M4 GLM baselines and M3-M4 residual learners',
    ifelse(RESID_X %in% SELECTED,'M2 candidates (VIF pick) and M3-M4 residual learners',
      'M3-M4 residual learners only'))),
  file.path(OUT,'PREDICTORS_USED.csv'),row.names=FALSE)

# SECTION 3. Validate the raw data (do not silently discard plots).
d <- read.csv(INFILE,stringsAsFactors=FALSE,check.names=FALSE)
required <- c('plot',RESPONSE,RESID_X)
if(length(setdiff(required,names(d)))>0L)
  stop(paste('Missing columns:',paste(setdiff(required,names(d)),collapse=', ')))
if(nrow(d)!=119L) stop(paste('Expected 119 plots, found',nrow(d)))
if(anyNA(d[,required,drop=FALSE])) stop('Missing values in required data')
if(anyDuplicated(d$plot)) stop('Duplicate plot IDs')
if(any(!vapply(d[,c(RESPONSE,RESID_X),drop=FALSE],is.numeric,logical(1))))
  stop('Response and predictors must be numeric')
if(any(!is.finite(as.matrix(d[,c(RESPONSE,RESID_X),drop=FALSE]))))
  stop('Response and predictors must be finite')
if(any(d[[RESPONSE]]<0)) stop('Negative biomass values found')
if(any(vapply(d[,RESID_X,drop=FALSE],function(v) length(unique(v))<2L,logical(1))))
  stop('At least one predictor is constant')
write.csv(data.frame(plot=d$plot,x_utm=d$x_utm,y_utm=d$y_utm,
   biomass=d[[RESPONSE]]),file.path(OUT,'INPUT_AUDIT.csv'),row.names=FALSE)
UPPER_CUT <- quantile(d[[RESPONSE]],1-UPPER_FRACTION,names=FALSE)
cat('Plots:',nrow(d),' Residual predictors:',P,' CART grid:',nrow(CART_GRID),
    ' RF grid:',nrow(RF_GRID),'\n')
cat('M2 VIF picks (',PERIOD,'): ',paste(SELECTED,collapse=', '),'\n',sep='')

# SECTION 4. Generate folds. Plot ID is an identifier, NEVER a split rule.
# Same generator as A1, so the folds equal those of the A1 run.
set.seed(SEED)
FOLDS <- vector('list',REPS)
fold_records <- vector('list',REPS)
for(r in seq_len(REPS)) {
  FOLDS[[r]] <- sample(rep(seq_len(K),length.out=nrow(d)))
  if(length(unique(FOLDS[[r]]))!=K) stop('Not all folds present')
  fold_records[[r]] <- data.frame(plot=d$plot,x_utm=d$x_utm,y_utm=d$y_utm,
                                 repetition=r,fold=FOLDS[[r]])
}
fold_table <- do.call(rbind,fold_records)
write.csv(fold_table,file.path(OUT,'FOLD_ASSIGNMENTS_WITH_UTM.csv'),row.names=FALSE)
if(any(table(fold_table$repetition,fold_table$plot)!=1L))
  stop('Each plot must appear once per repetition')

png(file.path(OUT,'FIG_FOLD_MAP_REP1.png'),width=1800,height=1400,res=220)
plot(d$x_utm,d$y_utm,col=FOLDS[[1]],pch=19,asp=1,
     xlab='UTM Easting',ylab='UTM Northing',
     main='Random CV folds (repetition 1) - not split by Plot ID')
legend('topright',legend=paste('Fold',seq_len(K)),col=seq_len(K),pch=19,cex=0.7)
dev.off()

# SECTION 5. Functions. Every model is fitted inside EACH training fold.
# Baseline GLM (M1 GLM-TOPO).
fit_base <- function(training) list(code='TOPO',fit=glm(BASE_FORMULA,data=training,family=gaussian()))
pred_base <- function(b,newdata)
  as.numeric(predict(b$fit,newdata=newdata,type='response'))
# M2: rank the candidate GLMs by AICc (MuMIn) on the training rows only.
# Ties: fewer terms, then candidate order.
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
fit_m2 <- function(training) {
  ranking <- rank_m2(training)
  best <- ranking$candidate_id[1]
  list(chosen=best,ranking=ranking,
       fit=glm(reformulate(CAND_TERMS[[best]],response=RESPONSE),
               data=training,family=gaussian()))
}
pred_m2 <- function(m,newdata)
  as.numeric(predict(m$fit,newdata=newdata,type='response'))
count_leaves <- function(tree) sum(as.character(tree$frame$var)=='<leaf>')

# Prune by counting REALIZED leaves, never assume CP maps to leaf count.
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
    stop('CART pruning failed to respect max terminal nodes')
  best
}

# Squared-error reference uses the mean of the TRAINING fold.
# Positive bias means mean underprediction.
score <- function(obs,pred) {
  e <- obs-pred
  c(MSEP=mean(e^2),RMSEP=sqrt(mean(e^2)),
    MAEP=mean(abs(e)),Bias=mean(e))
}

# SECTION 6. OOF predictions for M1, M2 and EVERY CART/RF combination.
# A fold's GLMs, AICc ranking, CART and RF are fitted on training plots only.
pieces <- vector('list',REPS*K)
log_parts <- vector('list',REPS*K)
m2_parts <- vector('list',REPS*K)
ix <- 0L
for(r in seq_len(REPS)) {
  for(f in seq_len(K)) {
    ix <- ix+1L
    test_i <- which(FOLDS[[r]]==f)
    train_i <- which(FOLDS[[r]]!=f)
    tr <- d[train_i,,drop=FALSE]
    te <- d[test_i,,drop=FALSE]
    if(length(intersect(tr$plot,te$plot))>0L) stop('TRAIN/TEST LEAKAGE')
    b1 <- fit_base(tr)
    m2 <- fit_m2(tr)
    fits_tr <- list(TOPO=pred_base(b1,tr))
    fits_te <- list(TOPO=pred_base(b1,te))
    # Baseline residuals: targets of CART/RF (M3/M4).
    resid_of <- lapply(fits_tr,function(v) tr[[RESPONSE]]-v)
    base_pred <- rep(mean(tr[[RESPONSE]]),nrow(te))
    output <- vector('list',2L+length(CART_IDS)*nrow(CART_GRID)+length(RF_IDS)*nrow(RF_GRID))
    reference_preds <- list(M1=fits_te$TOPO,M2=pred_m2(m2,te))
    for(oi in 1:2) {
      output[[oi]] <- data.frame(plot=te$plot,repetition=r,fold=f,
        model=MODEL_IDS[oi],configuration=0L,observed=te[[RESPONSE]],
        predicted=reference_preds[[oi]],reference=base_pred,realized_leaves=NA_integer_)
    }
    oi <- 2L
    m2_parts[[ix]] <- data.frame(repetition=r,fold=f,m2$ranking)

    for(h in seq_len(nrow(HYBRIDS))) {
      id <- HYBRIDS$model_id[h]
      resid_tr <- resid_of[[HYBRIDS$base[h]]]
      fit_te <- fits_te[[HYBRIDS$base[h]]]
      if(HYBRIDS$learner[h]=='CART') {
        # CART: grow one maximal tree for each minbucket, prune to each cap.
        for(b in MINBUCKET_GRID) {
          z <- tr[,RESID_X,drop=FALSE]
          z$glm_resid <- resid_tr
          tree <- rpart::rpart(reformulate(RESID_X,response='glm_resid'),
            data=z,method='anova',control=rpart::rpart.control(
              minbucket=b,minsplit=2L*b,cp=0,xval=0,maxdepth=30))
          for(g in which(CART_GRID$minbucket==b)) {
            cap <- CART_GRID$max_terminal_nodes[g]
            small <- prune_to_cap(tree,cap)
            leaves <- count_leaves(small)
            if(leaves>cap) stop(sprintf('CART cap violation: rep %d fold %d',r,f))
            correction <- as.numeric(predict(small,newdata=te[,RESID_X,drop=FALSE]))
            oi <- oi+1L
            output[[oi]] <- data.frame(plot=te$plot,repetition=r,fold=f,
              model=id,configuration=g,observed=te[[RESPONSE]],
              predicted=fit_te+correction,reference=base_pred,
              realized_leaves=leaves)
          }
        }
      } else {
        # RF: seed is deterministic independently of evaluation order.
        for(g in seq_len(nrow(RF_GRID))) {
          set.seed(SEED + 100000L*r + 1000L*f + g + RF_SEED_OFFSET[[id]])
          rf <- randomForest::randomForest(x=tr[,RESID_X,drop=FALSE],y=resid_tr,
            ntree=NTREE,nodesize=RF_GRID$nodesize[g],mtry=RF_GRID$mtry[g],
            importance=FALSE,keep.forest=TRUE)
          correction <- as.numeric(predict(rf,newdata=te[,RESID_X,drop=FALSE]))
          oi <- oi+1L
          output[[oi]] <- data.frame(plot=te$plot,repetition=r,fold=f,
            model=id,configuration=g,observed=te[[RESPONSE]],
            predicted=fit_te+correction,reference=base_pred,
            realized_leaves=NA_integer_)
        }
      }
    }
    if(oi!=length(output)) stop('Unexpected number of configuration predictions')
    pieces[[ix]] <- do.call(rbind,output)
    log_parts[[ix]] <- data.frame(repetition=r,fold=f,n_train=nrow(tr),
      n_validation=nrow(te),M1_train_MSEP=mean(resid_of$TOPO^2),
      M1_validation_MSEP=mean((te[[RESPONSE]]-fits_te$TOPO)^2),M2_chosen=m2$chosen)
    cat(sprintf('Completed repetition %d/%d fold %d/%d | M2 chose %s\n',
      r,REPS,f,K,m2$chosen))
  }
}
oof <- do.call(rbind,pieces)
fold_log <- do.call(rbind,log_parts)
write.csv(fold_log,file.path(OUT,'CV_FOLD_DIAGNOSTICS.csv'),row.names=FALSE)
write.csv(oof,file.path(OUT,'ALL_TUNING_OOF_PREDICTIONS.csv'),row.names=FALSE)
write.csv(do.call(rbind,m2_parts),file.path(OUT,'M2_AICC_RANKING_BY_FOLD.csv'),row.names=FALSE)
# Full-data ranking: REFERENCE ONLY, never a frozen predictive candidate.
write.csv(rank_m2(d),file.path(OUT,'M2_AICC_RANKING_FULL_DATA_REFERENCE.csv'),row.names=FALSE)

# SECTION 7. Audit completeness and compute repetition-level statistics.
expected_rows <- nrow(d)*REPS*(2L+length(CART_IDS)*nrow(CART_GRID)+length(RF_IDS)*nrow(RF_GRID))
if(nrow(oof)!=expected_rows) stop('Wrong number of OOF prediction rows')
keys <- paste(oof$model,oof$configuration,oof$repetition,oof$plot,sep='|')
if(anyDuplicated(keys)) stop('Duplicate prediction for plot/model/config/repetition')
if(any(!is.finite(oof$predicted))) stop('Non-finite predictions')
configs_of <- function(model) if(model %in% CART_IDS) seq_len(nrow(CART_GRID)) else
  if(model %in% RF_IDS) seq_len(nrow(RF_GRID)) else 0L
rep_rows <- list()
ri <- 0L
for(model in MODEL_IDS) {
  for(g in configs_of(model)) {
    for(r in seq_len(REPS)) {
      z <- oof[oof$model==model & oof$configuration==g & oof$repetition==r,]
      if(nrow(z)!=nrow(d)) stop('Missing held-out plot within repetition')
      s <- score(z$observed,z$predicted)
      refm <- mean((z$observed-z$reference)^2)
      ri <- ri+1L
      rep_rows[[ri]] <- data.frame(model=model,configuration=g,repetition=r,
        MSEP=s['MSEP'],RMSEP=s['RMSEP'],MAEP=s['MAEP'],Bias=s['Bias'],
        G=1-s['MSEP']/refm,reference_MSEP=refm)
    }
  }
}
rep_stats <- do.call(rbind,rep_rows)
write.csv(rep_stats,file.path(OUT,'CV_STATISTICS_BY_REPETITION.csv'),row.names=FALSE)
# Repetitions 1-30 against the archived A-R4 run (production only): same folds,
# same seeds, same code for M1-M4.
repro_v3 <- NA
if(PRODUCTION && file.exists(file.path(ARCHIVE_A,'ALL_TUNING_OOF_PREDICTIONS.csv'))) {
  old <- read.csv(file.path(ARCHIVE_A,'ALL_TUNING_OOF_PREDICTIONS.csv'),stringsAsFactors=FALSE)
  old <- old[old$model %in% OLD_ID,]
  old$model <- names(OLD_ID)[match(old$model,OLD_ID)]
  keys <- c('plot','repetition','model','configuration')
  chk <- merge(oof[oof$repetition<=OLD_REPS,c(keys,'predicted')],old[,c(keys,'predicted')],by=keys)
  if(nrow(chk)!=sum(oof$repetition<=OLD_REPS) || max(abs(chk$predicted.x-chk$predicted.y))>1e-8)
    stop('Repetitions 1-30 do not reproduce the archived A-R4 run')
  repro_v3 <- TRUE
  cat('PASS: repetitions 1-30 reproduce the archived A-R4 run exactly (',nrow(chk),'predictions).\n')
}
write.csv(data.frame(check=c('one OOF prediction per plot-repetition-model-configuration',
  'CART realized leaves never exceed the requested cap',
  'repetitions 1-30 reproduce A-R4 (plan v4; NA = not checked)'),
  pass=c(TRUE,TRUE,repro_v3)),file.path(OUT,'AUDIT_CHECKS.csv'),row.names=FALSE)

summaries <- list()
si <- 0L
for(model in MODEL_IDS) {
  for(g in configs_of(model)) {
    z <- rep_stats[rep_stats$model==model & rep_stats$configuration==g,]
    p <- oof[oof$model==model & oof$configuration==g,]
    up <- p$observed>UPPER_CUT
    si <- si+1L
    summaries[[si]] <- data.frame(model=model,model_name=MODEL_NAMES[[model]],
      configuration=g,
      mean_CV_MSEP=mean(z$MSEP),pooled_CV_RMSEP=sqrt(mean(z$MSEP)),
      CV_MAEP=mean(z$MAEP),CV_Bias=mean(z$Bias),
      CV_G=1-mean(z$MSEP)/mean(z$reference_MSEP),
      repetition_RMSEP_min=min(z$RMSEP),
      repetition_RMSEP_max=max(z$RMSEP),
      # Diagnostic only (README 5.2.5): NOT used to choose tuning.
      Upper20_Bias_diagnostic=mean(p$observed[up]-p$predicted[up]),
      mean_realized_leaves=if(model %in% CART_IDS) mean(p$realized_leaves) else NA_real_,
      max_realized_leaves=if(model %in% CART_IDS) max(p$realized_leaves) else NA_real_,
      no_split_fraction=if(model %in% CART_IDS) mean(p$realized_leaves==1) else NA_real_)
  }
}
all_summary <- do.call(rbind,summaries)
base <- all_summary[all_summary$model %in% c('M1','M2'),]
CART_GRID$configuration <- seq_len(nrow(CART_GRID))
RF_GRID$configuration <- seq_len(nrow(RF_GRID))
# One tuning table per pipeline, best first. A fixed tie rule: CART simpler
# cap, then larger minbucket; RF larger nodesize, then smaller mtry.
# Primary criterion: mean CV-MSEP.
tune_table <- function(ids,grid,ord) do.call(rbind,lapply(ids,function(m) {
  x <- merge(grid,all_summary[all_summary$model==m,],by='configuration',sort=FALSE)
  x <- x[ord(x),]
  x$baseline <- HYBRIDS$base[HYBRIDS$model_id==m]
  x$selected <- FALSE; x$selected[1] <- TRUE
  x
}))
cart <- tune_table(CART_IDS,CART_GRID,function(x)
  order(x$mean_CV_MSEP,x$max_terminal_nodes,-x$minbucket))
rf <- tune_table(RF_IDS,RF_GRID,function(x) order(x$mean_CV_MSEP,-x$nodesize,x$mtry))
if(any(cart$max_realized_leaves>cart$max_terminal_nodes))
  stop('CART REALIZED LEAVES EXCEEDED LIMIT - INVALID RESULTS')
if(any(tapply(cart$selected,cart$model,sum)!=1L) || any(tapply(rf$selected,rf$model,sum)!=1L))
  stop('Selection failed')
write.csv(base,file.path(OUT,'REFERENCE_PIPELINES_CV.csv'),row.names=FALSE)
write.csv(cart,file.path(OUT,'TABLE_S1_CART_TUNING.csv'),row.names=FALSE)
write.csv(rf,file.path(OUT,'TABLE_S2_RF_TUNING.csv'),row.names=FALSE)
bc <- cart[cart$selected,]; br <- rf[rf$selected,]
best <- rbind(data.frame(model_id=bc$model,model='CART',baseline=bc$baseline,
    minbucket=bc$minbucket,max_terminal_nodes=bc$max_terminal_nodes,
    nodesize=NA,mtry=NA,ntree=NA,mean_CV_MSEP=bc$mean_CV_MSEP,CV_RMSEP=bc$pooled_CV_RMSEP),
  data.frame(model_id=br$model,model='RF',baseline=br$baseline,
    minbucket=NA,max_terminal_nodes=NA,nodesize=br$nodesize,mtry=br$mtry,ntree=NTREE,
    mean_CV_MSEP=br$mean_CV_MSEP,CV_RMSEP=br$pooled_CV_RMSEP))
best <- best[order(best$model_id),]
write.csv(best,file.path(OUT,'BEST_TUNING_PARAMETERS.csv'),row.names=FALSE)
m2_freq <- as.data.frame(table(M2_chosen=fold_log$M2_chosen),stringsAsFactors=FALSE)
write.csv(m2_freq,file.path(OUT,'M2_SELECTION_FREQUENCY.csv'),row.names=FALSE)

# SECTION 8. Supplementary Figure S1: CART curves.
# The cap-1 tree adds nothing, so its line starts at the baseline's own RMSEP.
REF_OF <- c(TOPO='M1')
make_cart_fig <- function(id) {
  ct <- cart[cart$model==id,]
  bl <- HYBRIDS$base[HYBRIDS$model_id==id]
  ref <- base$pooled_CV_RMSEP[base$model==REF_OF[[bl]]]
  y <- range(c(ct$pooled_CV_RMSEP,ref))
  pad <- max(5,diff(y)*0.12)
  plot(NA,xlim=c(0.7,12.5),ylim=y+c(-pad,pad),xaxt='n',
    xlab='Maximum terminal nodes',ylab='Cross-validated RMSEP (kg/ha)',
    main=sprintf('Figure S1 | JUN-TUB | %s %s',id,MODEL_NAMES[[id]]))
  axis(1,at=MAX_LEAVES_GRID,labels=MAX_LEAVES_GRID)
  abline(h=ref,col='gray35',lty=2,lwd=2)
  palette <- c('#0072B2','#D55E00','#009E73','#CC79A7','#666666')
  for(j in seq_along(MINBUCKET_GRID)) {
    z <- ct[ct$minbucket==MINBUCKET_GRID[j],]
    z <- z[order(z$max_terminal_nodes),]
    lines(z$max_terminal_nodes,z$pooled_CV_RMSEP,
      type='b',col=palette[j],lwd=2,lty=j,pch=14+j)
  }
  points(ct$max_terminal_nodes[1],ct$pooled_CV_RMSEP[1],
    cex=2.5,pch=21,bg=NA,col='black',lwd=2)
  legend('topleft',legend=c(paste('minbucket',MINBUCKET_GRID),
         paste(REF_OF[[bl]],'baseline (cap 1)')),
         col=c(palette,'gray35'),lty=c(seq_along(MINBUCKET_GRID),2),
         pch=c(15:19,NA),cex=0.7,bty='n')
  mtext(sprintf('Selected: minbucket=%d, max leaves=%d | Repeated %d-fold x %d',
    ct$minbucket[1],ct$max_terminal_nodes[1],K,REPS),side=3,line=0.2,cex=0.75)
}
cart_figs <- function() { par(mfrow=c(1,length(CART_IDS))); for(id in CART_IDS) make_cart_fig(id) }
png(file.path(OUT,'FIG_S1_CART_TUNING.png'),width=2200,height=1500,res=300)
cart_figs(); invisible(dev.off())
pdf(file.path(OUT,'FIG_S1_CART_TUNING.pdf'),width=7.5,height=5)
cart_figs(); invisible(dev.off())

# SECTION 9. Supplementary Figure S2: RF heatmap.
make_rf_fig <- function(id) {
  rt <- rf[rf$model==id,]
  bl <- HYBRIDS$base[HYBRIDS$model_id==id]
  ref <- base$pooled_CV_RMSEP[base$model==REF_OF[[bl]]]
  mm <- sort(unique(rt$mtry)); nn <- sort(unique(rt$nodesize))
  vals <- matrix(NA_real_,nrow=length(nn),ncol=length(mm))
  for(i in seq_len(nrow(rt))) {
    vals[match(rt$nodesize[i],nn),match(rt$mtry[i],mm)] <- rt$pooled_CV_RMSEP[i]
  }
  if(anyNA(vals)) stop('RF heatmap missing a grid cell')
  pal <- grDevices::hcl.colors(100,'YlOrRd',rev=TRUE)
  zlim <- range(vals)
  if(diff(zlim)<1e-10) zlim <- zlim+c(-0.5,0.5)
  plot(NA,xlim=c(0.5,length(mm)+0.5),ylim=c(0.5,length(nn)+0.5),
    xaxt='n',yaxt='n',xlab='mtry',ylab='nodesize',
    main=sprintf('Figure S2 | JUN-TUB | %s %s',id,MODEL_NAMES[[id]]),asp=NA)
  axis(1,at=seq_along(mm),labels=mm)
  axis(2,at=seq_along(nn),labels=nn,las=1)
  for(i in seq_along(nn)) for(j in seq_along(mm)) {
    v <- vals[i,j]
    color_index <- max(1L,min(100L,1L+as.integer(99*(v-zlim[1])/diff(zlim))))
    rect(j-0.5,i-0.5,j+0.5,i+0.5,col=pal[color_index],border='white')
    text(j,i,sprintf('%.1f',v),cex=0.7,
      col=if(color_index>65) 'white' else 'black')
  }
  i <- match(rt$nodesize[1],nn); j <- match(rt$mtry[1],mm)
  rect(j-0.48,i-0.48,j+0.48,i+0.48,border='black',lwd=3)
  mtext(sprintf('Selected: mtry=%d, nodesize=%d | %s RMSEP=%.1f kg/ha | p=%d',
     rt$mtry[1],rt$nodesize[1],REF_OF[[bl]],ref,P),side=3,line=0.2,cex=0.75)
  mtext('Cell values: CV-RMSEP (kg/ha); lower is better',side=1,line=4,cex=0.7)
}
rf_figs <- function() { par(mfrow=c(1,length(RF_IDS)),mar=c(6,5,4,2)); for(id in RF_IDS) make_rf_fig(id) }
png(file.path(OUT,'FIG_S2_RF_TUNING.png'),width=2500,height=1500,res=300)
rf_figs(); invisible(dev.off())
pdf(file.path(OUT,'FIG_S2_RF_TUNING.pdf'),width=8.5,height=5)
rf_figs(); invisible(dev.off())

# SECTION 10. Console summary and audit completion.
cat('\n===== MODULE A RESULTS (TUNING CV, NOT NESTED CV) =====\n')
if(!PRODUCTION) cat('SMOKE RUN (--smoke): 1 repetition. NOT FOR REPORTING.\n')
for(m in c('M1','M2'))
  cat(m,MODEL_NAMES[[m]],'CV-RMSEP:',round(base$pooled_CV_RMSEP[base$model==m],3),'\n')
for(k in seq_len(nrow(best))) {
  b <- best[k,]
  cat(sprintf('%s %s best %s CV-RMSEP=%.3f\n',b$model_id,MODEL_NAMES[[b$model_id]],
    if(b$model=='CART') sprintf('minbucket=%d max leaves=%d',b$minbucket,b$max_terminal_nodes) else
      sprintf('nodesize=%d mtry=%d',b$nodesize,b$mtry),b$CV_RMSEP))
}
cat('PASS: CART max realized leaves never exceeds configured maximum.\n')
cat('PASS: exactly one held-out prediction per plot/repetition/configuration.\n')
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
cat('NEXT STEP: inspect Module A outputs with the research team BEFORE Module B.\n')
############################################################
# END MODULE A
############################################################
