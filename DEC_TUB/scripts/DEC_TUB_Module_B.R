############################################################
# DEC-TUB | MODULE B | NESTED CV OF FOUR PIPELINES (M1-M4)
# CSU-style transparent R; ASCII source for Windows RStudio
# Version B-R5 (2026-10-24) | plan v5: outer 10-fold x 100, inner 10-fold x 100
# (the user's choice), checkpoint per outer repetition
# Changes from B-R4 (2026-10-23, plan v4, outer x 30, inner x 30):
#  - OUTER_REPS 100 and INNER_REPS 100. Outer and inner folds are drawn in
#    sequence after the same set.seed() calls, so outer repetitions 1-30 and,
#    within them, inner repetitions 1-30 use B-R4's folds;
#  - inner RF seed base SEED + 2e8 + 1e7*or + 1e6*(of-1) + 5000*ir + 200*jf
#    (B-R4's base collides once ir > 59). Every term stays below the step of
#    the next, so the seeds are unique, and they all lie above the outer RF
#    seeds (unchanged); checked from the bounds instead of listing all 35
#    million seeds;
#  - checks against B-R4 (STEP 7): M1 and M2 depend on the outer folds only and
#    must reproduce B-R4 in outer repetitions 1-30; M3/M4 must match where the
#    selected configuration matches (100 inner repetitions change the inner
#    errors, so the selection can differ).
# B-R4 (2026-10-23) | plan v4: four models, outer 10-fold x 30,
# inner 10-fold x 30, checkpoint per outer repetition
# (B-R3 2026-10-21 had M1-M7, outer x 5, inner x 5; B-R2 VIF set,
# ntree 500; B-R1 2026-10-20 had M1-M5)
# Based on Version B1 (2026-10-18; _archive/received_2026-10-20).
# Changes from B-R3:
#  - the GLM-TOPO-Q family (old M2, M6, M7) is dropped; renumbered registry
#    M1 GLM-TOPO, M2 GLM-TOP-RANKED (old M3; MuMIn AICc ranking of the 8
#    VIF-pick candidates redone inside EACH outer training set),
#    M3 GLM-TOPO + CART (old M4), M4 GLM-TOPO + RF (old M5);
#  - OUTER_REPS 30 and INNER_REPS 30 (were 5 and 5). Outer and inner folds
#    are drawn in sequence after the same set.seed() calls as B-R3, so outer
#    repetitions 1-5 and inner repetitions 1-5 equal B-R3's;
#  - inner RF seed base changed to SEED + 4e6*or + 3e5*of + 5000*ir + 200*jf
#    (the B-R3 base collided once ir > 10); outer RF seeds keep the old M5
#    offset; all seeds are checked unique before the run;
#  - each outer repetition is saved to checkpoints/ as soon as it finishes.
#    A rerun skips finished repetitions. With --worker the script only
#    computes repetitions (claiming each by a lock directory, so several
#    workers can share one dataset) and does not write the results; a run
#    without --worker computes what is left and then writes everything.
#  - checks against B-R3 (STEP 7): M1 and M2 reproduce the archive in outer
#    repetitions 1-5; for M3/M4, outer folds whose selected configuration
#    equals B-R3's must reproduce B-R3's prediction too;
#  - INNER_FOLD_ASSIGNMENTS.csv drops the UTM columns (30x more rows).
# Residual predictors = all 20 (TOPO, S2, S1, IND; no F, no NDBI); RF ntree
# 100; mtry grid 1/2/3/4/5/7/12; calibration slope/intercept; conditional
# bias by tertile, quintile and top 20%; README section 12 audits.
# No full-data tuning parameters or outcomes are reused.
# Run in RStudio, or: Rscript DEC_TUB/scripts/DEC_TUB_Module_B.R [--smoke [--resume]] [--worker]
############################################################
VERSION <- 'B-R5'
cat('\nRUNNING DEC_TUB_Module_B.R | Version B-R5\n')
# Working directory: the project root Forage_Models_ModuleABC-201026/ (the folder
# holding Forage_Models_ModuleABC.Rproj); the script works inside DEC_TUB/.
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'DEC_TUB'))
for(pkg in c('rpart','randomForest','MuMIn')) {
  if(!requireNamespace(pkg,quietly=TRUE))
    stop(paste0('Install package: install.packages("',pkg,'")'))
}

# STEP 1. Mode. Manuscript-scale unless the Rscript argument --smoke is given.
ARGS <- commandArgs(trailingOnly=TRUE)
SMOKE_TEST <- '--smoke' %in% ARGS
WORKER <- '--worker' %in% ARGS
# M1-M2 (and matching M3/M4 folds) are checked against B-R4 (STEP 7).
ARCHIVE_B <- '../_archive/v4_reps30_2026-10-24/DEC_TUB/output/MODULE_B_NESTED_CV'
OLD_ID <- c(M1='M1',M2='M2',M3='M3',M4='M4')
OLD_REPS <- 30L
SEED <- 20261018L
OUTER_K <- 10L
OUTER_REPS <- if(SMOKE_TEST) 1L else 100L      # plan v5 (B-R4: 30, B-R3: 5)
INNER_K <- if(SMOKE_TEST) 3L else 10L
INNER_REPS <- if(SMOKE_TEST) 1L else 100L      # plan v5 (B-R4: 30, B-R3: 5)
NTREE <- 100L
NTREE_PRODUCTION <- 100L
# Smoke test evaluates 2 outer folds only; results CANNOT be reported.
OUTER_FOLDS_TO_RUN <- if(SMOKE_TEST) 1:2 else 1:OUTER_K
MINBUCKET_GRID <- c(3L,5L,7L,10L,15L)
MAX_LEAVES_GRID <- c(1L,2L,3L,5L,8L,12L)
NODESIZE_GRID <- c(3L,5L,7L,10L,15L)
MTRY_GRID <- c(1L,2L,3L,4L,5L,7L,12L)         # B-R1/B-R2 grid, kept unchanged (plan v3)
TOPO <- c('x_utm','y_utm','slope','elevation')
PERIOD <- 'DEC'
RESPONSE <- 'biomass'
LABEL <- 'TUB'
INFILE <- 'input/dec_understory.csv'
SELECTION_FILE <- '../shared/selected_predictors.csv'
REGISTRY_FILE <- '../shared/model_definitions.csv'
CANDIDATE_FILE <- '../shared/objective1_candidate_models.csv'
OUT <- if(SMOKE_TEST) 'output/MODULE_B_SMOKE_TEST' else 'output/MODULE_B_NESTED_CV'
CK <- file.path(OUT,'checkpoints')
# A smoke test starts afresh (unless --worker or --resume); production resumes
# from its checkpoints.
if(SMOKE_TEST && !WORKER && !('--resume' %in% ARGS)) unlink(CK,recursive=TRUE)
dir.create(file.path(CK,'locks'),recursive=TRUE,showWarnings=FALSE)

# STEP 2. Shared definitions: predictors, registry, M2 candidates.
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
# RF seed offsets: M4 keeps those of B-R3's M5 (same pipeline).
RF_SEED_INNER <- c(M4=0L)
RF_SEED_OUTER <- c(M4=90000000L)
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
CART_GRID <- expand.grid(minbucket=MINBUCKET_GRID,max_terminal_nodes=MAX_LEAVES_GRID)
RF_GRID <- expand.grid(nodesize=NODESIZE_GRID,mtry=MTRY_GRID)
CART_GRID <- CART_GRID[order(CART_GRID$minbucket,CART_GRID$max_terminal_nodes),,drop=FALSE]
RF_GRID <- RF_GRID[order(RF_GRID$nodesize,RF_GRID$mtry),,drop=FALSE]
stopifnot(nrow(CART_GRID)==30L,
          nrow(RF_GRID)==length(NODESIZE_GRID)*length(MTRY_GRID))
write.csv(CART_GRID,file.path(OUT,'CART_GRID.csv'),row.names=FALSE)
write.csv(RF_GRID,file.path(OUT,'RF_GRID.csv'),row.names=FALSE)

# Seeds. Inner RF: seed_base(or, of, ir, jf) + offset + g; outer RF: offset + 1000*or + of.
inner_seed_base <- function(or,of,ir,jf)
  SEED + 200000000L + 10000000L*or + 1000000L*(of-1L) + 5000L*ir + 200L*jf
outer_rf_seed <- function(id,or,of) SEED + RF_SEED_OUTER[[id]] + 1000L*or + of
# Inner seeds are unique when each term stays below the step of the next one
# (g < 200, 200*jf + g < 5000, 5000*ir + ... < 1e6, 1e6*(of-1) + ... < 1e7);
# all of them must lie above the outer seeds and below the integer limit.
outer_seeds <- SEED + RF_SEED_OUTER[['M4']] + as.vector(outer(1000L*seq_len(OUTER_REPS),seq_len(OUTER_K),'+'))
inner_min <- inner_seed_base(1L,1L,1L,1L) + RF_SEED_INNER[['M4']] + 1L
inner_max <- inner_seed_base(OUTER_REPS,OUTER_K,INNER_REPS,INNER_K) + RF_SEED_INNER[['M4']] + nrow(RF_GRID)
if(nrow(RF_GRID)>=200L || 200L*INNER_K+nrow(RF_GRID)>=5000L ||
   5000L*INNER_REPS+200L*INNER_K+nrow(RF_GRID)>=1000000L ||
   1000000L*(OUTER_K-1L)+5000L*INNER_REPS+200L*INNER_K+nrow(RF_GRID)>=10000000L ||
   OUTER_K>=1000L || anyDuplicated(outer_seeds) || inner_min<=max(outer_seeds) ||
   inner_max>=.Machine$integer.max)
  stop('RF seeds are not unique or overflow')

# STEP 3. Input validation. Never order by Plot ID for folds.
d <- read.csv(INFILE,stringsAsFactors=FALSE,check.names=FALSE)
needed <- c('plot',RESPONSE,RESID_X)
if(nrow(d)!=119L || length(setdiff(needed,names(d)))>0L)
  stop('Expected 119 rows and all DEC-TUB input columns')
if(anyDuplicated(d$plot) || anyNA(d[,needed,drop=FALSE]))
  stop('Missing values or duplicate plot IDs')
if(any(!vapply(d[,c(RESPONSE,RESID_X),drop=FALSE],is.numeric,logical(1))))
  stop('Non-numeric biomass or X')
if(any(!is.finite(as.matrix(d[,c(RESPONSE,RESID_X),drop=FALSE]))))
  stop('Non-finite biomass or X')
if(any(d[[RESPONSE]]<0)) stop('Negative biomass found')
if(any(vapply(d[,RESID_X,drop=FALSE],function(x)length(unique(x))<2L,logical(1))))
  stop('Constant predictor found')
# Checkpoints are valid only for these settings, this code version and these data.
FINGERPRINT <- list(version=VERSION,outer_reps=OUTER_REPS,outer_k=OUTER_K,inner_reps=INNER_REPS,
  inner_k=INNER_K,folds=OUTER_FOLDS_TO_RUN,ntree=NTREE,cart=CART_GRID,rf=RF_GRID,
  resid_x=RESID_X,cand=CAND_TERMS,data=d[,needed])

# STEP 4. Reusable fitted pipelines (each fitted on the rows it is given).
# Baseline GLM (M1 GLM-TOPO).
fit_base <- function(training)
  list(code='TOPO',fit=stats::glm(BASE_FORMULA,data=training,family=gaussian()))
pred_base <- function(b,newdata)
  as.numeric(predict(b$fit,newdata=newdata,type='response'))
# M2: AICc ranking of the candidates on the given (training) rows only.
# Ties: fewer terms, then candidate order.
rank_m2 <- function(training) {
  out <- data.frame(candidate_id=cand$candidate_id,groups=cand$groups,
    n_terms=lengths(CAND_TERMS),AICc=NA_real_)
  for(i in seq_len(nrow(out))) {
    fit <- stats::glm(reformulate(CAND_TERMS[[i]],response=RESPONSE),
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
       fit=stats::glm(reformulate(CAND_TERMS[[best]],response=RESPONSE),
                      data=training,family=gaussian()))
}
pred_m2 <- function(m,newdata)
  as.numeric(predict(m$fit,newdata=newdata,type='response'))
count_leaves <- function(tree) sum(tree$frame$var=='<leaf>')
prune_to_cap <- function(tree,cap) {
  cp <- as.numeric(tree$cptable[,'CP'])
  cp <- cp[is.finite(cp) & cp>=0]
  root_cp <- max(cp,0) + max(1,abs(max(cp,0)))
  candidates <- sort(unique(c(0,cp,root_cp)))
  chosen <- NULL
  maximum <- -1L
  for(v in candidates) {
    z <- rpart::prune(tree,cp=v)
    leaves <- count_leaves(z)
    if(leaves<=cap && leaves>maximum) {
      chosen <- z
      maximum <- leaves
    }
  }
  if(is.null(chosen) || count_leaves(chosen)>cap)
    stop('CART pruning cap violation')
  chosen
}
grow_cart <- function(training,resids,minbucket) {
  td <- training[,RESID_X,drop=FALSE]
  td$glm_resid <- resids
  rpart::rpart(reformulate(RESID_X,response='glm_resid'),
    data=td,method='anova',control=rpart::rpart.control(
      minbucket=minbucket,minsplit=2L*minbucket,cp=0,xval=0,maxdepth=30))
}
fit_cart <- function(training,resids,minbucket,max_leaves) {
  selected <- prune_to_cap(grow_cart(training,resids,minbucket),max_leaves)
  if(count_leaves(selected)>max_leaves) stop('CART cap not respected')
  selected
}
# One inner split: squared errors of M1 and of every CART/RF cell of M3-M4.
inner_split_errors <- function(it,iv,ntree,seed_base) {
  base <- fit_base(it)
  base_val <- pred_base(base,iv)
  er <- it[[RESPONSE]]-pred_base(base,it)
  out <- list(m1=(iv[[RESPONSE]]-base_val)^2,err=list())
  for(id in HYBRIDS$model_id) {
    if(id %in% CART_IDS) {
      e <- matrix(NA_real_,nrow=nrow(iv),ncol=nrow(CART_GRID))
      for(b in MINBUCKET_GRID) {
        grown <- grow_cart(it,er,b)
        for(cidx in which(CART_GRID$minbucket==b)) {
          cap <- CART_GRID$max_terminal_nodes[cidx]
          small <- prune_to_cap(grown,cap)
          if(count_leaves(small)>cap) stop('CART inner cap violation')
          yhat <- base_val+as.numeric(predict(small,newdata=iv))
          e[,cidx] <- (iv[[RESPONSE]]-yhat)^2
        }
      }
    } else {
      e <- matrix(NA_real_,nrow=nrow(iv),ncol=nrow(RF_GRID))
      for(g in seq_len(nrow(RF_GRID))) {
        set.seed(seed_base + RF_SEED_INNER[[id]] + g)
        forest <- randomForest::randomForest(
          x=it[,RESID_X,drop=FALSE],y=er,ntree=ntree,
          nodesize=RF_GRID$nodesize[g],mtry=RF_GRID$mtry[g],
          importance=FALSE)
        yhat <- base_val+as.numeric(predict(forest,newdata=iv[,RESID_X,drop=FALSE]))
        e[,g] <- (iv[[RESPONSE]]-yhat)^2
      }
    }
    out$err[[id]] <- e
  }
  out
}
# Fixed deterministic tie-breaking, as in Module A.
pick_config <- function(id,msep) if(id %in% CART_IDS)
  order(msep,CART_GRID$max_terminal_nodes,-CART_GRID$minbucket)[1L] else
  order(msep,-RF_GRID$nodesize,RF_GRID$mtry)[1L]

# STEP 5. Outer folds (shared by all pipelines and all datasets).
# Same generator as B1: repetitions 1-5 equal the B-R3 outer folds.
set.seed(SEED+900000L)
outer_folds <- vector('list',OUTER_REPS)
outer_records <- vector('list',OUTER_REPS)
for(r in seq_len(OUTER_REPS)) {
  outer_folds[[r]] <- sample(rep(seq_len(OUTER_K),length.out=nrow(d)))
  outer_records[[r]] <- data.frame(plot=d$plot,x_utm=d$x_utm,
     y_utm=d$y_utm,repetition=r,fold=outer_folds[[r]])
}
outer_table <- do.call(rbind,outer_records)
if(!WORKER) write.csv(outer_table,file.path(OUT,'OUTER_FOLD_ASSIGNMENTS.csv'),row.names=FALSE)

# STEP 6. Nested process: each outer fold has fresh INNER folds.
# One outer repetition at a time; its results go to checkpoints/rep_NN.rds.
run_outer_repetition <- function(or) {
 outer_predictions <- list(); selected_params <- list(); inner_tuning <- list()
 inner_assignments <- list(); outer_train_diagnostics <- list(); m2_rankings <- list()
 for(of in OUTER_FOLDS_TO_RUN) {
  t_start <- proc.time()[['elapsed']]
  test_ids <- which(outer_folds[[or]]==of)
  train_ids <- which(outer_folds[[or]]!=of)
  tr <- d[train_ids,,drop=FALSE]
  te <- d[test_ids,,drop=FALSE]
  if(length(intersect(tr$plot,te$plot))>0L) stop('OUTER LEAKAGE')
  k <- min(INNER_K,nrow(tr))
  # Separate deterministic random folds per outer split.
  set.seed(SEED + 10000L*or + 100L*of)
  inner_folds <- lapply(seq_len(INNER_REPS),function(rr)
    sample(rep(seq_len(k),length.out=nrow(tr))))
  for(ir in seq_len(INNER_REPS)) {
    inner_assignments[[length(inner_assignments)+1L]] <- data.frame(
      plot=tr$plot,outer_repetition=or,outer_fold=of,inner_repetition=ir,
      inner_fold=inner_folds[[ir]])
  }
  # Store each inner held-out squared error for all configurations of M3-M4.
  err_mat <- lapply(setNames(HYBRIDS$model_id,HYBRIDS$model_id),function(id)
    matrix(NA_real_,nrow=nrow(tr)*INNER_REPS,
           ncol=if(id %in% CART_IDS) nrow(CART_GRID) else nrow(RF_GRID)))
  m1_error <- numeric(nrow(tr)*INNER_REPS)
  position <- 0L
  for(ir in seq_len(INNER_REPS)) {
   for(jf in seq_len(k)) {
    ii_val <- which(inner_folds[[ir]]==jf)
    ii_fit <- which(inner_folds[[ir]]!=jf)
    it <- tr[ii_fit,,drop=FALSE]
    iv <- tr[ii_val,,drop=FALSE]
    if(length(intersect(it$plot,iv$plot))>0L) stop('INNER LEAKAGE')
    if(length(intersect(c(it$plot,iv$plot),te$plot))>0L) stop('OUTER TEST PLOT IN INNER CV')
    e <- inner_split_errors(it,iv,NTREE,inner_seed_base(or,of,ir,jf))
    target_rows <- position+seq_along(ii_val)
    m1_error[target_rows] <- e$m1
    for(id in names(err_mat)) err_mat[[id]][target_rows,] <- e$err[[id]]
    position <- position+length(ii_val)
   }
  }
  if(position!=nrow(tr)*INNER_REPS || any(vapply(err_mat,anyNA,logical(1))))
    stop('Incomplete INNER CV held-out predictions')
  # Mean CV-MSEP is mean of all 1-per-plot-per-repetition squared errors.
  msep <- lapply(err_mat,colMeans)
  cfg <- vapply(names(msep),function(id) pick_config(id,msep[[id]]),integer(1))
  for(id in names(msep)) {
    is_cart <- id %in% CART_IDS
    gr <- if(is_cart) CART_GRID else RF_GRID
    inner_tuning[[length(inner_tuning)+1L]] <- data.frame(outer_repetition=or,outer_fold=of,
      model=id,configuration=seq_along(msep[[id]]),mean_inner_CV_MSEP=msep[[id]],
      minbucket=if(is_cart) gr$minbucket else NA_integer_,
      max_terminal_nodes=if(is_cart) gr$max_terminal_nodes else NA_integer_,
      nodesize=if(is_cart) NA_integer_ else gr$nodesize,
      mtry=if(is_cart) NA_integer_ else gr$mtry,row.names=NULL)
  }

  # Refit all pipelines using OUTER-TRAINING rows only.
  base <- fit_base(tr)
  m2 <- fit_m2(tr)                       # AICc ranking on outer-training rows
  base_train <- pred_base(base,tr)
  base_test <- pred_base(base,te)
  predictions <- list(M1=base_test,M2=pred_m2(m2,te))
  trainings <- list(M1=base_train,M2=pred_m2(m2,tr))
  trees <- list()
  train_residual <- tr[[RESPONSE]]-base_train
  for(id in HYBRIDS$model_id) {
    g <- cfg[[id]]
    if(id %in% CART_IDS) {
      fit <- fit_cart(tr,train_residual,CART_GRID$minbucket[g],CART_GRID$max_terminal_nodes[g])
      trees[[id]] <- fit
      corr_te <- as.numeric(predict(fit,newdata=te)); corr_tr <- as.numeric(predict(fit,newdata=tr))
    } else {
      set.seed(outer_rf_seed(id,or,of))
      fit <- randomForest::randomForest(
        x=tr[,RESID_X,drop=FALSE],y=train_residual,ntree=NTREE,
        nodesize=RF_GRID$nodesize[g],mtry=RF_GRID$mtry[g])
      corr_te <- as.numeric(predict(fit,newdata=te[,RESID_X,drop=FALSE]))
      corr_tr <- as.numeric(predict(fit,newdata=tr[,RESID_X,drop=FALSE]))
    }
    predictions[[id]] <- base_test+corr_te
    trainings[[id]] <- base_train+corr_tr
  }
  m2_rankings[[length(m2_rankings)+1L]] <- data.frame(outer_repetition=or,
    outer_fold=of,m2$ranking)
  for(model in names(predictions)) {
    outer_predictions[[length(outer_predictions)+1L]] <- data.frame(plot=te$plot,x_utm=te$x_utm,
      y_utm=te$y_utm,outer_repetition=or,outer_fold=of,model_id=model,
      model=MODEL_NAMES[[model]],observed=te[[RESPONSE]],
      predicted=predictions[[model]],
      residual=te[[RESPONSE]]-predictions[[model]],
      mean_training_reference=mean(tr[[RESPONSE]]))
    outer_train_diagnostics[[length(outer_train_diagnostics)+1L]] <- data.frame(
      outer_repetition=or,outer_fold=of,model_id=model,
      n_train=nrow(tr),n_test=nrow(te),
      train_MSEP=mean((tr[[RESPONSE]]-trainings[[model]])^2),
      test_MSEP=mean((te[[RESPONSE]]-predictions[[model]])^2),
      realized_cart_leaves=if(model %in% CART_IDS) count_leaves(trees[[model]]) else NA_integer_)
  }
  seconds <- proc.time()[['elapsed']]-t_start
  row <- data.frame(outer_repetition=or,outer_fold=of,
    n_outer_train=nrow(tr),n_outer_test=nrow(te),
    M2_candidate=m2$chosen,M2_groups=m2$ranking$groups[1],
    M2_delta_AICc_to_second=m2$ranking$delta_AICc[2])
  for(id in CART_IDS) {
    g <- cfg[[id]]
    row[[paste0(id,'_configuration')]] <- g
    row[[paste0(id,'_minbucket')]] <- CART_GRID$minbucket[g]
    row[[paste0(id,'_max_terminal_nodes')]] <- CART_GRID$max_terminal_nodes[g]
    row[[paste0(id,'_realized_leaves')]] <- count_leaves(trees[[id]])
    row[[paste0(id,'_inner_MSEP')]] <- msep[[id]][g]
  }
  for(id in RF_IDS) {
    g <- cfg[[id]]
    row[[paste0(id,'_configuration')]] <- g
    row[[paste0(id,'_nodesize')]] <- RF_GRID$nodesize[g]
    row[[paste0(id,'_mtry')]] <- RF_GRID$mtry[g]
    row[[paste0(id,'_inner_MSEP')]] <- msep[[id]][g]
  }
  row$M1_inner_MSEP <- mean(m1_error)
  row$seconds <- seconds
  selected_params[[length(selected_params)+1L]] <- row
  cat(sprintf('%s | completed outer rep %d fold %d | M2=%s | %s | %.0f s\n',
    format(Sys.time(),'%H:%M:%S'),or,of,m2$chosen,
    paste(c(sprintf('%s cap=%d',CART_IDS,vapply(CART_IDS,function(id) row[[paste0(id,'_max_terminal_nodes')]],numeric(1))),
            sprintf('%s mtry/nodesize=%d/%d',RF_IDS,vapply(RF_IDS,function(id) row[[paste0(id,'_mtry')]],numeric(1)),
                    vapply(RF_IDS,function(id) row[[paste0(id,'_nodesize')]],numeric(1)))),collapse=' | '),seconds))
 }
 list(fingerprint=FINGERPRINT,pred=do.call(rbind,outer_predictions),
   pars=do.call(rbind,selected_params),inner=do.call(rbind,inner_tuning),
   assign=do.call(rbind,inner_assignments),train_diag=do.call(rbind,outer_train_diagnostics),
   m2_rank=do.call(rbind,m2_rankings))
}
ck_file <- function(or) file.path(CK,sprintf('rep_%02d.rds',or))
for(or in seq_len(OUTER_REPS)) {
  if(file.exists(ck_file(or))) next
  lock <- file.path(CK,'locks',sprintf('rep_%02d',or))
  # A worker claims a repetition atomically; a final run (no --worker) ignores locks.
  if(WORKER && !dir.create(lock,showWarnings=FALSE)) next
  res <- run_outer_repetition(or)
  saveRDS(res,paste0(ck_file(or),'.tmp'))
  file.rename(paste0(ck_file(or),'.tmp'),ck_file(or))
  cat(sprintf('CHECKPOINT saved: outer repetition %d/%d\n',or,OUTER_REPS))
}
if(WORKER) {
  cat(sprintf('Worker finished: %d/%d repetitions have checkpoints.\n',
    sum(file.exists(vapply(seq_len(OUTER_REPS),ck_file,''))),OUTER_REPS))
  quit(save='no',status=0)
}
parts <- lapply(seq_len(OUTER_REPS),function(or) {
  x <- readRDS(ck_file(or))
  if(!identical(x$fingerprint,FINGERPRINT))
    stop(sprintf('Checkpoint rep %d was made with other settings, code or data; delete %s',or,CK))
  x })
stack_part <- function(name) do.call(rbind,lapply(parts,`[[`,name))

# STEP 7. Save audit data before any summaries.
pred <- stack_part('pred')
pars <- stack_part('pars')
inner <- stack_part('inner')
assign <- stack_part('assign')
train_diag <- stack_part('train_diag')
m2_rank <- stack_part('m2_rank')
# Checks against B-R4 (production only). M1 and M2 depend on the outer folds
# only, so outer repetitions 1-30 must reproduce B-R4 on every plot. M3/M4 can
# differ, because 100 inner repetitions change the selected configuration;
# where the selection equals B-R4's, the prediction must too.
m12_check <- NA; hybrid_check <- NA; hybrid_same <- NA
if(!SMOKE_TEST && file.exists(file.path(ARCHIVE_B,'OUTER_OOF_PREDICTIONS.csv'))) {
  old_pred <- read.csv(file.path(ARCHIVE_B,'OUTER_OOF_PREDICTIONS.csv'),stringsAsFactors=FALSE)
  old_pred <- old_pred[old_pred$model_id %in% OLD_ID,]
  old_pred$model_id <- names(OLD_ID)[match(old_pred$model_id,OLD_ID)]
  keys <- c('plot','outer_repetition','outer_fold','model_id')
  chk <- merge(pred[pred$outer_repetition<=OLD_REPS,c(keys,'predicted')],
    old_pred[,c(keys,'predicted')],by=keys)
  z <- chk[chk$model_id %in% c('M1','M2'),]
  if(nrow(z)!=sum(pred$outer_repetition<=OLD_REPS & pred$model_id %in% c('M1','M2')) ||
     max(abs(z$predicted.x-z$predicted.y))>1e-8)
    stop('M1-M2 do not reproduce B-R4 in outer repetitions 1-30')
  m12_check <- TRUE
  old_pars <- read.csv(file.path(ARCHIVE_B,'SELECTED_INNER_PARAMETERS_BY_OUTER_FOLD.csv'))
  same <- merge(pars[pars$outer_repetition<=OLD_REPS,c('outer_repetition','outer_fold','M3_configuration','M4_configuration')],
    old_pars[,c('outer_repetition','outer_fold','M3_configuration','M4_configuration')],
    by=c('outer_repetition','outer_fold'),suffixes=c('','_old'))
  same_fold <- list(M3=same[same$M3_configuration==same$M3_configuration_old,],
                    M4=same[same$M4_configuration==same$M4_configuration_old,])
  hybrid_same <- paste(sprintf('%s %d/%d folds',names(same_fold),vapply(same_fold,nrow,1L),nrow(same)),collapse='; ')
  for(id in c('M3','M4')) {
    z <- chk[chk$model_id==id & paste(chk$outer_repetition,chk$outer_fold) %in%
      paste(same_fold[[id]]$outer_repetition,same_fold[[id]]$outer_fold),]
    if(nrow(z) && max(abs(z$predicted.x-z$predicted.y))>1e-8)
      stop(paste(id,'differs from B-R4 in a fold with the same selected configuration'))
  }
  hybrid_check <- TRUE
  cat('PASS: M1-M2 reproduce B-R4 in outer repetitions 1-30; M3/M4 match where the selection matches (',
    hybrid_same,').\n')
}
# Observed-biomass groups for conditional bias (cut points from all 119 plots).
obs_all <- d[[RESPONSE]]
SCHEMES <- list(
  tertile=list(probs=c(0,1/3,2/3,1),labels=c('Low','Medium','High')),
  quintile=list(probs=seq(0,1,0.2),labels=paste0('Q',1:5)),
  top20=list(probs=c(0,0.8,1),labels=c('Lower80','Top20')))
for(s in names(SCHEMES)) {
  cuts <- quantile(obs_all,SCHEMES[[s]]$probs,names=FALSE)
  if(anyDuplicated(cuts)) stop(paste('Cannot create biomass',s,'groups'))
  pred[[paste0('observed_',s)]] <- cut(pred$observed,breaks=cuts,
    include.lowest=TRUE,labels=SCHEMES[[s]]$labels)
}
write.csv(pred,file.path(OUT,'OUTER_OOF_PREDICTIONS.csv'),row.names=FALSE)
write.csv(pars,file.path(OUT,'SELECTED_INNER_PARAMETERS_BY_OUTER_FOLD.csv'),row.names=FALSE)
write.csv(inner,file.path(OUT,'INNER_CV_TUNING_BY_OUTER_FOLD.csv'),row.names=FALSE)
write.csv(assign,file.path(OUT,'INNER_FOLD_ASSIGNMENTS.csv'),row.names=FALSE)
write.csv(train_diag,file.path(OUT,'OUTER_TRAIN_VS_TEST_ERRORS.csv'),row.names=FALSE)
write.csv(m2_rank,file.path(OUT,'M2_AICC_RANKING_BY_OUTER_FOLD.csv'),row.names=FALSE)

# STEP 8. README section 12 audits (stop on failure, then record).
if(anyDuplicated(paste(pred$plot,pred$outer_repetition,pred$model_id)))
  stop('Duplicate held-out prediction (plot-repetition-model key)')
if(any(!is.finite(pred$predicted)) || any(!is.finite(pred$observed)))
  stop('Non-finite outer predictions')
for(id in CART_IDS)
  if(any(pars[[paste0(id,'_realized_leaves')]]>pars[[paste0(id,'_max_terminal_nodes')]]))
    stop(paste('Outer CART realized leaves exceed the requested cap:',id))
outer_of_inner <- outer_table$fold[match(paste(assign$outer_repetition,assign$plot),
  paste(outer_table$repetition,outer_table$plot))]
if(any(outer_of_inner==assign$outer_fold))
  stop('An outer-held-out plot appears in its own inner CV')
n_inner_rows <- sum(vapply(seq_len(OUTER_REPS),function(or)
  sum(vapply(OUTER_FOLDS_TO_RUN,function(of) sum(outer_folds[[or]]!=of),1L)),1L))*INNER_REPS
if(nrow(assign)!=n_inner_rows) stop('Inner fold assignments incomplete')
complete <- NA
if(!SMOKE_TEST) {
 for(rr in seq_len(OUTER_REPS)) for(m in MODEL_IDS) {
   z <- pred[pred$outer_repetition==rr & pred$model_id==m,]
   if(nrow(z)!=nrow(d) || !setequal(z$plot,d$plot))
     stop('Missing outer held-out prediction for a model/repetition')
 }
 complete <- TRUE
}
write.csv(data.frame(check=c(
  'one OOF prediction per plot-repetition-model (no duplicate key)',
  'every plot predicted once per outer repetition for every model',
  'CART realized leaves never exceed the requested cap (inner and outer)',
  'outer-held-out plots never in inner CV, AICc ranking or residual fitting',
  'RF/CART tuned in inner CV only; no Module B test error used for tuning',
  'M2 AICc ranking redone within each outer training partition',
  'bias sign = observed - predicted (positive = underprediction)',
  'RF seeds unique across inner and outer fits',
  'M1-M2 reproduce B-R4 in outer repetitions 1-30 (NA = not checked)',
  paste0('M3/M4 reproduce B-R4 where the selected configuration matches (',
    if(is.na(hybrid_same)) 'not checked' else hybrid_same,')')),
  pass=c(TRUE,complete,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,m12_check,hybrid_check)),
  file.path(OUT,'AUDIT_CHECKS.csv'),row.names=FALSE)

# STEP 9. Summaries from SAVED OOF predictions only.
# In a smoke test these are computed on 2 outer folds to exercise the code;
# they CANNOT be reported.
metric_block <- function(z) {
  e <- z$observed-z$predicted
  cal <- if(length(unique(z$predicted))>1L)
    coef(lm(observed~predicted,data=z)) else c(NA_real_,NA_real_)
  c(MSEP=mean(e^2),RMSEP=sqrt(mean(e^2)),MAEP=mean(abs(e)),Bias=mean(e),
    R2=1-sum(e^2)/sum((z$observed-mean(z$observed))^2),
    G=1-mean(e^2)/mean((z$observed-z$mean_training_reference)^2),
    Calibration_intercept=unname(cal[1]),Calibration_slope=unname(cal[2]))
}
reps_done <- sort(unique(pred$outer_repetition))
by_rep <- list()
for(m in MODEL_IDS) for(rr in reps_done) {
  s <- metric_block(pred[pred$model_id==m & pred$outer_repetition==rr,])
  by_rep[[length(by_rep)+1L]] <- data.frame(model_id=m,model=MODEL_NAMES[[m]],
    outer_repetition=rr,t(s))
}
by_rep <- do.call(rbind,by_rep)
write.csv(by_rep,file.path(OUT,'NESTED_CV_STATISTICS_BY_REPETITION.csv'),row.names=FALSE)
summary_rows <- list()
for(m in MODEL_IDS) {
  z <- pred[pred$model_id==m,]
  s <- metric_block(z)                    # pooled over all outer repetitions
  zr <- by_rep[by_rep$model_id==m,]
  summary_rows[[length(summary_rows)+1L]] <- data.frame(
    model_id=m,model=MODEL_NAMES[[m]],n_plots=length(unique(z$plot)),
    outer_repetitions=length(reps_done),n_predictions=nrow(z),
    CV_MSEP=s[['MSEP']],CV_RMSEP=s[['RMSEP']],CV_MAEP=s[['MAEP']],
    CV_Bias=s[['Bias']],CV_R2=s[['R2']],CV_G=s[['G']],
    Calibration_intercept=s[['Calibration_intercept']],
    Calibration_slope=s[['Calibration_slope']],
    RMSEP_rep_SD=sd(zr$RMSEP),MAEP_rep_SD=sd(zr$MAEP),Bias_rep_SD=sd(zr$Bias),
    R2_rep_SD=sd(zr$R2),G_rep_SD=sd(zr$G),
    Calibration_slope_rep_SD=sd(zr$Calibration_slope),
    RMSEP_rep_min=min(zr$RMSEP),RMSEP_rep_max=max(zr$RMSEP))
}
overall <- do.call(rbind,summary_rows)
overall$RMSEP_change_vs_M1_pct <- 100*(overall$CV_RMSEP/overall$CV_RMSEP[overall$model_id=='M1']-1)
write.csv(overall,file.path(OUT,'NESTED_CV_MODEL_STATISTICS.csv'),row.names=FALSE)

# Conditional bias by observed groups (descriptive; README 6.2, Table 3).
cb <- list()
for(s in names(SCHEMES)) for(m in MODEL_IDS) for(group in SCHEMES[[s]]$labels) {
  z <- pred[pred$model_id==m & pred[[paste0('observed_',s)]]==group,]
  rep_bias <- if(nrow(z)) tapply(z$residual,z$outer_repetition,mean) else NA_real_
  cb[[length(cb)+1L]] <- data.frame(scheme=s,model_id=m,model=MODEL_NAMES[[m]],
    observed_group=group,n_predictions=nrow(z),
    Bias=if(nrow(z)) mean(z$residual) else NA_real_,
    RMSEP=if(nrow(z)) sqrt(mean(z$residual^2)) else NA_real_,
    MAEP=if(nrow(z)) mean(abs(z$residual)) else NA_real_,
    Bias_rep_SD=if(length(rep_bias)>1L) sd(rep_bias) else NA_real_)
}
write.csv(do.call(rbind,cb),file.path(OUT,'NESTED_CV_CONDITIONAL_BIAS.csv'),row.names=FALSE)

# Absolute and squared losses on EXACT matched plots (Table S4).
paired <- reshape(pred[,c('plot','outer_repetition','outer_fold','model_id',
  'observed','predicted')],idvar=c('plot','outer_repetition','outer_fold','observed'),
  timevar='model_id',direction='wide')
for(m in MODEL_IDS) {
  paired[[paste0('sqerr.',m)]] <- (paired$observed-paired[[paste0('predicted.',m)]])^2
  paired[[paste0('abserr.',m)]] <- abs(paired$observed-paired[[paste0('predicted.',m)]])
}
write.csv(paired,file.path(OUT,'PAIRED_MODEL_ERRORS_BY_PLOT.csv'),row.names=FALSE)
m2_freq <- as.data.frame(table(M2_candidate=pars$M2_candidate),stringsAsFactors=FALSE)
m2_freq$groups <- cand$groups[match(m2_freq$M2_candidate,cand$candidate_id)]
write.csv(m2_freq,file.path(OUT,'M2_SELECTION_FREQUENCY.csv'),row.names=FALSE)

# Figures: mean OOF prediction per plot over outer repetitions.
mean_oof <- aggregate(cbind(predicted,observed)~plot+model_id,data=pred,FUN=mean)
mean_oof$residual <- mean_oof$observed-mean_oof$predicted
png(file.path(OUT,'FIG_NESTED_OOF_OBS_PRED.png'),width=2400,height=2200,res=200)
par(mfrow=c(2,2),mar=c(4.7,4.8,3,1))
limits <- range(c(mean_oof$observed,mean_oof$predicted))
for(m in MODEL_IDS) {
  z <- mean_oof[mean_oof$model_id==m,]
  plot(z$observed,z$predicted,pch=19,cex=0.65,col='#3475A9',
       xlim=limits,ylim=limits,main=paste(m,MODEL_NAMES[[m]]),
       xlab='Observed TUB (kg/ha)',ylab='Mean OOF predicted TUB (kg/ha)')
  abline(0,1,col='red',lty=2)
}
dev.off()
png(file.path(OUT,'FIG_NESTED_OOF_RESIDUAL.png'),width=2400,height=2200,res=200)
par(mfrow=c(2,2),mar=c(4.7,4.8,3,1))
xl <- range(mean_oof$predicted); yl <- range(mean_oof$residual)
for(m in MODEL_IDS) {
  z <- mean_oof[mean_oof$model_id==m,]
  plot(z$predicted,z$residual,pch=19,cex=0.65,col='#3475A9',
     xlim=xl,ylim=yl,main=paste(m,MODEL_NAMES[[m]]),
     xlab='Mean OOF predicted TUB (kg/ha)',
     ylab='Observed - mean OOF predicted (kg/ha)')
  abline(h=0,col='red',lty=2)
  if(nrow(z)>=5L) lines(lowess(z$predicted,z$residual),col='darkgreen',lwd=2)
}
dev.off()

# STEP 10. Smoke test only: time ONE production-size inner split
# (ntree 100, full grids) and extrapolate to the full nested run.
if(SMOKE_TEST) {
  tr <- d[outer_folds[[1]]!=1,,drop=FALSE]
  set.seed(SEED+1L)
  probe_fold <- sample(rep(seq_len(10L),length.out=nrow(tr)))
  t0 <- proc.time()[['elapsed']]
  invisible(inner_split_errors(tr[probe_fold!=1,,drop=FALSE],
    tr[probe_fold==1,,drop=FALSE],NTREE_PRODUCTION,SEED+7L))
  probe <- proc.time()[['elapsed']]-t0
  n_splits <- 100L*OUTER_K*10L*100L       # outer 10 x 100, inner 10 x 100
  est <- data.frame(seconds_one_inner_split=probe,inner_splits_production=n_splits,
    estimated_hours_single_thread=probe*n_splits/3600)
  write.csv(est,file.path(OUT,'SMOKE_TIMING_ESTIMATE.csv'),row.names=FALSE)
  cat(sprintf('\nTiming probe: %.2f s per production inner split -> about %.1f h for Module B.\n',
    probe,est$estimated_hours_single_thread))
  cat('\nSMOKE TEST COMPLETE. NO VALID NESTED CV STATISTICS FOR MANUSCRIPT.\n')
  cat('Run without --smoke after examining audits.\n')
}
cat('\n===== NESTED CV RESULTS (OUTER HOLDOUT ONLY) =====\n')
print(overall[,c('model_id','model','CV_RMSEP','CV_MAEP','CV_Bias','CV_R2','CV_G',
  'Calibration_slope','RMSEP_change_vs_M1_pct')],row.names=FALSE,digits=4)
cat('Outputs:',normalizePath(OUT,winslash='/'), '\n')
cat('Module B complete. Review audits BEFORE proceeding to Module C.\n')
############################################################
# END MODULE B
############################################################
