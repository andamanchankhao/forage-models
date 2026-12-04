############################################################
# SHARED | PRE-PROCESS | VIF OF THE CANDIDATE PREDICTORS
# CSU style - ASCII source for Windows RStudio
# Runs BEFORE Module A. One VIF analysis per period (DEC, JUN)
# and per predictor group (S2 bands, S1 SAR, IND indices, F forest
# stand), each group on its own; TUB and AFB of a period share the set.
# The user picks the predictors BY EYE from these outputs and
# writes them to shared/selected_predictors.csv. Nothing here
# selects predictors automatically.
# Date: 2026-10-21  Version: P3 (P2 + forest stand F, plan v3;
# P1 pooled all 16 predictors)
############################################################
cat('\nRUNNING 00_VIF_screening.R | Version P3\n')
# Working directory: the project root Forage_Models_ModuleABC-201026/ (the folder
# holding Forage_Models_ModuleABC.Rproj); the script works inside shared/.
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))

# SECTION 1. Settings (user's decisions of 2026-10-20).
# Groups: S2 = Sentinel-2 bands, S1 = Sentinel-1 SAR, IND = optical indices,
# F = forest stand (added 2026-10-21 for Objective 1 only; the user keeps
# all three, Objective 2 does not use F).
# Not in the pool: TOPO (always in the GLM and offered to CART/RF) and NDBI.
GROUPS <- list(
  S2=c('B2','B3','B4','B5','B6','B7','B8','B8A','B11','B12'),
  S1=c('VV','VH'),
  IND=c('bsi','evi','mndwi','ndvi'),
  F=c('tree_density','basal_area','canopy_cover'))
POOL <- unlist(GROUPS,use.names=FALSE)
GROUP <- setNames(rep(names(GROUPS),lengths(GROUPS)),POOL)
GROUP_COLOURS <- c(S2='#0072B2',S1='#D55E00',IND='#009E73',F='#E69F00')
stopifnot(length(POOL)==19L, !anyDuplicated(POOL))
HELPER_THRESHOLDS <- c(5,10)   # reference columns only, not a selection rule
INPUTS <- list(
  DEC=c(TUB='../DEC_TUB/input/dec_understory.csv',AFB='../DEC_AFB/input/dec_forage.csv'),
  JUN=c(TUB='../JUN_TUB/input/jun_understory.csv',AFB='../JUN_AFB/input/jun_forage.csv'))
OUT <- 'output/PREPROCESS_VIF'
SELECTION_FILE <- 'selected_predictors.csv'
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

# SECTION 2. Functions.
# VIF_j = 1/(1 - R2_j), R2_j from regressing predictor j on the others
# of the SAME group. Uses predictors only (no response), so the full
# 119 plots can be used without leaking response information into CV.
vif_table <- function(x) {
  out <- data.frame(predictor=names(x),R2_on_others=0,VIF=1)
  if(ncol(x)<2L) return(out)
  for(j in seq_along(x)) {
    others <- x[,-j,drop=FALSE]
    r2 <- summary(lm(x[[j]]~.,data=others))$r.squared
    out$R2_on_others[j] <- r2
    out$VIF[j] <- if(r2>=1) Inf else 1/(1-r2)
  }
  out
}

# Remove the highest-VIF predictor one at a time until one remains.
# Reference trace for the user's by-eye decision. With two predictors
# both VIFs are equal and the first listed is removed (arbitrary).
vif_trace <- function(x) {
  steps <- list(); removed <- list(); s <- 0L
  repeat {
    v <- vif_table(x)
    s <- s+1L
    steps[[s]] <- data.frame(step=s,n_predictors=ncol(x),v[,c('predictor','VIF')])
    if(ncol(x)<=1L) break
    worst <- v$predictor[which.max(v$VIF)]
    removed[[s]] <- data.frame(step=s,removed=worst,VIF_when_removed=max(v$VIF),
      n_remaining=ncol(x)-1L)
    x <- x[,setdiff(names(x),worst),drop=FALSE]
  }
  list(long=do.call(rbind,steps),removed=do.call(rbind,removed))
}

# SECTION 3. Read data; TUB and AFB of a period must share plots and X.
X <- list()
for(period in names(INPUTS)) {
  tub <- read.csv(INPUTS[[period]][['TUB']],stringsAsFactors=FALSE,check.names=FALSE)
  afb <- read.csv(INPUTS[[period]][['AFB']],stringsAsFactors=FALSE,check.names=FALSE)
  for(z in list(tub,afb)) {
    if(nrow(z)!=119L) stop(paste(period,': expected 119 plots, found',nrow(z)))
    if(length(setdiff(c('plot',POOL),names(z)))>0L)
      stop(paste(period,': missing columns',paste(setdiff(c('plot',POOL),names(z)),collapse=', ')))
    if(anyDuplicated(z$plot)) stop(paste(period,': duplicate plot IDs'))
    if(any(!is.finite(as.matrix(z[,POOL,drop=FALSE]))))
      stop(paste(period,': missing or non-finite predictor values'))
  }
  if(!identical(as.character(tub$plot),as.character(afb$plot)))
    stop(paste(period,': TUB and AFB plot order differs'))
  if(!isTRUE(all.equal(tub[,POOL],afb[,POOL],tolerance=1e-10,check.attributes=FALSE)))
    stop(paste(period,': TUB and AFB predictor values differ'))
  if(any(vapply(tub[,POOL,drop=FALSE],function(v) length(unique(v))<2L,logical(1))))
    stop(paste(period,': constant predictor'))
  X[[period]] <- tub[,POOL,drop=FALSE]
  cat(sprintf('PASS: %s TUB and AFB share %d plots and identical values of %d predictors.\n',
    period,nrow(tub),length(POOL)))
}

# SECTION 4. VIF within each group, stepwise trace and correlations.
for(period in names(X)) {
  x <- X[[period]]
  tables <- list(); removals <- list(); traces <- list()
  for(g in names(GROUPS)) {
    xg <- x[,GROUPS[[g]],drop=FALSE]
    v <- vif_table(xg)
    tr <- vif_trace(xg)
    v$group <- g
    v$rank_within_group <- rank(-v$VIF,ties.method='first')
    # Helper: does the predictor survive the stepwise removal at each threshold?
    for(h in HELPER_THRESHOLDS) {
      gone <- tr$removed$removed[tr$removed$VIF_when_removed>h]
      v[[paste0('kept_by_stepwise_VIF_lt_',h)]] <- !(v$predictor %in% gone)
    }
    tables[[g]] <- v[,c('group','predictor','VIF','R2_on_others','rank_within_group',
      paste0('kept_by_stepwise_VIF_lt_',HELPER_THRESHOLDS))]
    removals[[g]] <- data.frame(group=g,tr$removed)
    traces[[g]] <- data.frame(group=g,tr$long)
  }
  full <- do.call(rbind,tables)
  write.csv(full,file.path(OUT,paste0('VIF_BY_GROUP_',period,'.csv')),row.names=FALSE)
  write.csv(do.call(rbind,removals),
    file.path(OUT,paste0('VIF_STEPWISE_REMOVAL_',period,'.csv')),row.names=FALSE)
  write.csv(do.call(rbind,traces),
    file.path(OUT,paste0('VIF_STEPWISE_TRACE_',period,'.csv')),row.names=FALSE)
  # Correlations across ALL 19 predictors (not VIF): shows between-group overlap.
  cm <- cor(x,method='pearson')
  write.csv(data.frame(predictor=rownames(cm),cm,check.names=FALSE),
    file.path(OUT,paste0('CORRELATION_',period,'.csv')),row.names=FALSE)

  # Figure: VIF within each group (log scale), one panel per group.
  make_vif_fig <- function() {
    op <- par(mfrow=c(1,length(GROUPS)),mar=c(4.5,5,3,1),oma=c(0,0,2.5,0))
    on.exit(par(op))
    xmax <- max(c(full$VIF[is.finite(full$VIF)],HELPER_THRESHOLDS))*1.5
    for(g in names(GROUPS)) {
      z <- full[full$group==g,]
      z <- z[order(z$VIF),]
      barplot(pmin(z$VIF,1e6),names.arg=z$predictor,horiz=TRUE,las=1,log='x',
        xlim=c(1,xmax),col=GROUP_COLOURS[g],border=NA,
        xlab='VIF within group (log scale)',main=g)
      abline(v=HELPER_THRESHOLDS,lty=c(2,3),col='gray30')
    }
    mtext(paste0('Pre-process | ',period,' | VIF within each group',
      ' (dashed = 5, dotted = 10)'),outer=TRUE,cex=1.1,font=2)
  }
  png(file.path(OUT,paste0('FIG_VIF_',period,'.png')),width=3000,height=1300,res=250)
  make_vif_fig(); dev.off()

  # Figure: correlation heatmap with values, predictors ordered by group.
  make_cor_fig <- function() {
    p <- ncol(cm)
    pal <- grDevices::hcl.colors(101,'Blue-Red 3')
    par(mar=c(5,5,3.5,1))
    image(seq_len(p),seq_len(p),t(cm[p:1,]),col=pal,zlim=c(-1,1),
      axes=FALSE,xlab='',ylab='',
      main=paste0('Pre-process | ',period,' | Pearson correlation (S2 | S1 | IND | F)'))
    axis(1,at=seq_len(p),labels=colnames(cm),las=2,cex.axis=0.75)
    axis(2,at=seq_len(p),labels=rev(rownames(cm)),las=1,cex.axis=0.75)
    for(i in seq_len(p)) for(j in seq_len(p)) {
      r <- cm[p+1-j,i]
      text(i,j,sprintf('%.2f',r),cex=0.5,col=if(abs(r)>0.6) 'white' else 'black')
    }
    abline(v=cumsum(lengths(GROUPS))+0.5,h=p-cumsum(lengths(GROUPS))+0.5,
      col='black',lwd=1.5)
  }
  png(file.path(OUT,paste0('FIG_CORRELATION_',period,'.png')),width=2400,height=2300,res=250)
  make_cor_fig(); dev.off()

  cat(sprintf('\n===== %s | VIF within each group =====\n',period))
  print(full[order(full$group,-full$VIF),c('group','predictor','VIF')],row.names=FALSE,digits=4)
  for(g in names(GROUPS)) {
    r <- removals[[g]]
    cat(sprintf('%s stepwise removal order: %s\n',g,paste(r$removed,collapse=' > ')))
  }
}

# SECTION 5. Selection form for the user's by-eye choice.
# Written if absent, or if present but still completely blank (an
# untouched form from an earlier version); a filled-in file is never changed.
form <- do.call(rbind,lapply(names(X),function(period)
  data.frame(period=period,predictor=POOL,group=GROUP[POOL],selected=NA)))
blank <- FALSE
if(file.exists(SELECTION_FILE)) {
  old <- read.csv(SELECTION_FILE,stringsAsFactors=FALSE,colClasses='character')
  blank <- 'selected' %in% names(old) && all(is.na(old$selected) | trimws(old$selected)=='')
}
if(!file.exists(SELECTION_FILE) || blank) {
  write.csv(form,SELECTION_FILE,row.names=FALSE,na='')
  cat('\nWrote selection form:',normalizePath(SELECTION_FILE,winslash='/'),'\n')
  cat('Fill column selected with TRUE/FALSE for every period x predictor.\n')
} else {
  cat('\nSelection file already filled in and was NOT changed:',SELECTION_FILE,'\n')
}
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
cat('NEXT STEP: choose predictors by eye, per period, BEFORE Module A.\n')
############################################################
# END PRE-PROCESS
############################################################
