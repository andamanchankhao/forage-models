############################################################
# SHARED | OBJECTIVE 3 | STEP 4 | AFB/TUB RATIO AT THE 119 PLOTS
# CSU style - ASCII source for Windows RStudio
# Runs AFTER 13_objective3_config_levels.R; reads its full-data fitted values.
# Plan v3 (the user's decisions, 2026-10-21): on the 119 plots only (NOT
# the predicted surface), compare the predicted ratio
#   pred AFB / pred TUB  (full-data fitted values of each level configuration)
# with the observed ratio obs AFB / obs TUB, for each model level.
# Agreement: Pearson r, Spearman rho and Lin's concordance correlation
# coefficient (CCC), on the ratio and on the log ratio, plus the mean
# difference (pred - obs) and the RMSE. Plots with pred TUB <= 0 (ratio)
# or pred TUB or AFB <= 0 (log ratio) are flagged and excluded.
# --names: figure with full model names, written to figures_names/.
# --smoke: read and write output/OBJECTIVE3_TEST; cannot be reported.
# Date: 2026-10-23  Version: O3-10 (plan v4: configuration-level picks of 13; O3-6 2026-10-23
# levels renamed; O3-5 2026-10-22)
############################################################
cat('\nRUNNING 09_objective3_plot_ratio.R | Version O3-10\n')
ROOT <- normalizePath(getwd(),winslash='/')
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  if(dirname(ROOT)==ROOT) stop('Start R inside Forage_Models_ModuleABC-201026/')
  ROOT <- dirname(ROOT)
}
setwd(file.path(ROOT,'shared'))

# SECTION 1. Settings and inputs.
SMOKE <- '--smoke' %in% commandArgs(trailingOnly=TRUE)
OUT <- if(SMOKE) 'output/OBJECTIVE3_TEST' else 'output/OBJECTIVE3'
# --out=<dir>: read and write another Objective 3 folder (levels v6, 2026-11-04).
OUT_ARG <- grep('^--out=',commandArgs(trailingOnly=TRUE),value=TRUE)
if(length(OUT_ARG)) OUT <- sub('^--out=','',OUT_ARG[1])
NAMES_MODE <- '--names' %in% commandArgs(trailingOnly=TRUE)   # full model names (manuscript)
lvlab <- function(x) if(NAMES_MODE) { x <- gsub('Optimal fitted','CV-hybrid',x,fixed=TRUE); x <- gsub('Overfitted','AF-selected',x,fixed=TRUE)
  gsub('Underfitted','AICc-GLM',x,fixed=TRUE) } else x   # advisor C2 names (2026-12-09); CSVs keep Overfitted / Optimal fitted / Underfitted
REG <- read.csv('model_definitions.csv',stringsAsFactors=FALSE)
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,if(NAMES_MODE) 'figures_names' else 'figures')
dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
lev <- read.csv(file.path(TAB,'OBJ3_MODEL_LEVELS.csv'),stringsAsFactors=FALSE)
# Configuration label: code (M4: nodesize 5, mtry 1) or, with --names, full name and setting.
lab <- function(ds,cid) { k <- match(paste(ds,cid),paste(lev$dataset,lev$config_id))
  nm <- if(NAMES_MODE) setNames(REG$model,REG$model_id)[[lev$model_id[k]]] else lev$model_id[k]
  if(lev$setting[k]=='none') nm else sprintf('%s (%s)',nm,lev$setting[k]) }
PERIODS <- c('DEC','JUN')
LEVELS <- c('Overfitted','Optimal fitted','Underfitted')
LEVELS_MAIN <- LEVELS
FITS <- read.csv(file.path(TAB,'OBJ3_CONFIG_FULLFIT_PLOTS.csv'),stringsAsFactors=FALSE)
# Wide table of one dataset: plot, observed, then one column per configuration.
fits_of <- function(ds) { f <- FITS[FITS$dataset==ds,]
  w <- reshape(f[,c('plot','observed','config_id','fitted')],idvar=c('plot','observed'),
    timevar='config_id',direction='wide')
  names(w) <- sub('^fitted\\.(.*)$','\\1_fullfit',names(w)); w }
model_of <- function(ds,level) lev$config_id[lev$dataset==ds & lev$level==level]
# Lin (1989): 2 cov / (var_x + var_y + (mean_x - mean_y)^2), population moments.
ccc <- function(x,y) { mx <- mean(x); my <- mean(y)
  2*mean((x-mx)*(y-my))/(mean((x-mx)^2)+mean((y-my)^2)+(mx-my)^2) }
agree <- function(obs,pred) {
  pe <- suppressWarnings(cor.test(obs,pred,method='pearson'))
  sp <- suppressWarnings(cor.test(obs,pred,method='spearman',exact=FALSE))
  c(n=length(obs),Pearson_r=unname(pe$estimate),Pearson_CI_low=pe$conf.int[1],
    Pearson_CI_high=pe$conf.int[2],Pearson_p=pe$p.value,Spearman_rho=unname(sp$estimate),
    Spearman_p=sp$p.value,CCC=ccc(obs,pred),Mean_difference=mean(pred-obs),
    RMSE=sqrt(mean((pred-obs)^2)))
}

# SECTION 2. Plot-level ratios and agreement.
plot_rows <- list(); stats <- list()
for(per in PERIODS) {
  ft <- fits_of(paste0(per,'_TUB')); fa <- fits_of(paste0(per,'_AFB'))
  if(!identical(ft$plot,fa$plot)) stop(paste(per,': TUB and AFB plot order differs'))
  obs_ratio <- fa$observed/ft$observed
  if(any(ft$observed<=0)) stop(paste(per,': observed TUB <= 0'))
  for(level in LEVELS) {
    mt <- model_of(paste0(per,'_TUB'),level); ma <- model_of(paste0(per,'_AFB'),level)
    pt <- ft[[paste0(mt,'_fullfit')]]; pa <- fa[[paste0(ma,'_fullfit')]]
    ok_ratio <- pt>0
    ok_log <- pt>0 & pa>0
    pred_ratio <- ifelse(ok_ratio,pa/pt,NA_real_)
    plot_rows[[length(plot_rows)+1L]] <- data.frame(period=per,level=level,TUB_config=mt,AFB_config=ma,
      plot=ft$plot,observed_TUB=ft$observed,observed_AFB=fa$observed,fitted_TUB=pt,fitted_AFB=pa,
      observed_ratio=obs_ratio,predicted_ratio=pred_ratio,
      flag_pred_TUB_not_positive=!ok_ratio,flag_pred_AFB_not_positive=pa<=0)
    for(scale in c('ratio','log_ratio')) {
      ok <- if(scale=='ratio') ok_ratio else ok_log
      o <- obs_ratio[ok]; p <- pa[ok]/pt[ok]
      if(scale=='log_ratio') { o <- log(o); p <- log(p) }
      stats[[length(stats)+1L]] <- data.frame(period=per,level=level,TUB_config=mt,AFB_config=ma,
        scale=scale,n_excluded=sum(!ok),t(agree(o,p)))
    }
  }
}
plot_rows <- do.call(rbind,plot_rows)
stats <- do.call(rbind,stats)
write.csv(plot_rows,file.path(TAB,'OBJ3_PLOT_RATIO_119.csv'),row.names=FALSE)
write.csv(stats,file.path(TAB,'OBJ3_PLOT_RATIO_AGREEMENT.csv'),row.names=FALSE)

# SECTION 3. Figure: log observed vs log predicted ratio, 2 periods x 3 levels.
INK <- '#3d3d3a'
LEVEL_COL <- c(Overfitted='#eb6834',`Optimal fitted`='#2a78d6',Underfitted='#1baf7a')
fig_ratio <- function() {
  par(mfrow=c(2,3),mar=c(4.2,4.4,4.6,1),mgp=c(2.5,0.6,0),col.axis=INK,col.lab=INK)
  z_all <- plot_rows[plot_rows$level %in% LEVELS_MAIN & !is.na(plot_rows$predicted_ratio) &
    plot_rows$predicted_ratio>0,]
  lim <- range(log10(c(z_all$observed_ratio,z_all$predicted_ratio)))
  for(per in PERIODS) for(level in LEVELS_MAIN) {
    z <- z_all[z_all$period==per & z_all$level==level,]
    s <- stats[stats$period==per & stats$level==level & stats$scale=='log_ratio',]
    plot(log10(z$observed_ratio),log10(z$predicted_ratio),pch=16,cex=0.8,col=LEVEL_COL[[level]],
      xlim=lim,ylim=lim,xlab='log10 observed AFB/TUB',ylab='log10 predicted AFB/TUB',
      main=sprintf('%s | %s\nTUB: %s\nAFB: %s',per,lvlab(level),lab(paste0(per,'_TUB'),s$TUB_config),
        lab(paste0(per,'_AFB'),s$AFB_config)),font.main=1,cex.main=0.8,col.main=INK)
    abline(0,1,lty=2,col='gray45')
    legend('topleft',bty='n',cex=0.8,text.col=INK,
      legend=c(sprintf('r = %.2f',s$Pearson_r),sprintf('rho = %.2f',s$Spearman_rho),
        sprintf('CCC = %.2f',s$CCC),sprintf('n = %d',s$n)))
  }
}
png(file.path(FIG,'FIG_O3_PLOT_RATIO.png'),width=3300,height=2200,res=250)
fig_ratio(); invisible(dev.off())

cat('\n===== AFB/TUB RATIO AT THE 119 PLOTS (full-data fitted) =====\n')
print(stats[,c('period','level','TUB_config','AFB_config','scale','n','Pearson_r','Spearman_rho','CCC',
  'Mean_difference')],row.names=FALSE,digits=3)
cat('Outputs:',normalizePath(OUT,winslash='/'),'\n')
############################################################
# END OBJECTIVE 3 STEP 4
############################################################
