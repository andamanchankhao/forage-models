############################################################
# SHARED | OBJECTIVE 3 | levels v6 supplements (2026-11-04, O3-L6-S1)
# Two tables that support the v6 text; fits nothing that enters the levels.
#  (1) OBJ3_RF_PLATFORM_CHECK.csv: all 35 RF settings refitted here with Module C's
#      seed against 13's v5 Windows fitted values (see 14).
#  (2) OBJ3_OBSERVED_TUB_AFB.csv: field-measured agreement of TUB and AFB at the
#      119 plots (Pearson, Spearman; Jaccard of the top and bottom 20% of plots).
# Usage: Rscript shared/scripts/15_objective3_v6_supplements.R --v5=<dir> --out=<dir>
############################################################
args <- commandArgs(trailingOnly=TRUE)
val <- function(k) sub(paste0('^--',k,'='),'',grep(paste0('^--',k,'='),args,value=TRUE)[1])
V5 <- val('v5'); TAB <- file.path(val('out'),'tables')
cand <- read.csv(file.path(V5,'shared/output/OBJECTIVE3/tables/OBJ3_CONFIG_CANDIDATES.csv'))
fits <- read.csv(file.path(V5,'shared/output/OBJECTIVE3/tables/OBJ3_CONFIG_FULLFIT_PLOTS.csv'))
DS <- list(DEC_TUB=c('dec_understory','biomass'),JUN_TUB=c('jun_understory','biomass'),
           DEC_AFB=c('dec_forage','available'),JUN_AFB=c('jun_forage','available'))
out <- list()
for(ds in names(DS)) {
  d <- read.csv(sprintf('%s/input/%s.csv',ds,DS[[ds]][1]),check.names=FALSE); y <- d[[DS[[ds]][2]]]
  b <- readRDS(file.path(V5,ds,'output',paste0('MODULE_C_FINAL_',ds),'FINAL_MODEL_BUNDLE.rds'))
  X <- b$residual_predictors; base <- as.numeric(predict(b$m1$fit,newdata=d,type='response'))
  z <- cand[cand$dataset==ds & cand$model_id=='M4',]
  for(k in seq_len(nrow(z))) {
    set.seed(20261018L+300001L)
    rf <- randomForest::randomForest(x=d[,X],y=y-base,ntree=100,nodesize=z$nodesize[k],mtry=z$mtry[k],importance=TRUE,keep.forest=TRUE)
    h <- base+as.numeric(predict(rf,d[,X])); f <- fits[fits$dataset==ds & fits$config_id==z$config_id[k],]
    out[[length(out)+1]] <- data.frame(dataset=ds,config_id=z$config_id[k],nodesize=z$nodesize[k],mtry=z$mtry[k],
      max_abs_difference=max(abs(h-f$fitted[match(d$plot,f$plot)])),Full_R2_v5=z$Full_R2[k],Full_R2_here=1-sum((y-h)^2)/sum((y-mean(y))^2))
  }
}
write.csv(do.call(rbind,out),file.path(TAB,'OBJ3_RF_PLATFORM_CHECK.csv'),row.names=FALSE)
o <- list()
for(per in c('DEC','JUN')) {
  t <- read.csv(sprintf('%s_TUB/input/%s_understory.csv',per,tolower(per)))$biomass
  a <- read.csv(sprintf('%s_AFB/input/%s_forage.csv',per,tolower(per)))$available
  J <- function(x,y) sum(x&y)/sum(x|y)
  ht <- t>=quantile(t,.8); ha <- a>=quantile(a,.8); lt <- t<=quantile(t,.2); la <- a<=quantile(a,.2)
  o[[per]] <- data.frame(period=per,n=length(t),Pearson_r=cor(t,a),Spearman_rho=cor(t,a,method='spearman'),
    Spearman_p=suppressWarnings(cor.test(t,a,method='spearman',exact=FALSE))$p.value,n_top=sum(ht),n_top_both=sum(ht&ha),
    Jaccard_top20=J(ht,ha),n_bottom=sum(lt),n_bottom_both=sum(lt&la),Jaccard_bottom20=J(lt,la))
}
write.csv(do.call(rbind,o),file.path(TAB,'OBJ3_OBSERVED_TUB_AFB.csv'),row.names=FALSE)
print(do.call(rbind,o),digits=3)

# (3) OBJ3_OBSERVED_JACCARD_FRACTIONS.csv (2026-11-13, the user's request): field-measured TUB-AFB
#     Jaccard at the 119 plots for the top and bottom 10/20/30% of plots, the same fractions as the
#     map Jaccard. A class holds the k = round(f * n) plots with the highest (lowest) values.
#     95% CI: 2,000 bootstrap resamples of plots; null: 2,000 permutations of AFB against TUB
#     (one-sided p = share of permutations with Jaccard >= observed).
set.seed(20261113L)
B <- 2000L
jac_k <- function(t,a,f,side) {
  k <- round(f*length(t)); s <- if(side=='high') -1 else 1
  it <- order(s*t,runif(length(t)))[1:k]; ia <- order(s*a,runif(length(a)))[1:k]
  x <- seq_along(t) %in% it; y <- seq_along(a) %in% ia; sum(x&y)/sum(x|y)
}
fr <- list()
for(per in c('DEC','JUN')) {
  t <- read.csv(sprintf('%s_TUB/input/%s_understory.csv',per,tolower(per)))$biomass
  a <- read.csv(sprintf('%s_AFB/input/%s_forage.csv',per,tolower(per)))$available
  for(side in c('high','low')) for(f in c(0.1,0.2,0.3)) {
    obs <- jac_k(t,a,f,side)
    boot <- replicate(B,{ i <- sample.int(length(t),replace=TRUE); jac_k(t[i],a[i],f,side) })
    perm <- replicate(B,jac_k(t,sample(a),f,side))
    fr[[length(fr)+1L]] <- data.frame(period=per,priority=side,fraction=f,n_plots=length(t),
      k=round(f*length(t)),Jaccard=obs,CI_low=unname(quantile(boot,0.025)),CI_high=unname(quantile(boot,0.975)),
      null_mean=mean(perm),null_p_one_sided=mean(perm>=obs),Jaccard_if_independent=f/(2-f))
  }
}
fr <- do.call(rbind,fr)
write.csv(fr,file.path(TAB,'OBJ3_OBSERVED_JACCARD_FRACTIONS.csv'),row.names=FALSE)
print(fr,digits=3)
