############################################################
# RUN ALL | from the plot data to the manuscript tables and figures
# Package version of the analysis runner (Zenodo release v1.0.2, 2026-12-28; v1.0.1 2026-12-28; v1.0.0 2026-12-04).
# Runs every step in order with base R (PSOCK cluster), so it works the same on
# Windows, macOS and Linux:
#   checks -> 00 VIF -> Objective 1 (4 datasets at once) -> 04 -> tuning CV
#   (Module A, 4 at once) -> nested CV (Module B; workers share the outer
#   repetitions through checkpoints/, then one assembling run per dataset) ->
#   full-data refit (Module C, 4 at once) -> 01 -> 13, 07, 08, 09 -> the same
#   with --names -> 12 -> scenarios (14, 07-09 with --out, 15) -> a priori
#   model set (17) -> main Objective 2-3 outputs and representativeness (18, 20)
#   -> manuscript figures (33 streams in Python; 25, 26 in R; 27, 28 in Python)
#   -> checks (32 running mean of the outer repetitions; 34 open areas outside the
#   sampled NDVI range)
# Each step writes its logs to logs/run_all/ and, when it finishes, a mark in
# logs/run_all/done/. A rerun skips marked steps, and Module B resumes from its
# checkpoints, so after a crash or a reboot just run this again.
# Usage, from this folder (or double-click run_all.bat on Windows):
#   Rscript run_all.R                  full run
#   Rscript run_all.R --smoke          quick code check of Modules A-C and 13/07-09
#                                      (*_TEST folders, minutes)
#   Rscript run_all.R --workers 3      Module B workers per dataset
#                                      (default: physical cores / 4, at least 1)
#   Rscript run_all.R --from scenarios rerun from this step on
#   Rscript run_all.R --fresh          forget every done mark (outputs are kept)
#   Rscript run_all.R --dry-run        print the steps and commands only
# Steps: vif objective1 objective1_tables module_a module_b module_c
#        objective2 objective3 names fig_s4 scenarios apriori8 main_outputs figures
# Derived from run_all.R RA2 (2026-10-24), the runner of the published run; the
# analysis steps (vif to fig_s4) are unchanged, the report and manuscript builders
# are left out, and the steps after fig_s4 were added for this package.
############################################################
cat('\nRUNNING run_all.R | Version RA2-Z1\n')

# SECTION 0. Folder, options, tools
args_all <- commandArgs(FALSE)
script_arg <- grep('^--file=',args_all,value=TRUE)
ROOT <- if(length(script_arg)) dirname(normalizePath(sub('^--file=','',script_arg[1]),winslash='/')) else getwd()
while(!file.exists(file.path(ROOT,'Forage_Models_ModuleABC.Rproj'))) {
  up <- dirname(ROOT)
  if(up==ROOT) stop('Run this from the Forage_Models_ModuleABC folder (Forage_Models_ModuleABC.Rproj not found)')
  ROOT <- up
}
setwd(ROOT)
ARGS <- commandArgs(trailingOnly=TRUE)
opt_value <- function(name,default) {
  k <- match(name,ARGS)
  if(is.na(k)) return(default)
  if(k==length(ARGS)) stop(paste(name,'needs a value'))
  ARGS[k+1]
}
SMOKE <- '--smoke' %in% ARGS
DRY <- '--dry-run' %in% ARGS
FROM <- opt_value('--from',NA)
STEPS <- c('vif','objective1','objective1_tables','module_a','module_b','module_c',
           'objective2','objective3','names','fig_s4','scenarios','apriori8','main_outputs','figures','checks')
if(!is.na(FROM) && !(FROM %in% STEPS)) stop(paste('Unknown step for --from:',FROM,'; steps:',paste(STEPS,collapse=' ')))
CORES <- parallel::detectCores(logical=FALSE)
if(is.na(CORES)) CORES <- parallel::detectCores()
if(is.na(CORES)) CORES <- 4L
WORKERS <- as.integer(opt_value('--workers',max(1L,CORES %/% 4L)))
if(is.na(WORKERS) || WORKERS<1) stop('--workers must be a whole number of at least 1')
DATASETS <- c('DEC_TUB','JUN_TUB','DEC_AFB','JUN_AFB')
WINDOWS <- .Platform$OS.type=='windows'
RSCRIPT <- file.path(R.home('bin'),if(WINDOWS) 'Rscript.exe' else 'Rscript')
LOGS <- file.path('logs',if(SMOKE) 'run_all_smoke' else 'run_all')
DONE <- file.path(LOGS,'done')
STATUS <- file.path(LOGS,'STATUS.txt')
dir.create(DONE,recursive=TRUE,showWarnings=FALSE)
if(SMOKE || '--fresh' %in% ARGS) unlink(list.files(DONE,full.names=TRUE))
if(!is.na(FROM)) unlink(file.path(DONE,STEPS[match(FROM,STEPS):length(STEPS)]))
stamp <- function() format(Sys.time(),'%Y-%m-%d %H:%M:%S')
say <- function(...) cat(sprintf('[%s] %s\n',stamp(),paste0(...)))
status <- function(x) if(!DRY) writeLines(paste(x,stamp()),STATUS)

cat('Folder :',ROOT,'\n')
cat('R      :',R.version.string,'\n')
cat('Mode   :',if(SMOKE) 'SMOKE TEST (cannot be reported)' else 'production',
    if(DRY) '(dry run)' else '','\n')
cat('Cores  :',CORES,'physical; Module B workers per dataset:',WORKERS,
    '(',WORKERS*length(DATASETS),'R processes at once )\n')
if(!SMOKE) cat('Module B (outer 10 x 100, inner 10 x 100) needs about 145 h per dataset in one process,\n',
  'about 580 CPU-hours in all: at best about',round(580/min(WORKERS*length(DATASETS),CORES)),
  'h here, longer if memory runs short. If the memory in the Task Manager stays\n',
  'above 90%, stop (Ctrl+C), then run again with fewer --workers: finished repetitions are kept.\n')

# SECTION 1. Checks before anything runs (so a missing file does not stop the run after 20 h)
PACKAGES <- c('rpart','randomForest','MuMIn','spdep','car','terra',
              'sf','ggplot2','tidyterra','ggnewscale','ggspatial','patchwork','cowplot')   # second row: figures
missing_pkg <- PACKAGES[!vapply(PACKAGES,requireNamespace,TRUE,quietly=TRUE)]
if(length(missing_pkg)) {
  say('Installing missing R packages: ',paste(missing_pkg,collapse=', '))
  if(!DRY) {
    install.packages(missing_pkg,repos='https://cloud.r-project.org')
    still <- missing_pkg[!vapply(missing_pkg,requireNamespace,TRUE,quietly=TRUE)]
    if(length(still)) stop(paste('Could not install:',paste(still,collapse=', ')))
  }
}
for(p in PACKAGES) if(requireNamespace(p,quietly=TRUE)) cat(sprintf('  %-13s %s\n',p,as.character(packageVersion(p))))
need <- c(file.path(DATASETS,'input',c('dec_understory.csv','jun_understory.csv','dec_forage.csv','jun_forage.csv')),
          'shared/selected_predictors.csv','shared/model_definitions.csv',
          'shared/objective1_candidate_models.csv','shared/objective1_candidate_models_16.csv',
          file.path('shared/raster',c('2019_dec_Composite.tif','2019_jun_Composite.tif',
            paste0('study_area.',c('shp','shx','dbf','prj','cpg')),
            file.path('forest-stand',c('tree_final.tif','ba.final.tif','canopy.final.tif')),
            file.path('natural_earth',c('physical/ne_10m_land.shp','cultural/ne_10m_admin_0_boundary_lines_land.shp')))))
missing_file <- need[!file.exists(need)]
if(length(missing_file)) stop(paste0('Missing files (see README.md, Data; rasters go to shared/raster/):\n  ',
  paste(missing_file,collapse='\n  ')))
say('Input files and rasters found.')

# Python for Figures 1 and S1 (27, 28). Without it only those two figures are skipped.
PY_MODULES <- 'import numpy, pandas, geopandas, rasterio, matplotlib, shapely, scipy, PIL'
has_py <- function(py) suppressWarnings(tryCatch(
  system2(py,c('-c',shQuote(PY_MODULES)),stdout=FALSE,stderr=FALSE)==0,error=function(e) FALSE))
cand <- if(WINDOWS) c('py','python','python3') else c('python3','python')
cand <- cand[nzchar(Sys.which(cand))]
PYTHON <- c(cand[vapply(cand,has_py,TRUE)],'')[1]
cat('  python        ',if(nzchar(PYTHON)) PYTHON else 'NOT FOUND with the modules of requirements.txt (27 and 28 will be skipped)','\n')

# SECTION 2. Running jobs. A job is one Rscript call with its own log; jobs of a
# step run side by side in a PSOCK cluster (base R, works on Windows).
# stdout and stderr go to separate files (one file for both is not portable to Windows)
job <- function(log,script,...) list(log=file.path(LOGS,paste0(log,'.log')),
  err=file.path(LOGS,paste0(log,'.err.log')),args=c(script,...))
run_one <- function(j,rscript,root) {
  setwd(root)
  system2(rscript,j$args,stdout=j$log,stderr=j$err)
}
run_jobs <- function(jobs,n=length(jobs)) {
  for(j in jobs) cat('    ',paste(c('Rscript',j$args),collapse=' '),' > ',j$log,'\n',sep='')
  if(DRY) return(invisible(TRUE))
  n <- max(1L,min(n,length(jobs)))
  st <- if(n==1) lapply(jobs,run_one,rscript=RSCRIPT,root=ROOT) else {
    cl <- parallel::makePSOCKcluster(n)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterApplyLB(cl,jobs,run_one,rscript=RSCRIPT,root=ROOT)
  }
  st <- unlist(st)
  bad <- which(st!=0)
  if(length(bad)) {
    status(paste('FAILED',CURRENT))
    for(b in bad) for(f in c(jobs[[b]]$log,jobs[[b]]$err)) {
      cat('\n---- last lines of',f,'----\n')
      if(file.exists(f)) cat(tail(readLines(f,warn=FALSE),20),sep='\n')
    }
    stop(paste0('Step ',CURRENT,' failed; see ',paste(vapply(jobs[bad],`[[`,'',
      'err'),collapse=', '),'. Fix it and run run_all.R again: finished steps are kept.'))
  }
  invisible(TRUE)
}
ds_script <- function(ds,m) file.path(ds,'scripts',paste0(ds,'_',m,'.R'))
sc <- function(f) file.path('shared','scripts',f)
SM <- if(SMOKE) '--smoke' else character(0)

step_jobs <- list(
  vif=function() run_jobs(list(job('00_vif',sc('00_VIF_screening.R')))),
  objective1=function() run_jobs(lapply(DATASETS,function(ds)
    job(paste0('objective1_',ds),ds_script(ds,'Objective1')))),
  objective1_tables=function() run_jobs(list(job('04_objective1_tables',sc('04_objective1_tables_figures.R')))),
  module_a=function() run_jobs(lapply(DATASETS,function(ds)
    job(paste0('module_a_',ds),ds_script(ds,'Module_A'),SM)),min(length(DATASETS),CORES)),
  module_b=function() {
    if(SMOKE) return(run_jobs(lapply(DATASETS,function(ds)
      job(paste0('module_b_',ds),ds_script(ds,'Module_B'),SM)),min(length(DATASETS),CORES)))
    # stale locks of an interrupted run would stop workers from taking those repetitions
    if(!DRY) for(ds in DATASETS) unlink(file.path(ds,'output','MODULE_B_NESTED_CV','checkpoints','locks'),recursive=TRUE)
    w <- expand.grid(i=seq_len(WORKERS),ds=DATASETS,stringsAsFactors=FALSE)
    run_jobs(lapply(seq_len(nrow(w)),function(k)
      job(sprintf('module_b_%s_worker%d',w$ds[k],w$i[k]),ds_script(w$ds[k],'Module_B'),'--worker')),nrow(w))
    say('Module B workers finished; assembling the results (one dataset at a time, to spare memory).')
    run_jobs(lapply(DATASETS,function(ds) job(paste0('module_b_',ds),ds_script(ds,'Module_B'))),1L)
  },
  module_c=function() run_jobs(lapply(DATASETS,function(ds)
    job(paste0('module_c_',ds),ds_script(ds,'Module_C'),SM)),min(length(DATASETS),CORES)),
  objective2=function() run_jobs(list(job('01_objective2',sc('01_objective2_tables_figures.R')))),
  objective3=function() for(f in c('13_objective3_config_levels','07_objective3_maps',
      '08_objective3_jaccard_bias','09_objective3_plot_ratio'))
    run_jobs(list(job(f,sc(paste0(f,'.R')),SM))),
  names=function() for(f in c('01_objective2_tables_figures','13_objective3_config_levels',
      '07_objective3_maps','08_objective3_jaccard_bias','09_objective3_plot_ratio'))
    run_jobs(list(job(paste0(f,'_names'),sc(paste0(f,'.R')),'--names'))),
  fig_s4=function() run_jobs(list(job('12_cart_tuning_figure',sc('12_objective2_cart_tuning_figure.R')))),
  # scenarios: Overfitted / CV-selected / Underfitted (14), their maps, Jaccard and plot ratios (07-09)
  scenarios=function() {
    for(nm in c(FALSE,TRUE)) {
      run_jobs(list(job(paste0('14_levels',if(nm) '_names'),sc('14_objective3_levels_v6.R'),V5,O3,if(nm) '--names')))
      for(f in c('07_objective3_maps','08_objective3_jaccard_bias','09_objective3_plot_ratio'))
        run_jobs(list(job(paste0(f,'_v6',if(nm) '_names'),sc(paste0(f,'.R')),O3,if(nm) '--names')))
    }
    run_jobs(list(job('15_supplements',sc('15_objective3_v6_supplements.R'),V5,O3)))
  },
  apriori8=function() run_jobs(list(job('17_apriori8',sc('17_objective1_apriori8.R'),V5,
    paste0('--out=',file.path(ROOT,'shared/output/V7/OBJECTIVE1_APRIORI8'))))),
  main_outputs=function() {
    run_jobs(list(job('18_main_outputs',sc('18_objective2_3_main_outputs.R'),V5,paste0('--out=',file.path(ROOT,'shared/output/V7')))))
    run_jobs(list(job('20_representativeness',sc('20_representativeness.R'),
      paste0('--out=',file.path(ROOT,'shared/output/V7/REPRESENTATIVENESS')))))
  },
  figures=function() {
    run_py('33_hydrology_v8')                                       # streams and open water drawn by 25
    run_jobs(list(job('25_main_figures',sc('25_main_figures_v8.R')),job('26_residual_figure',sc('26_residual_figure_v8.R'))))
    for(f in c('27_workflow_figure_v8','28_study_area_figure_v8')) run_py(f)
  },
  checks=function() run_jobs(list(job('32_running_mean',sc('32_running_mean_reps.R'),paste0('--v=',ROOT)),
    job('34_open_areas',sc('34_open_area_extrapolation.R'),paste0('--v=',ROOT))))
)
run_py <- function(f) {                                             # one Python script of the figures step
  log <- file.path(LOGS,paste0(f,'.log')); err <- file.path(LOGS,paste0(f,'.err.log'))
  cat('    ',PYTHON,' ',sc(paste0(f,'.py')),' > ',log,'\n',sep='')
  if(DRY) return(invisible())
  if(!nzchar(PYTHON)) { say('SKIP ',f,' (no Python)'); return(invisible()) }
  if(system2(PYTHON,sc(paste0(f,'.py')),stdout=log,stderr=err)!=0) {
    cat(tail(readLines(err,warn=FALSE),20),sep='\n'); stop(paste0('Step figures failed in ',f,'; see ',err))
  }
}
V5 <- paste0('--v5=',ROOT)                                       # the outputs of the steps up to fig_s4
O3 <- paste0('--out=',file.path(ROOT,'shared/output/OBJECTIVE3_v6'))
SMOKE_STEPS <- c('module_a','module_b','module_c','objective3')

# SECTION 3. The run
t0 <- Sys.time()
for(CURRENT in STEPS) {
  if(SMOKE && !(CURRENT %in% SMOKE_STEPS)) next
  if(file.exists(file.path(DONE,CURRENT))) { say('done already: ',CURRENT); next }
  say('START ',CURRENT); status(paste('running',CURRENT))
  ts <- Sys.time()
  step_jobs[[CURRENT]]()
  if(!DRY) writeLines(stamp(),file.path(DONE,CURRENT))
  say('END   ',CURRENT,sprintf(' (%.1f min)',as.numeric(difftime(Sys.time(),ts,units='mins'))))
}
status(if(SMOKE) 'DONE smoke test' else 'DONE')
say(sprintf('ALL DONE in %.1f h. Logs: %s',as.numeric(difftime(Sys.time(),t0,units='hours')),
  normalizePath(LOGS,winslash='/',mustWork=FALSE)))
if(SMOKE) cat('Smoke-test outputs are in the *_TEST folders and cannot be reported.\n')
############################################################
# END RUN ALL
############################################################
