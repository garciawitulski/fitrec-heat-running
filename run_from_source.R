# Prepare source data in R, estimate and make tables in Stata, draw figures in R.
# Rscript --vanilla run_from_source.R --stage prepare --download
# Rscript --vanilla run_from_source.R --stage all --stata /path/to/Stata --download
local({
  args <- commandArgs(trailingOnly=TRUE)
  script <- grep("^--file=",commandArgs(),value=TRUE)
  repo <- if(length(script)) dirname(normalizePath(sub("^--file=","",script[1]),winslash="/")) else getwd()
  opt <- list(stage="prepare",work_dir=file.path(repo,"data/processed/local/rebuild"),
              raw_dir=file.path(repo,"data/raw"),weather_cache=NULL,input_dir=NULL,stata=NULL,workers=4L,download=FALSE,install=FALSE)
  i <- 1L
  while(i<=length(args)) {
    flag <- args[i]
    if(flag%in%c("--download","--install")) opt[[substring(flag,3)]] <- TRUE
    else {
      key <- gsub("-","_",substring(flag,3),fixed=TRUE)
      if(!startsWith(flag,"--")||!key%in%names(opt)||i==length(args)) stop("Unknown or incomplete option: ",flag)
      i<-i+1L;opt[[key]]<-args[i]
    }
    i<-i+1L
  }
  stages <- c("source","weather","panels","prepare","estimate","figures","all")
  if(!opt$stage%in%stages)stop("--stage must be one of ",paste(stages,collapse=", "))
  if(!is.null(opt$input_dir)&&!opt$stage%in%c("all","estimate"))stop("--input-dir is supported only with --stage all or estimate")
  opt$workers<-as.integer(opt$workers)
  if(is.na(opt$workers)||opt$workers<1L||opt$workers>4L)stop("Use 1 to 4 workers")
  lib <- file.path(repo,".R-library")
  if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
  packages <- c("data.table","jsonlite","digest","openssl","arrow","haven","geosphere","sf","clock","ncdf4","ecmwfr","ggplot2","patchwork")
  absent <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(absent)&&opt$install) {
    dir.create(lib,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
    install.packages(absent,lib=lib,repos="https://cloud.r-project.org")
  }
  absent <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(absent))stop("Install these R packages or use --install: ",paste(absent,collapse=", "))
  if(opt$stage%in%c("all","estimate")&&(is.null(opt$stata)||!nzchar(opt$stata)))
    stop("Set --stata to your Stata executable for estimation, or run do run.do source in Stata after preparation")
  dir.create(opt$work_dir,recursive=TRUE,showWarnings=FALSE)
  work <- normalizePath(opt$work_dir,winslash="/",mustWork=TRUE)
  if(work==normalizePath(repo,winslash="/"))stop("Choose a separate work directory")
  cache <- if(is.null(opt$weather_cache))file.path(work,"data/external") else normalizePath(opt$weather_cache,winslash="/",mustWork=TRUE)
  inputs <- if(is.null(opt$input_dir))file.path(work,"data/record_level") else normalizePath(opt$input_dir,winslash="/",mustWork=TRUE)
  source(file.path(repo,"source_workflow/R/source.R"))
  source(file.path(repo,"source_workflow/R/weather.R"))
  source(file.path(repo,"source_workflow/R/weather_cds.R"))
  source(file.path(repo,"source_workflow/R/weather_extra.R"))
  source(file.path(repo,"source_workflow/R/panels.R"))
  library(data.table)
  receipts <- file.path(work,"receipts");dir.create(receipts,showWarnings=FALSE)
  sha <- function(path)digest::digest(file=path,algo="sha256")
  code_paths <- c(file.path(repo,"run_from_source.R"),list.files(file.path(repo,"source_workflow/R"),pattern="\\.R$",full.names=TRUE))
  code <- setNames(vapply(code_paths,sha,character(1)),substring(code_paths,nchar(repo)+2L))
  stage_code <- function(stage) {
    paths<-switch(stage,
      source=list.files(file.path(repo,"source_workflow/R"),pattern="^source.*\\.R$",full.names=TRUE),
      weather=c(list.files(file.path(repo,"source_workflow/R"),pattern="^weather.*\\.R$",full.names=TRUE),file.path(repo,"source_workflow/R/panels.R")),
      panels=c(list.files(file.path(repo,"source_workflow/R"),pattern="^weather.*\\.R$",full.names=TRUE),file.path(repo,"source_workflow/R/panels.R")),
      estimation=c(file.path(repo,"run.do"),list.files(file.path(repo,"record_level/stata"),pattern="\\.do$",full.names=TRUE),
        list.files(file.path(repo,"scripts/stata"),pattern="\\.do$",full.names=TRUE),list.files(file.path(repo,"scripts/spec"),pattern="\\.csv$",full.names=TRUE),
        list.files(file.path(repo,"data/aggregate"),pattern="\\.csv$",full.names=TRUE),list.files(file.path(repo,"data/published"),pattern="\\.csv$",full.names=TRUE,recursive=TRUE)),
      figures=c(file.path(repo,c("run.R","scripts/R/figures.R")),list.files(file.path(repo,"data/published/figures"),full.names=TRUE)))
    paths<-sort(unique(c(file.path(repo,"run_from_source.R"),paths)))
    setNames(vapply(paths,sha,character(1)),substring(paths,nchar(repo)+2L))
  }
  hashes <- function(paths) {
    paths<-normalizePath(paths,winslash="/",mustWork=TRUE)
    as.list(setNames(vapply(paths,sha,character(1)),paths))
  }
  verify_receipt <- function(stage) {
    path<-file.path(receipts,paste0(stage,".json"))
    if(!file.exists(path))stop("Missing ",stage," receipt; run that stage first")
    r<-jsonlite::fromJSON(path,simplifyVector=FALSE)
    if(!identical(unlist(r$code,use.names=TRUE),stage_code(stage)))stop("The ",stage," code changed; rerun that stage")
    for(group in c("inputs","outputs"))for(p in names(r[[group]])) {
      if(!file.exists(p)||sha(p)!=r[[group]][[p]])stop("The ",stage," ",group," changed; rerun that stage")
    }
    if(stage=="weather")verify_receipt("source")
    if(stage=="panels")verify_receipt("weather")
    invisible(path)
  }
  git_info<-function(args)tryCatch(system2("git",c("-C",shQuote(repo),args),stdout=TRUE,stderr=FALSE),error=function(e)"unavailable")
  record <- list(status="running",stage=opt$stage,started_utc=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),
    R=R.version.string,packages=setNames(lapply(packages,function(p)as.character(packageVersion(p))),packages),code=as.list(code),
    git=list(branch=git_info(c("branch","--show-current")),commit=git_info(c("rev-parse","HEAD")),status=git_info(c("status","--short"))))
  manifest <- file.path(work,"reproduction.json")
  persist <- function()jsonlite::write_json(record,manifest,auto_unbox=TRUE,pretty=TRUE,null="null",digits=16)
  persist()
  stage_done <- function(stage,paths,stage_inputs) {
    stopifnot(all(file.exists(paths)))
    for(p in names(stage_inputs))if(sha(p)!=stage_inputs[[p]])stop("A ",stage," input changed during execution")
    receipt<-list(stage=stage,code=as.list(stage_code(stage)),completed_utc=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),
                  inputs=stage_inputs,outputs=hashes(paths),runtime=list(R=R.version.string,packages=record$packages))
    jsonlite::write_json(receipt,file.path(receipts,paste0(stage,".json")),auto_unbox=TRUE,pretty=TRUE)
  }
  tryCatch({
    if(opt$stage%in%c("source","prepare","all")&&is.null(opt$input_dir)) {
      manifest_raw<-data.frame(name=c("endomondoHR.json.gz","endomondoMeta.json.gz"),bytes=c(1995378519,1088266461),
        sha256=c("31a49f8ec2fa5d038983e7b3bfe35f5f7eabee581180c803023f011f046681b9","fb6956c506aa068f2f7d2a64478a286b5d663e45052caca1020988cffc475b6f"))
      dir.create(opt$raw_dir,recursive=TRUE,showWarnings=FALSE)
      options(timeout=max(14400,getOption("timeout")))
      for(j in seq_len(nrow(manifest_raw))) {
        dest<-file.path(opt$raw_dir,manifest_raw$name[j]);tmp<-dest
        if(!file.exists(dest)) {
          if(!opt$download)stop("Missing original FitRec file; supply --raw-dir or use --download")
          tmp<-tempfile("fitrec-",tmpdir=opt$raw_dir)
          download.file(paste0("https://mcauleylab.ucsd.edu/public_datasets/gdrive/fitrec/",manifest_raw$name[j]),tmp,mode="wb",method="libcurl")
        }
        if(file.info(tmp)$size!=manifest_raw$bytes[j]||sha(tmp)!=manifest_raw$sha256[j])stop("Original FitRec release checksum mismatch: ",manifest_raw$name[j])
        if(tmp!=dest&&!file.rename(tmp,dest))stop("Cannot install verified FitRec archive")
      }
      stage_inputs<-hashes(file.path(opt$raw_dir,manifest_raw$name))
      build_source(work,opt$raw_dir,workers=opt$workers,download=opt$download)
      stage_done("source",file.path(work,"data/interim",paste0(c("hr_session_audit","metadata_sessions","stage1b_clock_sessions","stage1b_metadata_history","stage1b_sessions"),".parquet")),stage_inputs)
    }
    if(opt$stage%in%c("weather","prepare","all")&&is.null(opt$input_dir)) {
      verify_receipt("source");stage_inputs<-hashes(file.path(receipts,"source.json"))
      s<-panel_read(file.path(work,"data/interim/stage1b_sessions.parquet"))
      weather<-weather_prepare(s,cache,work,download=opt$download)
      behaviour<-build_behaviour(work,weather)
      weather_edge(behaviour$sessions,weather$land_index,cache,work,download=opt$download)
      cells<-unique(behaviour$sessions[!is.na(day_max_c),cell_10km])
      weather_extra(cells,weather$plans,cache,work,download=opt$download)
      stage_done("weather",c(file.path(work,"analyses/heat_behaviour_20261001/private",c("sessions.parquet","runner_days.parquet")),
                              file.path(work,"weather",c("era5_land.rds","era5_land_edge.rds","extra.rds"))),stage_inputs)
      rm(weather,behaviour,s);gc()
    }
    if(opt$stage%in%c("panels","prepare","all")&&is.null(opt$input_dir)) {
      verify_receipt("weather");stage_inputs<-hashes(file.path(receipts,"weather.json"))
      sessions<-panel_read(file.path(work,"analyses/heat_behaviour_20261001/private/sessions.parquet"))
      days<-panel_read(file.path(work,"analyses/heat_behaviour_20261001/private/runner_days.parquet"))
      index<-weather_temperature_index(cache,"era5_land",work)
      edge<-weather_temperature_index(cache,"era5_land_edge",work)
      for(key in names(edge))index[[key]]<-c(index[[key]],edge[[key]])
      history<-build_daily_history(sessions,index);rm(index,edge);gc()
      plans<-readRDS(file.path(work,"weather/assignments.rds"))$plans
      extra<-weather_extra(unique(sessions[!is.na(day_max_c),cell_10km]),plans,cache,work,download=FALSE)
      main<-sessions[!is.na(day_max_c)];panel<-days[!is.na(day_max_c)];modal<-panel_modal(sessions)
      main_extra<-cbind(main[,.(session_hash)],extra_daily_table(extra,main$cell_10km,main$day_start_utc,main$day_end_utc))
      zone<-setNames(modal$zone,modal$user_hash);key<-setNames(modal$cell_10km,modal$user_hash)
      starts<-ends<-rep(NA_real_,nrow(panel))
      for(z in unique(zone[panel$user_hash])) {
        ii<-which(zone[panel$user_hash]==z);starts[ii]<-weather_midnight(panel$local_date[ii],z);ends[ii]<-weather_midnight(panel$local_date[ii]+1,z)
      }
      panel_extra<-cbind(panel[,.(user_hash,date_key=as.character(local_date))],extra_daily_table(extra,unname(key[panel$user_hash]),starts,ends))
      build_panel_exports(work,sessions,days,history,main_extra,panel_extra)
      stage_done("panels",list.files(inputs,pattern="\\.(parquet|dta)$",full.names=TRUE),stage_inputs)
    }
    results<-file.path(work,"stata/reproduced")
    if(opt$stage%in%c("all","estimate")) {
      if(is.null(opt$input_dir))verify_receipt("panels")
      if(!all(file.exists(file.path(inputs,paste0(c("sessions","runner_days","runner_weeks","recorded_runs","clock_zones","clock_changes"),".dta")))))stop("Six Stata input files are required")
      stage_inputs<-hashes(file.path(inputs,paste0(c("sessions","runner_days","runner_weeks","recorded_runs","clock_zones","clock_changes"),".dta")))
      dir.create(file.path(work,"stata"),showWarnings=FALSE)
      marker<-file.path(work,"stata/completed.txt");if(file.exists(marker))unlink(marker)
      safe<-function(x){if(grepl('["$`]',x))stop("Unsupported quote or macro character in Stata path");gsub("\\","/",x,fixed=TRUE)}
      wrapper<-file.path(work,"stata/run_source.do")
      writeLines(c(paste0('global HEAT_REPO "',safe(repo),'"'),paste0('global HEAT_IN "',safe(inputs),'"'),
        paste0('global HEAT_RL_OUT "',safe(file.path(work,"stata")),'"'),paste0('global HEAT_OUT "',safe(results),'"'),
        'do "$HEAT_REPO/run.do" source',paste0('file open done using "',safe(marker),'", write replace'),
        'file write done "completed" _n','file close done','exit, clear'),wrapper)
      flags<-if(.Platform$OS.type=="windows")c("/e","do",shQuote(wrapper)) else c("-b","do",shQuote(wrapper))
      status<-system2(opt$stata,flags,stdout=file.path(work,"stata/batch_stdout.log"),stderr=file.path(work,"stata/batch_stderr.log"),wait=TRUE)
      if(status!=0L||!file.exists(marker))stop("Stata did not complete; inspect the logs in ",file.path(work,"stata"))
      paths<-list.files(results,recursive=TRUE,full.names=TRUE)
      paths<-paths[!grepl("/figures/|/figure_sessionInfo[.]txt$",paths)]
      stage_done("estimation",paths,stage_inputs)
    }
    if(opt$stage%in%c("all","figures")) {
      verify_receipt("estimation")
      stage_inputs<-hashes(c(file.path(results,"estimates/contrasts.csv"),list.files(file.path(results,"aggregate"),full.names=TRUE)))
      rscript<-file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript")
      status<-system2(rscript,c("--vanilla",shQuote(file.path(repo,"run.R")),shQuote(results)))
      if(status!=0L)stop("Figure production failed")
      stage_done("figures",list.files(file.path(results,"figures"),full.names=TRUE),stage_inputs)
    }
    record$status<-"completed";record$completed_utc<-format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC")
    record$input_directory<-inputs;record$results_directory<-results;persist()
    message("Completed ",opt$stage,". Workspace: ",work)
  },error=function(e){record$status<<-"failed";record$error<<-conditionMessage(e);persist();stop(e)})
})
