# Small synthetic checks of source syntax and local-day/weather boundaries.
# They do not fit a scientific model or replace the study's raw-data validation.
args <- commandArgs(trailingOnly=TRUE)
repo <- if(length(args))normalizePath(args[1],winslash="/") else getwd()
source(file.path(repo,"source_workflow/R/source.R"))
source(file.path(repo,"source_workflow/R/source_selftest.R"))
library(data.table)
source_selftest()
source(file.path(repo,"source_workflow/R/weather.R"))
source(file.path(repo,"source_workflow/R/weather_extra.R"))
source(file.path(repo,"source_workflow/R/panels.R"))
for(p in list.files(repo,pattern="[.]R$",recursive=TRUE,full.names=TRUE)) {
  if(grepl("[/\\](data|outputs|results|[.]R-library)[/\\]",p))next
  invisible(parse(p))
}
value <- source_parse_record("{'sport': 'run', 'samples': [1, 2, 3], 'flag': True, 'missing': None}")
stopifnot(identical(value$sport,"run"),identical(value$flag,TRUE),is.null(value$missing),identical(as.numeric(value$samples),c(1,2,3)))
value <- source_parse_record("{'None': 'True False None', 'literal': None, 'flag': False}")
stopifnot(identical(value$None,"True False None"),is.null(value$literal),identical(value$flag,FALSE))
bad <- try(source_parse_record("{'value': function_call() }"),silent=TRUE)
stopifnot(inherits(bad,"try-error"))
for(pair in list(c("2020-03-08",23L),c("2020-11-01",25L))) {
  day <- as.Date(pair[1]); n <- as.integer(pair[2])
  ss <- weather_midnight(day,"America/New_York");ee <- weather_midnight(day+1,"America/New_York")
  stopifnot(length(day_hours(ss,ee))==n,ee-ss==n*3600)
}
midnight <- weather_midnight(as.Date("2018-11-04"),"America/Sao_Paulo")
stopifnot(format(as.POSIXct(midnight,origin="1970-01-01",tz="America/Sao_Paulo"),"%H:%M")=="01:00")
start <- as.numeric(as.POSIXct("2014-01-01",tz="UTC"))
index <- list(test=list(list(first=start,t=rep(293.15,24),d=rep(283.15,24))))
result <- day_metrics(index,"test",start,start+86400,20)
stopifnot(abs(result$day_max_c-20)<1e-10,result$session_day_percentile==.5,result$heat_avoided_c==0)
index$test[[1]]$d[7]<-NA_real_
stopifnot(is.na(day_metrics(index,"test",start,start+86400)$day_max_c))
extra <- list(test=list(first=start,tp=rep(.001,25),ssrd=rep(1e6,25),u10=rep(3,25),v10=rep(4,25)))
result <- extra_daily_values(extra,"test",start,start+86400)
stopifnot(max(abs(result-c(24,5,24)))<1e-10)
extra$test$tp[25]<-NA_real_
stopifnot(all(is.na(extra_daily_values(extra,"test",start,start+86400))))
terms <- panel_temporal(c(start,start),c(1,-1),c("2014-01-01","2014-01-01"))
stopifnot(all(terms$year==2014L),all(terms$dow==2L),max(abs(terms$season_sin1))<1e-12,
          max(abs(terms$season_cos1-c(1,-1)))<1e-12)
message("Source syntax, local days, weather completeness and calendar terms passed")
