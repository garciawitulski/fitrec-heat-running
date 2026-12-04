# Draw the figures from estimates exported by Stata.
# Rscript --vanilla run.R [path/to/Stata/results] [--install]
local({
  args <- commandArgs(trailingOnly=TRUE)
  install <- "--install" %in% args
  args <- setdiff(args,"--install")
  if(length(args)>1L) stop("Usage: Rscript --vanilla run.R [Stata results directory] [--install]")
  script <- grep("^--file=",commandArgs(),value=TRUE)
  repo <- if(length(script)) dirname(normalizePath(sub("^--file=","",script[1]),winslash="/")) else getwd()
  lib <- file.path(repo,".R-library")
  if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
  needed <- c("data.table","ggplot2","patchwork")
  missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)&&install) {
    dir.create(lib,showWarnings=FALSE); .libPaths(c(lib,.libPaths()))
    install.packages(missing,lib=lib,repos="https://cloud.r-project.org")
  }
  if(any(!vapply(needed,requireNamespace,logical(1),quietly=TRUE))) stop("Install ",paste(needed,collapse=", ")," or use --install")
  suppressPackageStartupMessages(library(data.table))
  stata_out <- if(length(args)) normalizePath(args[1],winslash="/",mustWork=TRUE) else file.path(repo,"outputs/reproduced_stata")
  public_out <- Sys.getenv("FITREC_HEAT_OUTPUT",unset=stata_out)
  read_csv <- function(path,...) fread(path,encoding="UTF-8",na.strings=c("","NA"),...)
  path <- file.path(stata_out,"estimates/contrasts.csv")
  if(!file.exists(path)) stop("Run the Stata tables script first; missing ",path)
  ESTIMATES <- read_csv(path)
  figure_aggregate <- file.path(stata_out,"aggregate")
  if(!dir.exists(figure_aggregate)) {
    if(length(args)) stop("The specified Stata results lack their aggregate figure inputs: ",figure_aggregate)
    figure_aggregate <- file.path(repo,"data/aggregate")
  }
  if(anyDuplicated(ESTIMATES$id)) stop("Duplicate contrast IDs in Stata results")
  source(file.path(repo,"scripts/R/figures.R"),local=TRUE,encoding="UTF-8")
  writeLines(capture.output(sessionInfo()),file.path(public_out,"figure_sessionInfo.txt"))
  message("Figures written to ",normalizePath(file.path(public_out,"figures"),winslash="/"))
})
