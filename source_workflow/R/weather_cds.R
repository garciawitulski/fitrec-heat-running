# CDS client in native R. ecmwfr >=2 uses httr and the current CDS process API;
# it does not call another interpreter. Configure the personal token once with
# ecmwfr::wf_set_key(key = ...). Never write tokens into this repository.
# https://bluegreen-labs.github.io/ecmwfr/reference/wf_request.html

weather_ensure_requests <- function(entries,cache_dir,download=FALSE,extra=FALSE,allowed_missing=character()) {
  family<-if(extra)"revision4_weather_extra" else "stage1c_full"
  missing<-0L
  for(i in seq_along(entries)) {
    e<-entries[[i]]
    folder<-file.path(cache_dir,family,e$source,"originals",e$request_sha256)
    receipt_path<-file.path(folder,"receipt.json")
    if(file.exists(receipt_path)) {
      if(e$request_sha256%in%allowed_missing)stop("The study's unavailable weather response is present; the release differs")
      weather_verify_receipt(weather_json(receipt_path),cache_dir,e)
      if(i%%1000L==0L)message("Weather requests verified: ",i,"/",length(entries))
      next
    }
    if(e$request_sha256%in%allowed_missing){missing<-missing+1L;next}
    if(!download)stop("Required weather response missing. Supply the study weather cache or enable downloads.")
    if(!requireNamespace("ecmwfr",quietly=TRUE)||utils::packageVersion("ecmwfr")<"2.0.0")stop("Install native R package ecmwfr >= 2.0.0")
    if(dir.exists(folder))stop("An unreceipted weather directory already exists; retain it for inspection")
    dir.create(dirname(folder),recursive=TRUE,showWarnings=FALSE)
    scratch<-tempfile("cds_",tmpdir=dirname(folder));dir.create(scratch)
    request<-e$request
    request$variable<-unlist(request$variable,use.names=FALSE)
    request$date<-unlist(request$date,use.names=FALSE)
    request$dataset_short_name<-"reanalysis-era5-land-timeseries"
    request$target<-"response.zip"
    # ecmwfr submits, polls and transfers with native HTTP. Errors are deliberately
    # not augmented with coordinates or personal token values.
    result<-tryCatch(ecmwfr::wf_request(request=request,path=scratch,transfer=TRUE,time_out=86400,retry=30,verbose=FALSE),
                     error=function(e)stop("CDS acquisition failed; verify account access and dataset terms",call.=FALSE))
    payload<-file.path(scratch,"response.zip")
    if(!file.exists(payload)||file.info(payload)$size>256*1024^2)stop("Missing or oversized CDS response")
    magic<-readBin(payload,"raw",n=4L)
    if(identical(magic[1:2],charToRaw("PK"))) {
      members<-utils::unzip(payload,list=TRUE)$Name
      member_paths<-gsub("\\","/",members,fixed=TRUE)
      if(any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$))",member_paths)))stop("Unsafe CDS archive path")
      utils::unzip(payload,exdir=scratch)
      ncfiles<-list.files(scratch,pattern="\\.(nc|nc4)$",recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
    } else {
      ncfiles<-file.path(scratch,"00.nc")
      if(!file.copy(payload,ncfiles))stop("Cannot stage NetCDF response")
    }
    if(!length(ncfiles))stop("CDS archive contains no NetCDF data")
    staged<-file.path(scratch,"verified");dir.create(staged)
    targets<-file.path(staged,sprintf("%02d.nc",seq_along(ncfiles)-1L))
    for(j in seq_along(ncfiles))if(!file.copy(ncfiles[j],targets[j],overwrite=FALSE))stop("Cannot save immutable CDS response")
    payload_target<-file.path(staged,"response.zip")
    if(!file.copy(payload,payload_target,overwrite=FALSE))stop("Cannot save CDS original payload")
    relative<-function(path)paste0("data/external/",substring(gsub("\\","/",normalizePath(path,winslash="/"),fixed=TRUE),nchar(normalizePath(cache_dir,winslash="/"))+2L))
    files<-c(targets,payload_target)
    receipt<-c(list(status="COMPLETE",dataset="reanalysis-era5-land-timeseries"),e,
      list(completed_at_utc=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),
           netcdf_files=as.list(vapply(targets,relative,character(1))),
           files=lapply(files,function(p)list(path=relative(p),bytes=unname(file.info(p)$size),sha256=weather_sha(p)))))
    values<-weather_read_request(receipt,cache_dir,extra=extra,verify=TRUE)
    receipt$validation<-list(status="PASS",expected_hours=length(values[[2L]]),implementation="native R")
    final_prefix<-paste0("data/external/",family,"/",e$source,"/originals/",e$request_sha256,"/")
    receipt$netcdf_files<-as.list(paste0(final_prefix,basename(targets)))
    receipt$files<-lapply(receipt$files,function(item){item$path<-paste0(final_prefix,basename(item$path));item})
    jsonlite::write_json(receipt,file.path(staged,"receipt.json"),auto_unbox=TRUE,pretty=TRUE,null="null",digits=16)
    if(!file.rename(staged,folder))stop("Cannot move the verified weather response into its immutable directory")
    scratch_full<-normalizePath(scratch,winslash="/",mustWork=TRUE)
    cache_full<-normalizePath(cache_dir,winslash="/",mustWork=TRUE)
    if(!startsWith(scratch_full,paste0(cache_full,"/"))||!startsWith(basename(scratch_full),"cds_"))stop("Unexpected weather scratch location")
    unlink(scratch_full,recursive=TRUE)
    message("CDS requests downloaded: ",i,"/",length(entries))
  }
  invisible(missing)
}
