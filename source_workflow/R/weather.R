# Native R weather preparation. Coordinates are nominal ERA5-Land grid centres;
# great-circle distances use the IUGG mean radius, not a survey distance.
# The study uses the checksum-pinned ECMWF 0.1-degree invariant land-sea mask.

weather_json <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)
weather_sha <- function(path) digest::digest(file = path, algo = "sha256")
weather_wrap <- function(x) (x + 180) %% 360 - 180
weather_key <- function(lat, lon) sprintf("%.4f,%.4f", round(round(lat / .1) * .1, 4),
                                         round(weather_wrap(round(lon / .1) * .1), 4))
weather_brackets <- function(start, end) seq(floor(start / 3600) * 3600, ceiling(end / 3600) * 3600, 3600)
weather_distance <- function(lat1, lon1, lat2, lon2) {
  a <- sin((lat2-lat1)*pi/360)^2 + cos(lat1*pi/180)*cos(lat2*pi/180)*sin(weather_wrap(lon2-lon1)*pi/360)^2
  2*6371.0088*asin(sqrt(pmin(1,pmax(0,a))))
}
weather_mask <- function(cache_dir, download = FALSE) {
  name <- "lsm_1279l4_0.1x0.1.grb_v4_unpack.nc"
  path <- file.path(cache_dir, "era5_land_mask", name)
  expected <- "9df65151d1608990851e2aa8d0e1e4ca063b5181b0568493c42676d2572b202c"
  if (!file.exists(path)) {
    if (!download) stop("ECMWF invariant mask missing; use download=TRUE or supply the weather cache")
    dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
    tmp <- tempfile(tmpdir=dirname(path))
    utils::download.file(paste0("https://confluence.ecmwf.int/download/attachments/140385202/",name,
      "?version=1&modificationDate=1591983422208&api=v2"),tmp,mode="wb",method="libcurl",quiet=TRUE)
    if (weather_sha(tmp) != expected) stop("Downloaded invariant mask checksum differs")
    if (!file.rename(tmp,path)) stop("Cannot save invariant mask")
  }
  if (weather_sha(path) != expected) stop("Invariant mask checksum differs from the study version")
  nc <- ncdf4::nc_open(path); on.exit(ncdf4::nc_close(nc))
  lat <- nc$dim$latitude$vals; lon <- nc$dim$longitude$vals
  stopifnot(length(lat)==1801L,length(lon)==3600L)
  value <- ncdf4::ncvar_get(nc,"lsm")
  # ncdf4 uses longitude, latitude order in this official file.
  if (!identical(dim(value),c(3600L,1801L))) stop("Unexpected mask axis order")
  list(lat=round(lat*10),lon=round(weather_wrap(lon)*10),value=value,sha256=expected)
}
weather_mask_at <- function(mask,lat,lon) {
  ilat <- round(lat*10); ilon <- round(weather_wrap(lon)*10)
  if (any(abs(lat-ilat/10)>1e-4) || any(abs(weather_wrap(lon-ilon/10))>1e-4)) stop("Mask lookup is off the nominal grid")
  mask$value[cbind(match(ilon,mask$lon),match(ilat,mask$lat))]
}
weather_neighbours <- function(lat,lon,mask) {
  out <- data.table::CJ(di=-1L:1L,dj=-1L:1L)[di!=0L|dj!=0L]
  out[, latitude:=(round(lat*10)+di)/10]
  out[, longitude:=weather_wrap((round(lon*10)+dj)/10)]
  out <- out[abs(latitude)<=90]
  out[, lsm:=weather_mask_at(mask,latitude,longitude)]
  out <- out[is.finite(lsm)&lsm>.5]
  out[, cell_key:=weather_key(latitude,longitude)]
  out[]
}
weather_candidates <- function(sessions, strict=TRUE) {
  f <- data.table::copy(data.table::as.data.table(sessions))
  need <- c("session_hash","user_hash","geo_mean_y","geo_mean_x","canonical_start_utc","canonical_end_utc","clock_eligible","event_main_keep")
  stopifnot(all(need %in% names(f)))
  lo <- as.numeric(as.POSIXct("1990-01-01",tz="UTC")); hi <- as.numeric(as.POSIXct("2027-01-01",tz="UTC"))
  f <- f[clock_eligible & event_main_keep & is.finite(geo_mean_y)&is.finite(geo_mean_x)&abs(geo_mean_y)<=90&abs(geo_mean_x)<=180 &
    is.finite(canonical_start_utc)&is.finite(canonical_end_utc)&canonical_start_utc>=lo&canonical_start_utc<hi&
    canonical_end_utc<=min(hi,as.numeric(Sys.time()))&canonical_end_utc>canonical_start_utc&canonical_end_utc-canonical_start_utc<=86400]
  f[, rounded_latitude:=floor(geo_mean_y*10+.5)/10]
  f[, rounded_longitude:=((floor(geo_mean_x*10+.5)+1800)%%3600-1800)/10]
  f[, cell_key:=sprintf("%d:%d",as.integer(round(rounded_latitude*10)),as.integer(round(rounded_longitude*10)))]
  f[,all_eligible_HR_history:=TRUE]
  if("screen_eligible"%in%names(f))f[,outcome_eligible_B:=screen_eligible]
  if(all(c("reference_segments","screen_eligible")%in%names(f)))f[,reference_segment_contributors_B:=reference_segments>0 & screen_eligible]
  if(strict) stopifnot(nrow(f)==115036L,data.table::uniqueN(f$user_hash)==862L,data.table::uniqueN(f$cell_key)==5723L)
  keep<-intersect(c("session_hash","user_hash","geo_mean_y","geo_mean_x","canonical_start_utc","canonical_end_utc",
    "rounded_latitude","rounded_longitude","cell_key","all_eligible_HR_history","outcome_eligible_B","reference_segment_contributors_B"),names(f))
  f[,..keep]
}

# Request identities retain the original sorted-key JSON representation. This
# permits checksum verification and reuse of the immutable source receipts.
weather_request <- function(key,start,end,extra=FALSE) {
  ll <- as.numeric(strsplit(key,",",fixed=TRUE)[[1L]])
  vars <- if(extra) c("total_precipitation","surface_solar_radiation_downwards","surface_thermal_radiation_downwards",
                      "10m_u_component_of_wind","10m_v_component_of_wind","surface_pressure") else c("2m_temperature","2m_dewpoint_temperature")
  list(variable=as.list(vars),date=list(paste(start,end,sep="/")),location=list(longitude=ll[2],latitude=ll[1]),data_format="netcdf")
}
weather_request_digest <- function(request) {
  fmt <- function(x) { y<-format(x,scientific=FALSE,trim=TRUE,digits=15);if(!grepl(".",y,fixed=TRUE)) y<-paste0(y,".0");y }
  quoted <- function(x) as.character(jsonlite::toJSON(x,auto_unbox=TRUE))
  txt <- paste0('{"dataset": "reanalysis-era5-land-timeseries", "request": {"data_format": "netcdf", "date": [',quoted(request$date[[1]]),
    '], "location": {"latitude": ',fmt(request$location$latitude),', "longitude": ',fmt(request$location$longitude),
    '}, "variable": [',paste(vapply(request$variable,quoted,character(1)),collapse=", "),']}}')
  digest::digest(txt,algo="sha256",serialize=FALSE)
}
weather_plan <- function(required,source="era5_land",extra=FALSE) {
  out<-list()
  for(key in sort(names(required),method="radix")) {
    days<-sort(unique(as.integer(required[[key]])))
    if(!length(days)) next
    groups<-cumsum(c(TRUE,diff(days)>365))
    for(g in unique(groups)) {
      at<-days[groups==g]; start<-as.character(as.Date(min(at),origin="1970-01-01")); end<-as.character(as.Date(max(at),origin="1970-01-01"))
      request<-weather_request(key,start,end,extra)
      out[[length(out)+1L]]<-list(source=source,cell_key=key,start_date=start,end_date=end,request=request,request_sha256=weather_request_digest(request))
    }
  }
  if(anyDuplicated(vapply(out,`[[`,character(1),"request_sha256"))) stop("Duplicate request identities")
  out
}
weather_save_plan <- function(entries,cache_dir,source,phase,download=FALSE,extra=FALSE) {
  family<-if(extra)"revision4_weather_extra" else "stage1c_full"
  path<-file.path(cache_dir,family,source,paste0("plan_",phase,".json"))
  if(!file.exists(path)&&download) {
    dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
    temporary<-tempfile("plan_",tmpdir=dirname(path))
    jsonlite::write_json(list(requests=entries),temporary,auto_unbox=TRUE,pretty=TRUE,digits=16)
    if(!file.rename(temporary,path))stop("Cannot save weather acquisition plan")
  }
  invisible(path)
}
weather_required_initial <- function(f,mask) {
  needed<-list()
  groups<-split(seq_len(nrow(f)),f$cell_key)
  for(g in groups) {
    row<-f[g[1L]]
    dates<-unique(unlist(lapply(g,function(i) floor(weather_brackets(f$canonical_start_utc[i],f$canonical_end_utc[i])/86400))))
    if(is.finite(row$central_lsm)&&row$central_lsm>.5) keys<-weather_key(row$rounded_latitude,row$rounded_longitude) else
      keys<-weather_neighbours(row$rounded_latitude,row$rounded_longitude,mask)$cell_key
    for(key in keys) needed[[key]]<-union(needed[[key]],dates)
  }
  needed
}
weather_local_path <- function(relative,cache_dir) {
  if (!startsWith(relative,"data/external/") || grepl("(^|/)\\.\\.(/|$)",relative)) stop("Weather receipt path outside cache")
  file.path(cache_dir,substring(relative,nchar("data/external/")+1L))
}
weather_receipts <- function(cache_dir,source="era5_land") {
  folder<-file.path(cache_dir,"stage1c_full",source,"originals")
  files<-sort(list.files(folder,pattern="^receipt.json$",recursive=TRUE,full.names=TRUE),method="radix")
  lapply(files,weather_json)
}
weather_verify_receipt <- function(receipt,cache_dir,entry=NULL) {
  if(!identical(receipt$status,"COMPLETE") || weather_request_digest(receipt$request)!=receipt$request_sha256) stop("Invalid weather receipt identity")
  if(!identical(receipt$request$date[[1]],paste(receipt$start_date,receipt$end_date,sep="/")))stop("Receipt dates differ from request")
  if(!identical(weather_key(receipt$request$location$latitude,receipt$request$location$longitude),receipt$cell_key))stop("Receipt grid key differs from request")
  if(!is.null(entry)&&!all(vapply(c("request_sha256","cell_key","start_date","end_date"),function(n)identical(receipt[[n]],entry[[n]]),logical(1)))) stop("Receipt differs from request plan")
  for(item in receipt$files) {
    path<-weather_local_path(item$path,cache_dir)
    if(!file.exists(path)||file.info(path)$size!=item$bytes||weather_sha(path)!=item$sha256) stop("Weather payload differs from immutable receipt")
  }
  invisible(TRUE)
}
weather_nc_time <- function(nc) {
  name<-intersect(c("valid_time","time"),c(names(nc$dim),names(nc$var)))[1L]
  if(is.na(name)) stop("Missing weather time axis")
  raw<-ncdf4::ncvar_get(nc,name); units<-ncdf4::ncatt_get(nc,name,"units")$value
  match<-regexec("^(seconds|hours|days) since (.*)$",units); parts<-regmatches(units,match)[[1L]]
  if(length(parts)!=3L) stop("Unsupported weather time units")
  origin<-as.numeric(as.POSIXct(sub(" UTC$","",parts[3L]),tz="UTC"))
  origin+as.numeric(raw)*switch(parts[2L],seconds=1,hours=3600,days=86400)
}
weather_read_request <- function(receipt,cache_dir,extra=FALSE,verify=TRUE) {
  if(verify) weather_verify_receipt(receipt,cache_dir)
  first<-as.numeric(as.Date(receipt$start_date))*86400
  count<-24L*(as.numeric(as.Date(receipt$end_date)-as.Date(receipt$start_date))+1L)
  expected<-first+3600*(seq_len(count)-1L)
  vars<-if(extra)c(tp="total_precipitation",ssrd="surface_solar_radiation_downwards",u10="10m_u_component_of_wind",v10="10m_v_component_of_wind") else c(t="2m_temperature",d="2m_dewpoint_temperature")
  short<-if(extra)names(vars) else c("t2m","d2m")
  ll<-as.numeric(strsplit(receipt$cell_key,",",fixed=TRUE)[[1L]])
  out<-list(first=first)
  for(relative in receipt$netcdf_files) {
    nc<-ncdf4::nc_open(weather_local_path(relative,cache_dir))
    tryCatch({
      if(!identical(as.numeric(weather_nc_time(nc)),as.numeric(expected))) stop("Weather UTC hourly axis differs from request")
      lat<-as.numeric(ncdf4::ncvar_get(nc,"latitude"));lon<-as.numeric(ncdf4::ncvar_get(nc,"longitude"))
      if(length(lat)!=1L||length(lon)!=1L||abs(lat-ll[1])>1e-3||abs(weather_wrap(lon-ll[2]))>1e-3) stop("Weather cell differs from request")
      for(j in seq_along(vars)) {
        name<-intersect(c(short[j],vars[j]),names(nc$var))[1L]
        if(is.na(name)) next
        dest<-names(vars)[j]
        if(!is.null(out[[dest]])) stop("Duplicate weather variable")
        unit<-gsub(" ","",ncdf4::ncatt_get(nc,name,"units")$value,fixed=TRUE)
        allowed<-if(!extra)c("K","kelvin","Kelvin") else switch(dest,tp="m",ssrd=c("Jm**-2","Jm-2","J/m2","J/m^2","Jm^-2"),c("ms**-1","ms-1","m/s","ms^-1"))
        if(!unit%in%allowed) stop("Unexpected weather units")
        x<-as.numeric(ncdf4::ncvar_get(nc,name))
        if(length(x)!=count||any(is.infinite(x))) stop("Invalid weather array")
        # Preserve the source reader's float32 Kelvin / extra-weather storage
        # contract even if a future provider response uses a wider encoding.
        # R then promotes those exact binary values for all derived arithmetic.
        x<-readBin(writeBin(x,raw(),size=4L),"numeric",n=length(x),size=4L)
        if(any(is.infinite(x)))stop("Weather float32 conversion produced infinity")
        if(!extra&&any(x[is.finite(x)]<180|x[is.finite(x)]>340)) stop("Implausible temperature")
        if(extra) {
          range<-switch(dest,tp=c(-1e-6,.3),ssrd=c(-1000,5.5e6),u10=c(-80,80),v10=c(-80,80))
          if(any(x[is.finite(x)]<range[1]|x[is.finite(x)]>range[2]))stop("Implausible extra-weather value")
        }
        out[[dest]]<-x
      }
    },finally=ncdf4::nc_close(nc))
  }
  if(!all(names(vars)%in%names(out))) stop("Missing weather variable")
  if(!extra&&any(out$d>out$t+.1,na.rm=TRUE)) stop("Dewpoint exceeds air temperature")
  out
}
weather_cache_signature <- function(receipts,extra=FALSE) {
  code<-list(reader=deparse(body(weather_read_request)),time_axis=deparse(body(weather_nc_time)))
  if(extra)code$assembler<-deparse(body(weather_assemble_extra))
  digest::digest(list(format="native-weather-v1",code=code,
    receipts=lapply(receipts,function(r)if(is.null(r))NULL else list(r$request_sha256,lapply(r$files,`[[`,"sha256")))),algo="sha256")
}
weather_cache_read <- function(path,signature) {
  if(is.null(path)||!file.exists(path)||!file.exists(paste0(path,".json")))return(NULL)
  receipt<-weather_json(paste0(path,".json"))
  if(!identical(receipt$signature,signature)||!identical(receipt$sha256,weather_sha(path)))return(NULL)
  cached<-readRDS(path)
  if(!identical(cached$signature,signature))return(NULL)
  cached$index
}
weather_cache_write <- function(path,signature,index) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  saveRDS(list(signature=signature,index=index),path,compress=FALSE)
  jsonlite::write_json(list(signature=signature,sha256=weather_sha(path),format="native-weather-v1"),
    paste0(path,".json"),auto_unbox=TRUE,pretty=TRUE)
  invisible(path)
}
weather_temperature_index <- function(cache_dir,source="era5_land",work_dir=NULL) {
  receipts<-weather_receipts(cache_dir,source)
  signature<-weather_cache_signature(receipts)
  cache<-if(!is.null(work_dir))file.path(work_dir,"weather",paste0(source,".rds")) else NULL
  # Validate the original payloads even when an R-native decoding cache exists.
  for(r in receipts) weather_verify_receipt(r,cache_dir)
  cached<-weather_cache_read(cache,signature)
  if(!is.null(cached))return(cached)
  index<-list()
  for(i in seq_along(receipts)) {
    r<-receipts[[i]]; key<-r$cell_key
    index[[key]][[length(index[[key]])+1L]]<-weather_read_request(r,cache_dir,verify=FALSE)
    if(i%%500L==0L) message("Weather requests decoded: ",i,"/",length(receipts))
  }
  if(!is.null(cache))weather_cache_write(cache,signature,index)
  index
}
weather_hours <- function(index,key,hours,require_coverage=FALSE) {
  out<-list(t=rep(NA_real_,length(hours)),d=rep(NA_real_,length(hours)),covered=rep(FALSE,length(hours)))
  if(length(key)!=1L||is.na(key)) return(if(require_coverage)NULL else out)
  for(block in index[[key]]) {
    delta<-hours-block$first; pos<-delta/3600+1
    inside<-delta>=0&pos<=length(block$t)&delta%%3600==0
    out$t[inside]<-block$t[pos[inside]];out$d[inside]<-block$d[pos[inside]];out$covered[inside]<-TRUE
  }
  if(require_coverage&&!all(out$covered))NULL else out
}
weather_assign <- function(candidates,mask,index) {
  f<-data.table::copy(candidates)
  f[, central_distance_km:=weather_distance(geo_mean_y,geo_mean_x,rounded_latitude,rounded_longitude)]
  neighbours<-lapply(split(seq_len(nrow(f)),f$cell_key),function(g)weather_neighbours(f$rounded_latitude[g[1]],f$rounded_longitude[g[1]],mask))
  group_index<-match(f$cell_key,names(neighbours))
  needed<-list();n<-nrow(f)
  statuses<-chosen_cells<-rep(NA_character_,n);distances<-lsms<-rep(NA_real_,n)
  valid<-function(v)!is.null(v)&&all(is.finite(v$t)&is.finite(v$d))
  for(i in seq_len(nrow(f))) {
    hrs<-weather_brackets(f$canonical_start_utc[i],f$canonical_end_utc[i]);centre<-weather_key(f$rounded_latitude[i],f$rounded_longitude[i])
    status<-NULL;chosen<-NA_character_;distance<-lsm<-NA_real_;unknown<-character()
    if(is.finite(f$central_lsm[i])&&f$central_lsm[i]>.5) {
      v<-weather_hours(index,centre,hrs,TRUE)
      if(is.null(v)) {status<-"CENTRE_NOT_DOWNLOADED";unknown<-centre} else if(valid(v)) {
        status<-"RETAINED_CENTRAL";chosen<-centre;distance<-f$central_distance_km[i];lsm<-f$central_lsm[i]
      } else if(!all(!is.finite(v$t)&!is.finite(v$d))) status<-"PARTIAL_CENTRAL_MISSINGNESS_UNRESOLVED"
    }
    if(is.null(status)) {
      nearby<-neighbours[[group_index[i]]]
      nd<-weather_distance(f$geo_mean_y[i],f$geo_mean_x[i],nearby$latitude,nearby$longitude)
      for(j in order(nd,nearby$latitude,nearby$longitude)) {
        v<-weather_hours(index,nearby$cell_key[j],hrs,TRUE)
        if(is.null(v)) {unknown<-c(unknown,nearby$cell_key[j]);next}
        if(valid(v)) {
          if(length(unknown))status<-"UNRESOLVED_CLOSER_CANDIDATE_NOT_DOWNLOADED" else {
            status<-"REASSIGNED_LAND";chosen<-nearby$cell_key[j];distance<-nd[j];lsm<-nearby$lsm[j]
          }
          break
        }
      }
      if(is.null(status))status<-if(length(unknown))"UNRESOLVED_CANDIDATE_NOT_DOWNLOADED" else "NO_VALID_LAND_IN_SEARCH"
    }
    for(k in unknown)needed[[k]]<-union(needed[[k]],floor(hrs/86400))
    statuses[i]<-status;chosen_cells[i]<-chosen;distances[i]<-distance;lsms[i]<-lsm
    if(i%%25000L==0L)message("Weather sessions assigned: ",i,"/",n)
  }
  # The nearest weather-valid cell is the same for each distance cap. Apply
  # each pre-specified cap after resolving the common candidate ordering.
  for(cap in c(10,20,30)) {
    outside<-is.finite(distances)&distances>cap
    status<-statuses;chosen<-chosen_cells;distance<-distances;lsm<-lsms
    status[outside]<-"DISTANCE_CAP";chosen[outside]<-NA_character_;distance[outside]<-lsm[outside]<-NA_real_
    data.table::set(f,j=paste0("status_",cap,"km"),value=status);data.table::set(f,j=paste0("cell_",cap,"km"),value=chosen)
    data.table::set(f,j=paste0("distance_km_",cap,"km"),value=distance);data.table::set(f,j=paste0("assigned_lsm_",cap,"km"),value=lsm)
  }
  list(assignments=f,needed=needed)
}
weather_exposures <- function(f,index) {
  f<-data.table::copy(f)
  temp<-dew<-rep(NA_real_,nrow(f));keys<-f$cell_30km
  for(i in which(!is.na(keys))) {
    v<-weather_hours(index,keys[i],weather_brackets(f$canonical_start_utc[i],f$canonical_end_utc[i]),TRUE)
    if(!is.null(v)&&all(is.finite(v$t)&is.finite(v$d))) {temp[i]<-mean(v$t)-273.15;dew[i]<-mean(v$d)-273.15}
  }
  for(cap in c(10,20,30)) {
    keep<-!is.na(f[[paste0("cell_",cap,"km")]])
    data.table::set(f,j=paste0("temp_c_",cap,"km"),value=ifelse(keep,temp,NA_real_));data.table::set(f,j=paste0("dew_c_",cap,"km"),value=ifelse(keep,dew,NA_real_))
  }
  f[,era5_temp_c:=NA_real_]
  f[]
}

# Local calendar days retain IANA daylight-saving rules. Missing midnights roll
# to the first valid instant; ambiguous midnights remain missing.
weather_midnight <- function(dates,zone) {
  as.numeric(clock::date_time_parse(paste(as.character(dates),"00:00:00"),zone=zone,
    format="%Y-%m-%d %H:%M:%S",nonexistent="roll-forward",ambiguous="NA"))
}
local_day_bounds <- function(utc_seconds,zone) {
  time<-as.POSIXct(utc_seconds,origin="1970-01-01",tz=zone)
  dates<-as.Date(format(time,"%Y-%m-%d",tz=zone))
  data.table::data.table(local_date=dates,day_start_utc=weather_midnight(dates,zone),day_end_utc=weather_midnight(dates+1,zone),
    start_minutes_local=as.numeric(format(time,"%H",tz=zone))*60+as.numeric(format(time,"%M",tz=zone)),
    dow=(as.integer(format(time,"%w",tz=zone))+6L)%%7L)
}
day_hours <- function(start,end) {
  if(!is.finite(start)||!is.finite(end)||end<=start)return(numeric())
  first<-ceiling(start/3600)*3600;last<-ceiling(end/3600)*3600-3600
  if(last<first)numeric() else seq(first,last,3600)
}
hourly <- function(index,key,hours) { x<-weather_hours(index,key,hours);list(t=x$t-273.15,d=x$d-273.15) }
day_metrics <- function(index,key,start,end,session_temp=NA_real_) {
  out<-setNames(as.list(rep(NA_real_,8L)),c("day_hours","day_max_c","day_mean_c","day_min_c","day_max_dew_c","day_mean_dew_c","session_day_percentile","heat_avoided_c"))
  if(length(key)!=1L||is.na(key)||!is.finite(start)||!is.finite(end)||end<=start)return(out)
  hours<-day_hours(start,end);v<-hourly(index,key,hours);out$day_hours<-length(hours)
  if(length(hours)<23L||!all(is.finite(v$t)&is.finite(v$d)))return(out)
  out$day_max_c<-max(v$t);out$day_mean_c<-mean(v$t);out$day_min_c<-min(v$t);out$day_max_dew_c<-max(v$d);out$day_mean_dew_c<-mean(v$d)
  if(is.finite(session_temp)) {out$session_day_percentile<-(sum(v$t<session_temp-.001)+.5*sum(abs(v$t-session_temp)<=.001))/length(hours);out$heat_avoided_c<-session_temp-max(v$t)}
  out
}

weather_prepare <- function(sessions,cache_dir,work_dir,download=FALSE,strict=TRUE) {
  previous_threads<-data.table::setDTthreads(1L)
  on.exit(data.table::setDTthreads(previous_threads),add=TRUE)
  mask<-weather_mask(cache_dir,download);f<-weather_candidates(sessions,strict)
  f[,central_lsm:=weather_mask_at(mask,rounded_latitude,rounded_longitude)]
  message("Weather history sessions: ",nrow(f),"; constructing first-phase requests")
  plans<-list(weather_plan(weather_required_initial(f,mask)))
  message("First-phase weather requests: ",length(plans[[1]]))
  weather_save_plan(plans[[1]],cache_dir,"era5_land","phase1",download)
  weather_ensure_requests(plans[[1]],cache_dir,download=download)
  for(phase in 1:6) {
    index<-weather_temperature_index(cache_dir,"era5_land",work_dir)
    message("Assigning weather cells; phase ",phase)
    assigned<-weather_assign(f,mask,index)
    if(!length(assigned$needed))break
    if(phase==6L)stop("Weather requests unresolved after six acquisition phases")
    plans[[length(plans)+1L]]<-weather_plan(assigned$needed)
    weather_save_plan(plans[[length(plans)]],cache_dir,"era5_land",paste0("phase",phase+1L),download)
    weather_ensure_requests(plans[[length(plans)]],cache_dir,download=download)
  }
  exposures<-weather_exposures(assigned$assignments,index)
  if(strict)stopifnot(sum(is.finite(exposures$temp_c_10km))==113067L)
  out<-list(assignments=assigned$assignments,exposures=exposures,land_index=index,plans=plans)
  dir.create(file.path(work_dir,"weather"),recursive=TRUE,showWarnings=FALSE)
  saveRDS(out[c("assignments","exposures","plans")],file.path(work_dir,"weather","assignments.rds"),compress=FALSE)
  dir.create(file.path(work_dir,"data","interim","private"),recursive=TRUE,showWarnings=FALSE)
  arrow::write_parquet(out$assignments,file.path(work_dir,"data","interim","private","stage1c_full_assignments.parquet"))
  arrow::write_parquet(out$exposures,file.path(work_dir,"data","interim","private","stage1c_full_exposures.parquet"))
  out
}
weather_edge <- function(behaviour_sessions,index,cache_dir,work_dir,download=FALSE) {
  f<-data.table::as.data.table(behaviour_sessions)[!is.finite(day_max_c)];needed<-list()
  for(i in seq_len(nrow(f))) {
    key<-f$cell_10km[i];if(is.na(key))next
    hours<-day_hours(f$day_start_utc[i],f$day_end_utc[i]);covered<-weather_hours(index,key,hours)$covered
    if(any(!covered))needed[[key]]<-union(needed[[key]],floor(hours[!covered]/86400))
  }
  entries<-weather_plan(needed,"era5_land_edge")
  weather_save_plan(entries,cache_dir,"era5_land_edge","edge1",download)
  weather_ensure_requests(entries,cache_dir,download=download)
  weather_temperature_index(cache_dir,"era5_land_edge",work_dir)
}
