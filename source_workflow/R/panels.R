# Native R construction of the six individual-data inputs used by Stata.
# Source records and all intermediate files remain in the local workspace.
panel_read <- function(path) data.table::as.data.table(arrow::read_parquet(path))
panel_write <- function(x, path) {
  dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
  arrow::write_parquet(as.data.frame(x), path)
}
panel_join <- function(x, y, by) {
  stopifnot(!anyDuplicated(y[, ..by]))
  extra <- setdiff(names(y), by)
  if(!length(extra)) return(x)
  collisions <- intersect(extra, names(x))
  if(length(collisions)) stop("Duplicate joined columns: ", paste(collisions,collapse=", "))
  x[y, on=by, (extra) := mget(paste0("i.",extra))]
  x
}
panel_mode <- function(x) sort(names(which(table(x)==max(table(x)))))[1L]
panel_local_dates <- function(seconds, zones) {
  ans <- rep(NA_character_,length(seconds))
  for(z in unique(zones[!is.na(zones)])) {
    ii <- which(zones==z & is.finite(seconds))
    ans[ii] <- format(as.POSIXct(seconds[ii],origin="1970-01-01",tz="UTC"),tz=z,format="%Y-%m-%d")
  }
  ans
}
panel_noon_offsets <- function(zones, days) {
  out <- rep(NA_real_,length(days))
  for(z in unique(zones)) {
    ii <- which(zones==z)
    wall <- paste(days[ii],"12:00:00")
    out[ii] <- (as.numeric(as.POSIXct(wall,tz="UTC")) - as.numeric(as.POSIXct(wall,tz=z)))/60
  }
  out
}
panel_solar <- function(lat, lon, zones, days) {
  day <- as.Date(days); yr <- as.integer(format(day,"%Y"))
  ndays <- as.numeric(as.Date(paste0(yr+1L,"-01-01"))-as.Date(paste0(yr,"-01-01")))
  g <- 2*pi/ndays*(as.integer(format(day,"%j"))-1)
  eqt <- 229.18*(0.000075+0.001868*cos(g)-0.032077*sin(g)-0.014615*cos(2*g)-0.040849*sin(2*g))
  dec <- 0.006918-0.399912*cos(g)+0.070257*sin(g)-0.006758*cos(2*g)+0.000907*sin(2*g)-0.002697*cos(3*g)+0.00148*sin(3*g)
  phi <- lat*pi/180
  cv <- cos(90.833*pi/180)/(cos(phi)*cos(dec))-tan(phi)*tan(dec)
  cv[abs(cv)>1] <- NA_real_
  ha <- acos(cv)*180/pi
  offset <- panel_noon_offsets(zones,days)
  data.table::data.table(sunrise_h=(720-4*(lon+ha)-eqt+offset)/60,
                        sunset_h=(720-4*(lon-ha)-eqt+offset)/60)
}
panel_temporal <- function(seconds, lat, days=NULL) {
  st <- as.POSIXct(seconds,origin="1970-01-01",tz="UTC")
  yr <- as.integer(format(st,"%Y",tz="UTC"))
  stopifnot(all(yr %in% 2006:2016), all(is.finite(lat)))
  first <- as.numeric(as.POSIXct(paste0(yr,"-01-01"),tz="UTC"))
  last <- as.numeric(as.POSIXct(paste0(yr+1L,"-01-01"),tz="UTC"))
  phase <- ((seconds-first)/(last-first)+0.5*(lat<0))%%1
  out <- data.table::data.table(year=yr)
  if(!is.null(days)) out[,dow:=as.integer(format(as.Date(days),"%u"))-1L]
  for(k in 1:2) {
    out[,(paste0("season_sin",k)):=sin(2*pi*k*phase)]
    out[,(paste0("season_cos",k)):=cos(2*pi*k*phase)]
  }
  out
}
panel_modal <- function(sessions) {
  cnt <- sessions[,.(n=.N),by=.(user_hash,cell_10km)]
  data.table::setorderv(cnt,c("user_hash","n","cell_10km"),c(1,-1,1))
  modal <- cnt[!duplicated(user_hash),.(user_hash,cell_10km)]
  here <- sessions[modal,on=.(user_hash,cell_10km),nomatch=0]
  zones <- here[,.(zone=panel_mode(gps_iana_zone),south=mean(geo_mean_y)<0,
                  first=min(local_date),last=max(local_date)),by=.(user_hash,cell_10km)]
  modal <- merge(modal,zones,by=c("user_hash","cell_10km"),sort=FALSE)
  share <- sessions[,.(user_hash,cell_10km)][modal,on="user_hash",.(user_hash,at=cell_10km==i.cell_10km)]
  local <- share[,.(usual_runner=as.integer(mean(at)>=0.8)),by=user_hash]
  merge(modal,local,by="user_hash",sort=FALSE)
}
panel_sports <- list(any_sport=NULL,outdoor_running="run",treadmill_running="treadmill running",
  outdoor_cycling=c("bike","bike (transport)","mountain bike"),indoor_cycling="indoor cycling",
  walking_hiking=c("walk","hiking","fitness walking"),
  indoor_training=c("weight training","core stability training","circuit training","elliptical","aerobics","yoga","pilates","gymnastics","stair climing"),
  swimming="swimming",indoor_all=c("treadmill running","indoor cycling","weight training","core stability training","circuit training","elliptical","aerobics","yoga","pilates","gymnastics","stair climing"),
  cycling_recreation=c("bike","mountain bike"),cycling_transport="bike (transport)")

build_behaviour <- function(workspace,weather) {
  library(data.table)
  wanted <- c("session_hash","user_hash","geo_mean_y","geo_mean_x","canonical_start_utc","canonical_end_utc",
              "clock_eligible","event_main_keep","temp_c_10km","dew_c_10km","cell_10km")
  selected <- intersect(wanted,names(weather$exposures))
  f <- copy(weather$exposures[,..selected])
  source_columns <- list(stage1b_sessions=c("session_hash","user_hash","geo_mean_y","geo_mean_x","clock_eligible","event_main_keep",
    "canonical_start_utc","canonical_end_utc","duration_minutes","gps_distance_km"),
    stage1b_clock_sessions=c("session_hash","gps_iana_zone"),
    hr_session_audit=c("session_hash","is_running","gender","gps_speed_median_m_s","hr_mean","hr_min","hr_max"))
  for(name in c("stage1b_sessions","stage1b_clock_sessions","hr_session_audit")) {
    cols <- source_columns[[name]]
    extra <- panel_read(file.path(workspace,"data/interim",paste0(name,".parquet")))[,..cols]
    keep <- c("session_hash",setdiff(names(extra),names(f)))
    if(length(keep)>1L) f <- panel_join(f,extra[,..keep],"session_hash")
  }
  f <- f[clock_eligible & event_main_keep & is_running & !is.na(temp_c_10km) & !is.na(gps_iana_zone) &
           duration_minutes>0 & !is.na(hr_min) & !is.na(gps_speed_median_m_s) & gps_distance_km>0]
  stopifnot(nrow(f)==112797L,uniqueN(f$user_hash)==859L)
  f[,`:=`(local_date=as.Date(NA),day_start_utc=NA_real_,day_end_utc=NA_real_,start_minutes_local=NA_real_,local_weekday=NA_integer_)]
  for(z in unique(f$gps_iana_zone)) {
    ii <- which(f$gps_iana_zone==z); b <- local_day_bounds(f$canonical_start_utc[ii],z)
    for(k in c("local_date","day_start_utc","day_end_utc","start_minutes_local")) set(f,ii,k,b[[k]])
    set(f,ii,"local_weekday",b$dow)
  }
  f[,`:=`(weekend=local_weekday>=5L,start_before_09=start_minutes_local<540,start_after_19=start_minutes_local>=1140,
    year_month_local=format(local_date,"%Y-%m"),log_duration=log(duration_minutes),log_distance=log(gps_distance_km))]
  metrics <- rbindlist(lapply(seq_len(nrow(f)),function(i) day_metrics(weather$land_index,f$cell_10km[i],f$day_start_utc[i],f$day_end_utc[i],f$temp_c_10km[i])))
  f <- cbind(f,metrics)
  stopifnot(sum(!is.na(f$day_max_c))==106600L)
  path <- file.path(workspace,"analyses/heat_behaviour_20261001/private")
  panel_write(f,file.path(path,"sessions.parquet"))
  modal <- panel_modal(f); parts <- vector("list",nrow(modal))
  for(i in seq_len(nrow(modal))) {
    m <- modal[i]
    first <- as.Date(m$first); last <- as.Date(m$last)
    if(as.numeric(last-first)+1<60) next
    days <- seq(first,last,by="day"); ss <- weather_midnight(days,m$zone); ee <- weather_midnight(days+1,m$zone)
    metrics <- rbindlist(lapply(seq_along(days),function(j) day_metrics(weather$land_index,m$cell_10km,ss[j],ee[j])))
    dates_here <- f[user_hash==m$user_hash,local_date]
    parts[[i]] <- data.table(user_hash=m$user_hash,local_date=days,year_month_local=format(days,"%Y-%m"),
      local_weekday=as.integer(format(days,"%u"))-1L,weekend=as.integer(format(days,"%u"))>=6L,south=m$south,
      noon_utc=ss+12*3600,run=days%in%dates_here,day_max_c=metrics$day_max_c,day_mean_c=metrics$day_mean_c,day_max_dew_c=metrics$day_max_dew_c)
    if(i%%100L==0L) message("Runner-day calendars: ",i,"/",nrow(modal))
  }
  days <- rbindlist(parts)
  stopifnot(nrow(days)==526243L,sum(!is.na(days$day_max_c))==503410L)
  panel_write(days,file.path(path,"runner_days.parquet"))
  list(sessions=f,runner_days=days)
}

build_daily_history <- function(sessions,index) {
  library(data.table)
  modal <- panel_modal(sessions)
  main <- copy(sessions[!is.na(day_max_c)])
  zone <- setNames(modal$zone,modal$user_hash)
  main[,anchor:=as.Date(panel_local_dates(canonical_start_utc,unname(zone[user_hash])))]
  parts <- vector("list",nrow(modal))
  for(i in seq_len(nrow(modal))) {
    m <- modal[i]; a <- main[user_hash==m$user_hash,anchor]
    if(!length(a)) next
    days <- seq(min(a)-14,max(a),by="day")
    ss <- weather_midnight(days,m$zone); ee <- weather_midnight(days+1,m$zone)
    values <- vapply(seq_along(days),function(j) {
      h <- day_hours(ss[j],ee[j]); if(!length(h)) return(NA_real_)
      stopifnot(length(h)%in%c(23L,24L,25L))
      tt <- hourly(index,m$cell_10km,h)$t
      if(all(is.finite(tt)))max(tt) else NA_real_
    },numeric(1))
    parts[[i]] <- data.table(user_hash=m$user_hash,history_anchor_date=days,daily_max_c=values)
  }
  out <- rbindlist(parts)
  stopifnot(nrow(out)==575342L)
  out
}

build_panel_exports <- function(workspace, sessions, runner_days, daily_history, main_extra, panel_extra) {
  library(data.table)
  sessions <- copy(as.data.table(sessions)); panel <- copy(as.data.table(runner_days))[!is.na(day_max_c)]
  main <- sessions[!is.na(day_max_c)]
  stopifnot(nrow(sessions)==112797L,uniqueN(sessions$user_hash)==859L,nrow(main)==106600L,uniqueN(main$user_hash)==820L,
            nrow(panel)==503410L,uniqueN(panel$user_hash)==729L)
  modal <- panel_modal(sessions)
  main <- panel_join(main,as.data.table(main_extra),"session_hash")
  panel[,date_key:=as.character(local_date)]
  panel <- panel_join(panel,as.data.table(panel_extra),c("user_hash","date_key"))
  panel[,`:=`(canonical_start_utc=noon_utc,geo_mean_y=ifelse(south,-1,1))]
  codes <- data.table(user_hash=sort(unique(main$user_hash)),runner_id=seq_len(uniqueN(main$user_hash)))
  extra_users <- sort(setdiff(panel$user_hash,codes$user_hash))
  if(length(extra_users)) codes <- rbind(codes,data.table(user_hash=extra_users,runner_id=nrow(codes)+seq_along(extra_users)))
  code <- setNames(codes$runner_id,codes$user_hash)
  modal_key <- setNames(modal$cell_10km,modal$user_hash)
  zone <- setNames(modal$zone,modal$user_hash)
  usual <- setNames(modal$usual_runner,modal$user_hash)
  out_dir <- file.path(workspace,"data/record_level")
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  panel_write(codes,file.path(out_dir,"_runner_codes.parquet"))
  write <- function(x,name) {
    x <- copy(as.data.table(x))
    for(k in names(x)) if(is.logical(x[[k]])) set(x,j=k,value=as.integer(x[[k]]))
    stopifnot(!any(vapply(x, function(z) is.numeric(z)&&any(is.infinite(z)),logical(1))))
    panel_write(x,file.path(out_dir,paste0(name,".parquet")))
    haven::write_dta(as.data.frame(x),file.path(out_dir,paste0(name,".dta")),version=14)
    message(name,": ",nrow(x)," rows, ",ncol(x)," columns")
  }
  # Session order follows the source-event order, retained through every join.
  f <- main[,.(session_id=seq_len(.N),runner_id=unname(code[user_hash]),local_date=as.character(local_date),
    year_month=as.character(year_month_local),cell_10km=as.character(cell_10km),
    at_usual_cell=as.integer(cell_10km==modal_key[user_hash]),start_hour=as.integer(floor(start_minutes_local/60)),weekend=as.integer(weekend))]
  f <- cbind(f,panel_temporal(main$canonical_start_utc,main$geo_mean_y,main$local_date))
  for(k in c("day_max_c","a3_precip_mm","a3_wind_ms","a3_rad_mj","day_max_dew_c","geo_mean_y","start_minutes_local",
             "start_before_09","start_after_19","session_day_percentile","gps_speed_median_m_s","log_duration","log_distance",
             "duration_minutes","gps_distance_km")) f[,(k):=as.numeric(main[[k]])]
  f[,gap_c:=-main$heat_avoided_c]
  setcolorder(f,c(names(f)[!names(f)%in%c("gap_c","duration_minutes","gps_distance_km")],"gap_c","duration_minutes","gps_distance_km"))
  f <- cbind(f,panel_solar(main$geo_mean_y,main$geo_mean_x,main$gps_iana_zone,main$local_date))
  write(f,"sessions")
  write(data.table(session_id=f$session_id,gps_iana_zone=main$gps_iana_zone),"clock_zones")
  # Calendar transitions use the historical offset at local noon, as in the paper.
  days <- as.character(seq(as.Date("2005-10-01"),as.Date("2017-03-31"),by="day"))
  changes <- rbindlist(lapply(sort(unique(main$gps_iana_zone)),function(z) {
    offset <- panel_noon_offsets(rep(z,length(days)),days); delta <- c(NA_real_,diff(offset)); take <- which(abs(delta)==60)
    data.table(gps_iana_zone=z,change=days[take],forward=as.integer(delta[take]>0))
  }))
  stopifnot(nrow(changes)==1616L)
  write(changes,"clock_changes")
  meta <- panel_read(file.path(workspace,"data/interim/stage1b_metadata_history.parquet"))
  meta <- meta[user_hash%in%panel$user_hash]
  meta[,date_key:=panel_local_dates(start_utc,unname(zone[user_hash]))]
  runs <- meta[eligible_recorded_running_history%in%TRUE]
  workouts <- meta[!metadata_signature_redundant & is.finite(start_utc) & start_utc>=946684800 & start_utc<=1514764800]
  key <- paste(panel$user_hash,panel$date_key,sep="|")
  panel[,run_any_recorded:=pmax(as.numeric(run),as.numeric(key%in%paste(runs$user_hash,runs$date_key,sep="|")))]
  for(s in names(panel_sports)) {
    sports <- panel_sports[[s]]
    chosen <- if(is.null(sports)) workouts else workouts[sport%in%sports]
    panel[,(paste0("sport_",s)):=as.numeric(key%in%paste(chosen$user_hash,chosen$date_key,sep="|"))]
  }
  d <- panel[,.(runner_id=unname(code[user_hash]),date_key,year_month=as.character(year_month_local),usual_runner=unname(usual[user_hash]))]
  d <- cbind(d,panel_temporal(panel$canonical_start_utc,panel$geo_mean_y,panel$local_date))
  d[,weekend:=as.integer(panel$weekend)]
  d[,day_max_c:=panel$day_max_c]
  h <- as.data.table(daily_history)[,.(user_hash,date_key=as.character(as.Date(history_anchor_date,tz="UTC")),daily_max_c)]
  stopifnot(!anyDuplicated(h[,.(user_hash,date_key)]))
  hvals <- setNames(h$daily_max_c,paste(h$user_hash,h$date_key,sep="|"))
  for(k in -3:7) {
    nm <- if(k<0) paste0("tmax_lead",-k) else paste0("tmax_lag",k)
    d[,(nm):=unname(hvals[paste(panel$user_hash,as.Date(panel$local_date)-k,sep="|")])]
  }
  stopifnot(max(abs(d$tmax_lag0-d$day_max_c),na.rm=TRUE)<1e-6)
  for(k in c("a3_precip_mm","a3_wind_ms","a3_rad_mj","day_max_dew_c")) d[,(k):=panel[[k]]]
  precip <- setNames(panel$a3_precip_mm,key)
  for(k in -3:7) {
    nm <- if(k<0) paste0("precip_lead",-k) else paste0("precip_lag",k)
    d[,(nm):=unname(precip[paste(panel$user_hash,as.Date(panel$local_date)-k,sep="|")])]
  }
  cell_parts <- tstrsplit(unname(modal_key[panel$user_hash]),",",fixed=TRUE)
  d <- cbind(d,panel_solar(as.numeric(cell_parts[[1]]),as.numeric(cell_parts[[2]]),unname(zone[panel$user_hash]),panel$local_date))
  for(k in c("run","run_any_recorded",paste0("sport_",names(panel_sports)))) d[,(k):=as.numeric(panel[[k]])]
  write(d,"runner_days")
  # ISO weeks contain seven observed days with a complete primary temperature.
  panel[,week:=format(as.Date(local_date),"%G-%V")]
  byday <- sessions[,.(minutes=sum(duration_minutes),km=sum(gps_distance_km)),by=.(user_hash,date_key=as.character(local_date))]
  panel <- panel_join(panel,byday,c("user_hash","date_key"))
  counts <- workouts[,.(any_workouts=.N),by=.(user_hash,date_key)]
  panel <- panel_join(panel,counts,c("user_hash","date_key"))
  for(k in c("minutes","km","any_workouts")) set(panel,which(is.na(panel[[k]])),k,0)
  bin_keys <- c("lt0","0_5","5_10","10_15","15_20","20_25","25_30","30plus")
  bi <- findInterval(panel$day_max_c,c(0,5,10,15,20,25,30))+1L
  for(j in seq_along(bin_keys)) if(bin_keys[j]!="15_20") panel[,(paste0("wbin_",bin_keys[j])):=as.numeric(bi==j)]
  wnames <- paste0("wbin_",setdiff(bin_keys,"15_20")); weather <- c("a3_precip_mm","a3_wind_ms","a3_rad_mj")
  for(k in weather) panel[,(paste0("days_",k)):=as.numeric(is.finite(get(k)))]
  sum_names <- c("run","minutes","km","any_workouts",wnames,paste0("days_",weather))
  weeks <- panel[,lapply(.SD,sum),by=.(user_hash,week),.SDcols=sum_names]
  setnames(weeks,"run","runs")
  means <- panel[,lapply(.SD,mean,na.rm=TRUE),by=.(user_hash,week),.SDcols=weather]
  calendar <- panel[,.(days=.N,canonical_start_utc=mean(noon_utc),geo_mean_y=geo_mean_y[1L]),by=.(user_hash,week)]
  weeks <- merge(merge(weeks,means,by=c("user_hash","week"),sort=FALSE),calendar,by=c("user_hash","week"),sort=FALSE)[days==7L]
  setorder(weeks,user_hash,week)
  w <- weeks[,.(runner_id=unname(code[user_hash]),week,year_month=format(as.POSIXct(canonical_start_utc,origin="1970-01-01",tz="UTC"),"%Y-%m"),usual_runner=unname(usual[user_hash]))]
  w <- cbind(w,panel_temporal(weeks$canonical_start_utc,weeks$geo_mean_y))
  for(k in c(wnames,weather,paste0("days_",weather),"minutes","km","runs","any_workouts")) w[,(k):=as.numeric(weeks[[k]])]
  stopifnot(nrow(w)==71278L)
  write(w,"runner_weeks")
  rr <- merge(runs[,.(session_hash,user_hash,date_key,has_hr_record)],panel,by=c("user_hash","date_key"),all=FALSE,sort=FALSE)
  # Restore metadata order after the join.
  rr <- rr[order(match(session_hash,runs$session_hash))]
  r <- rr[,.(run_id=seq_len(.N),runner_id=unname(code[user_hash]),date_key)]
  r <- cbind(r,panel_temporal(rr$canonical_start_utc,rr$geo_mean_y,rr$local_date))
  for(k in c("day_max_c","a3_precip_mm","has_hr_record")) r[,(k):=as.numeric(rr[[k]])]
  stopifnot(nrow(r)==197631L)
  write(r,"recorded_runs")
  invisible(out_dir)
}
