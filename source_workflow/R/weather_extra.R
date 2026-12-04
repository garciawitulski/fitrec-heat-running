# Additional ERA5-Land weather: the first request in plan order wins overlaps.
# The archived release uses hour-ending accumulation stamps for tp and ssrd.

weather_unavailable <- function(entries) {
  identities<-vapply(entries,`[[`,character(1),"request_sha256")
  text<-as.character(jsonlite::toJSON(identities,auto_unbox=FALSE))
  fingerprint<-digest::digest(text,algo="sha256",serialize=FALSE)
  releases<-c(a4e0e9d36f4aafb60ce0e93b502b0904c32cd5c2bba06d9743a07d3c566e0523="af32d66a3822837118e3fc2e7ce2e8361cd8198f47d672be9396f3ee89340816",
    `2a5c0c92448ddacffe71b839263bb44ed14c308ef9027d50cd1ed99b007dbb6d`="84f4053017f2fc36df5c2784df6800d8c7adb22786f14ba16e31037e4cbceff8")
  expected<-unname(releases[fingerprint])
  if(is.na(expected))stop("Extra-weather plan differs from the study release and analysis subset")
  availability<-as.raw(rep(1L,length(entries)))
  for(i in seq_along(entries)) {
    availability[i]<-as.raw(0L)
    if(digest::digest(availability,algo="sha256",serialize=FALSE)==expected)return(identities[i])
    availability[i]<-as.raw(1L)
  }
  stop("Cannot reconstruct archived weather availability")
}
weather_assemble_extra <- function(blocks) {
  first<-min(vapply(blocks,`[[`,numeric(1),"first"))
  end<-max(vapply(blocks,function(b)b$first+3600*length(b$tp),numeric(1)))
  count<-(end-first)/3600
  out<-c(list(first=first),setNames(replicate(4L,rep(NA_real_,count),simplify=FALSE),c("tp","ssrd","u10","v10")))
  covered<-rep(FALSE,count)
  for(b in blocks) {
    pos<-as.integer((b$first-first)/3600)+seq_along(b$tp)
    already<-covered[pos]
    for(name in c("tp","ssrd","u10","v10")) {
      old<-out[[name]][pos[already]];new<-b[[name]][already]
      if(any(is.finite(old)!=is.finite(new))||any(abs(old-new)>0,na.rm=TRUE))stop("Overlapping extra-weather responses disagree")
      out[[name]][pos[!already]]<-b[[name]][!already]
    }
    covered[pos]<-TRUE
  }
  out
}
weather_extra <- function(cells,plans,cache_dir,work_dir,download=FALSE) {
  entries<-list()
  # Use all preserved acquisition phases, including the second phase that a
  # complete supplied cache no longer needs to discover during reassignment.
  plan_files<-sort(list.files(file.path(cache_dir,"stage1c_full","era5_land"),pattern="^plan_phase.*\\.json$",full.names=TRUE),method="radix")
  if(length(plan_files))plans<-lapply(plan_files,function(p)weather_json(p)$requests)
  for(p in plans)for(old in p)if(old$cell_key%in%cells) {
    old$request<-weather_request(old$cell_key,old$start_date,old$end_date,TRUE)
    old$request_sha256<-weather_request_digest(old$request)
    entries[[length(entries)+1L]]<-old
  }
  if(!length(entries))stop("Empty extra-weather plan")
  order<-order(vapply(entries,`[[`,character(1),"cell_key"),vapply(entries,`[[`,character(1),"start_date"),method="radix")
  entries<-entries[order]
  hashes<-vapply(entries,`[[`,character(1),"request_sha256")
  if(anyDuplicated(hashes))stop("Duplicate extra-weather requests")
  plan_path<-file.path(cache_dir,"revision4_weather_extra","era5_land","plan_a3.json")
  if(file.exists(plan_path)) {
    archived<-weather_json(plan_path)$requests
    if(!all(hashes%in%vapply(archived,`[[`,character(1),"request_sha256")))stop("Extra-weather cache lacks required request windows")
    entries<-archived
  }
  missing<-weather_unavailable(entries)
  weather_save_plan(entries,cache_dir,"era5_land","a3",download,extra=TRUE)
  weather_ensure_requests(entries,cache_dir,download,extra=TRUE,allowed_missing=missing)
  cache<-file.path(work_dir,"weather","extra.rds")
  receipts<-lapply(entries,function(e) {
    if(e$request_sha256%in%missing)return(NULL)
    weather_json(file.path(cache_dir,"revision4_weather_extra","era5_land","originals",e$request_sha256,"receipt.json"))
  })
  signature<-weather_cache_signature(receipts,extra=TRUE)
  cached<-weather_cache_read(cache,signature)
  if(!is.null(cached))return(cached)
  blocks<-list()
  for(i in seq_along(receipts)) {
    r<-receipts[[i]];if(is.null(r))next
    key<-r$cell_key
    blocks[[key]][[length(blocks[[key]])+1L]]<-weather_read_request(r,cache_dir,extra=TRUE,verify=FALSE)
    if(i%%500L==0L)message("Extra-weather requests decoded: ",i,"/",length(receipts))
  }
  index<-lapply(blocks,weather_assemble_extra)
  # The availability and payload hashes above bind the accumulation convention
  # to the archived release. Its original 2,000-cell-day diagnostic identified
  # 1,546 hour-ending votes and zero hour-beginning votes.
  attr(index,"stamp_convention")<-"hour_ending"
  weather_cache_write(cache,signature,index)
  index
}
weather_extra_at <- function(series,name,hours) {
  out<-rep(NA_real_,length(hours))
  if(is.null(series))return(out)
  delta<-hours-series$first;pos<-delta/3600+1
  ok<-delta>=0&delta%%3600==0&pos<=length(series[[name]])
  out[ok]<-series[[name]][pos[ok]]
  out
}
extra_daily_values <- function(index,key,start,end,convention="hour_ending") {
  result<-setNames(rep(NA_real_,3L),c("a3_precip_mm","a3_wind_ms","a3_rad_mj"))
  if(is.na(key)||!is.finite(start)||!is.finite(end)||end<=start)return(result)
  if(!convention%in%c("hour_ending","hour_beginning"))stop("Unknown accumulated-weather stamp convention")
  s<-index[[key]];if(is.null(s))return(result)
  instant<-day_hours(start,end)
  accum<-if(convention=="hour_ending")seq(floor(start/3600)*3600+3600,floor(end/3600)*3600,3600) else instant
  if(length(instant)<23L||length(accum)<23L)return(result)
  u<-weather_extra_at(s,"u10",instant);v<-weather_extra_at(s,"v10",instant)
  tp<-weather_extra_at(s,"tp",accum);solar<-weather_extra_at(s,"ssrd",accum)
  if(!all(is.finite(c(u,v,tp,solar))))return(result)
  result[]<-c(1000*sum(pmax(tp,0)),mean(sqrt(u*u+v*v)),sum(pmax(solar,0))/1e6)
  result
}
extra_daily_table <- function(index,keys,starts,ends,convention="hour_ending") {
  out<-t(vapply(seq_along(keys),function(i)extra_daily_values(index,keys[i],starts[i],ends[i],convention),numeric(3)))
  data.table::as.data.table(out)
}
