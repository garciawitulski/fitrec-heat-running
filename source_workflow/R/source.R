# FitRec source preparation in R. The five outputs contain the columns consumed
# by the SSM reconstruction, plus source ordinals and selection diagnostics.
# Unused physiological sensitivity grids from the original project are omitted.
.fitrec_source_r_dir <- local({
  paths <- unlist(lapply(sys.frames(),function(frame)frame$ofile),use.names=FALSE)
  if(!length(paths))stop("Load source.R with source()")
  dirname(normalizePath(tail(paths,1L),winslash="/",mustWork=TRUE))
})
source(file.path(.fitrec_source_r_dir,"source_parse.R"))
source(file.path(.fitrec_source_r_dir,"source_signals.R"))
source(file.path(.fitrec_source_r_dir,"source_timezone.R"))

source_save <- function(workspace,name,value) {
  path <- file.path(workspace,"data/interim",paste0(name,".parquet"))
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  partial <- paste0(path,".partial")
  arrow::write_parquet(value,partial,compression="zstd")
  if (file.exists(path)) {
    archive <- file.path(workspace,"data/metadata/versions",paste0(name,"-",digest::digest(file=path,algo="sha256"),".parquet"))
    dir.create(dirname(archive),recursive=TRUE,showWarnings=FALSE)
    if (!file.exists(archive)) stopifnot(file.copy(path,archive))
    unlink(path)
  }
  stopifnot(file.rename(partial,path))
  invisible(path)
}

source_metadata_history <- function(m,h,cutoff) {
  m <- data.table::copy(m)
  m[,has_hr_record := session_hash %in% h$session_hash]
  m[,recorded_elapsed_minutes := (last_utc-start_utc)/60]
  m[,history_time_candidate := is.finite(start_utc) & is.finite(last_utc) & timestamp_parse_failures==0L & timestamp_decreases==0L &
      timestamp_first_year>=1990L & timestamp_first_year<=2026L & last_utc<=cutoff & recorded_elapsed_minutes>0 & recorded_elapsed_minutes<=1440]
  m[is.na(history_time_candidate),history_time_candidate:=FALSE]
  signature <- c("user_hash","sport","start_utc","last_utc","timestamp_n","duration_raw","distance_raw","ascent_raw","descent_raw")
  ordered <- order(m$user_hash,m$start_utc,m$source_line_number,na.last=TRUE)
  duplicate <- duplicated(m[ordered,..signature]) & !is.na(m$start_utc[ordered])
  m[,metadata_signature_redundant:=FALSE]
  data.table::set(m,ordered,"metadata_signature_redundant",duplicate)
  survivors <- m[metadata_signature_redundant==FALSE]
  ambiguous <- survivors[!is.na(start_utc),.N,by=.(user_hash,start_utc)][N>1L,.(user_hash,start_utc)]
  m[,metadata_nonexact_concurrent_unresolved:=FALSE]
  m[ambiguous,on=.(user_hash,start_utc),metadata_nonexact_concurrent_unresolved:=TRUE]
  m[,eligible_recorded_running_history:=history_time_candidate & sport=="run" & !metadata_signature_redundant & !metadata_nonexact_concurrent_unresolved]
  m[is.na(eligible_recorded_running_history),eligible_recorded_running_history:=FALSE]
  m[,.(session_hash,user_hash,source_line_number,sport,start_utc,last_utc,has_hr_record,recorded_elapsed_minutes,
      history_time_candidate,eligible_recorded_running_history,metadata_signature_redundant,metadata_nonexact_concurrent_unresolved)]
}

source_process_chunk <- function(item,metadata_points,metadata,hr,source_index) {
  records <- readRDS(item)
  rows <- vector("list",length(records)); clocks <- vector("list",length(records))
  for (j in seq_along(records)) {
    rec <- records[[j]]; a <- rec$arrays; key <- rec$session_hash
    hi <- get(key,envir=source_index,inherits=FALSE);mi <- hi
    if (is.na(mi) || is.na(hi)) stop("Source point cache linkage incomplete")
    m <- metadata[mi]; h <- hr[hi]
    if (m$user_hash!=rec$user_hash || h$user_hash!=rec$user_hash) stop("Source runner identity mismatch")
    t <- a$timestamp; mt <- metadata_points[[key]]
    n <- length(t); span <- if (n>=2L) tail(t,1L)-t[1L] else NA_real_
    mspan <- m$last_utc-m$start_utc
    count_agrees <- length(t)==length(mt)
    checked <- n>=2L && count_agrees && all(is.finite(t)) && all(is.finite(mt))
    residual <- if (checked) abs(mt[1L]+(t-t[1L])-mt) else numeric()
    max_residual <- if (checked) max(residual) else NA_real_
    endpoint <- all(is.finite(c(h$start_utc,h$end_utc,m$start_utc,m$last_utc))) && h$valid_identifiers && !h$duplicate_session_key &&
      m$start_utc>=-631152000 && m$last_utc>=-631152000 && m$start_utc<=metadata$source_cutoff[1L] && m$last_utc<=metadata$source_cutoff[1L] &&
      span>0 && mspan>0 && m$timestamp_parse_failures==0L && m$timestamp_decreases==0L && m$timestamp_valid_n==m$timestamp_n && abs(span-mspan)<=1
    eligible <- endpoint && checked && max_residual<=1
    clock <- list(session_hash=key,user_hash=rec$user_hash,source_row_order=m$source_line_number,
      start_utc_hr=h$start_utc,end_utc=h$end_utc,start_utc_meta=m$start_utc,last_utc=m$last_utc,
      hr_span_seconds=span,metadata_span_seconds=mspan,
      hr_minus_metadata_start_seconds=h$start_utc-m$start_utc,hr_minus_metadata_end_seconds=h$end_utc-m$last_utc,
      endpoint_duration_residual_seconds=span-mspan,endpoint_eligible=endpoint,
      pointwise_clock_checked=TRUE,ordered_point_count_agrees=count_agrees,
      pointwise_clock_pass=checked && max_residual<=1,pointwise_max_abs_residual_seconds=max_residual,
      matched_timestamp_points=if (checked) sum(residual<=1) else 0L,
      unmatched_timestamp_points=if (checked) sum(residual>1) else max(length(t),length(mt)),
      clock_eligible=eligible,canonical_start_utc=if(eligible)m$start_utc else NA_real_,
      canonical_end_utc=if(eligible)m$start_utc+span else NA_real_,geo_mean_y=h$geo_mean_y,geo_mean_x=h$geo_mean_x)
    repair <- source_repair(a)
    geometry <- source_geometry(repair$arrays)
    grid <- if(repair$repaired_clock_eligible)source_grid(repair$arrays) else list(duration_minutes=NA_real_,session_quality_pass=FALSE,reference_segments=0L)
    coherent <- n>=2L && all(is.finite(t)) && all(diff(t)>=0) && all(is.finite(c(m$start_utc,m$last_utc))) && abs(mspan-span)<=1
    aligned <- n>0L && all(lengths(a[c("heart_rate","latitude","longitude")])==n)
    coverage <- if(aligned)min(mean(is.finite(a$heart_rate)&a$heart_rate>=40&a$heart_rate<=220),mean(source_gps_valid(a$latitude,a$longitude))) else 0
    row <- c(list(session_hash=key,user_hash=rec$user_hash,source_row_order=m$source_line_number,source_hr_line=rec$source_hr_line,
      exact_full_trace_sha256=source_trace(a),event_rank_clock=if(coherent)0L else 1L,event_rank_negative_coverage=-coverage),
      repair[setdiff(names(repair),"arrays")],geometry,grid,
      clock[c("clock_eligible","start_utc_meta","canonical_start_utc","canonical_end_utc","metadata_span_seconds")])
    row$route_cells <- list(row$route_cells)
    rows[[j]] <- row;clocks[[j]] <- clock
  }
  list(sessions=data.table::rbindlist(rows,fill=TRUE),clocks=data.table::rbindlist(clocks,fill=TRUE))
}

source_process_task <- function(task) {
  index <- list2env(setNames(as.list(seq_len(nrow(task$hr))),task$hr$session_hash),hash=TRUE,parent=emptyenv())
  source_process_chunk(task$path,task$points,task$metadata,task$hr,index)
}

source_parallel_stream <- function(path,worker,cluster,common,receive,chunk_size=1000L) {
  con <- gzfile(path,"rt",encoding="UTF-8");on.exit(close(con))
  total <- 0L;block <- 0L;finished <- FALSE
  width <- if(is.null(cluster))1L else 2L*length(cluster)
  while(!finished) {
    tasks <- list()
    for(j in seq_len(width)) {
      lines <- readLines(con,n=chunk_size,warn=FALSE)
      if(!length(lines)){finished<-TRUE;break}
      block <- block+1L
      tasks[[length(tasks)+1L]] <- c(list(lines=lines,ordinals=total+seq_along(lines),block=block),common)
      total <- total+length(lines)
    }
    if(length(tasks)) {
      values <- if(is.null(cluster))lapply(tasks,worker) else parallel::parLapply(cluster,tasks,worker)
      for(value in values)receive(value)
      message("Read ",total," records from ",basename(path))
    }
  }
  total
}

source_hr_block <- function(task) {
  checkpoint <- file.path(task$cache,sprintf("hr-audit-%05d.rds",task$block))
  rawpath <- file.path(task$cache,sprintf("hr-%05d.rds",task$block))
  if(file.exists(checkpoint)) {
    old <- tryCatch(readRDS(checkpoint),error=function(e)NULL)
    if(!is.null(old) && identical(old$signature,task$signature) && identical(old$ordinals,task$ordinals) &&
       (!length(old$keys) || (file.exists(rawpath) && identical(digest::digest(file=rawpath,algo="sha256"),old$raw_sha256))))return(old)
  }
  rows <- vector("list",length(task$lines));running <- list()
  user_keys <- new.env(hash=TRUE,parent=emptyenv())
  for(i in seq_along(task$lines)) {
    rec <- source_parse_record(task$lines[i]);sk <- source_pseudonym(rec$id,"session",task$secret)
    uk <- source_pseudonym(rec$userId,"user",task$secret)
    rows[[i]] <- source_hr_audit(rec,sk,uk,task$ordinals[i])
    if(identical(rec$sport,"run"))running[[length(running)+1L]] <- list(session_hash=sk,user_hash=uk,source_hr_line=task$ordinals[i],arrays=source_arrays(rec))
  }
  keys <- vapply(running,`[[`,character(1L),"session_hash")
  if(length(running))saveRDS(running,rawpath,compress=FALSE)
  value <- list(rows=data.table::rbindlist(rows,fill=TRUE),keys=keys,rawpath=rawpath,
       raw_sha256=if(length(running))digest::digest(file=rawpath,algo="sha256") else NA_character_,
       signature=task$signature,ordinals=task$ordinals)
  saveRDS(value,checkpoint,compress=FALSE);value
}

source_metadata_block <- function(task) {
  checkpoint <- file.path(task$cache,sprintf("metadata-%05d.rds",task$block))
  if(file.exists(checkpoint)) {
    old <- tryCatch(readRDS(checkpoint),error=function(e)NULL)
    if(!is.null(old)&&identical(old$signature,task$signature)&&identical(old$ordinals,task$ordinals))return(old)
  }
  rows <- vector("list",length(task$lines));points <- list()
  selected_keys <- get(".source_selected_keys",envir=.GlobalEnv)
  numeric_fields <- c("hydration","ascent","descent","calories","duration","distance")
  for(i in seq_along(task$lines)) {
    rec <- source_parse_record(task$lines[i]);sk <- source_pseudonym(rec$id,"session",task$secret);uk <- source_pseudonym(rec$userId,"user",task$secret)
    timing <- source_timing(rec$timestamp)
    if(!is.na(sk)&&exists(sk,envir=selected_keys,inherits=FALSE))points[[sk]] <- timing$timestamps
    timing$timestamps <- NULL
    row <- c(list(session_hash=sk,user_hash=uk,source_line_number=task$ordinals[i],
        sport=if(is.character(rec$sport))rec$sport else NA_character_,gender=if(is.character(rec$gender))rec$gender else NA_character_),timing)
    for(k in numeric_fields)row[[paste0(k,"_raw")]] <- source_scalar(rec[[k]])
    rows[[i]] <- row
  }
  value <- list(rows=data.table::rbindlist(rows,fill=TRUE),points=points,signature=task$signature,ordinals=task$ordinals)
  saveRDS(value,checkpoint,compress=FALSE);value
}

build_source <- function(workspace,raw_dir=file.path(workspace,"data/raw"),workers=4L,assign_zones=NULL,download=FALSE) {
  required <- c("data.table","jsonlite","digest","geosphere","arrow","openssl")
  missing <- required[!vapply(required,requireNamespace,logical(1L),quietly=TRUE)]
  if(length(missing))stop("Install required R packages: ",paste(missing,collapse=", "))
  dir.create(workspace,recursive=TRUE,showWarnings=FALSE)
  workspace <- normalizePath(workspace,winslash="/",mustWork=TRUE)
  raw_dir <- normalizePath(raw_dir,winslash="/",mustWork=TRUE)
  expected <- c("endomondoHR.json.gz"="31a49f8ec2fa5d038983e7b3bfe35f5f7eabee581180c803023f011f046681b9", "endomondoMeta.json.gz"="fb6956c506aa068f2f7d2a64478a286b5d663e45052caca1020988cffc475b6f")
  raw_hashes <- vapply(file.path(raw_dir,names(expected)),function(p)digest::digest(file=p,algo="sha256"),character(1L))
  if(!identical(unname(raw_hashes),unname(expected)))stop("Original FitRec archive SHA-256 mismatch")
  cache <- file.path(workspace,"data/interim/source_r_cache");dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  secret_path <- file.path(workspace,"data/metadata/source_r_local_secret")
  dir.create(dirname(secret_path),recursive=TRUE,showWarnings=FALSE)
  if(!file.exists(secret_path))writeLines(paste(sprintf("%02x",as.integer(openssl::rand_bytes(32L))),collapse=""),secret_path)
  secret <- readLines(secret_path,warn=FALSE)[1L]
  workers <- max(1L,min(4L,as.integer(workers)))
  cluster <- if(workers>1L)parallel::makePSOCKcluster(workers) else NULL
  if(!is.null(cluster)) {
    on.exit(parallel::stopCluster(cluster),add=TRUE)
    parallel::clusterCall(cluster,function(paths,script){.libPaths(paths);source(script);data.table::setDTthreads(1L);NULL},
        .libPaths(),file.path(.fitrec_source_r_dir,"source.R"))
  }
  code <- vapply(file.path(.fitrec_source_r_dir,c("source_parse.R","source_signals.R")),function(p)digest::digest(file=p,algo="sha256"),character(1L))
  common <- list(cache=cache,secret=secret,signature=digest::digest(list(raw_hashes,code,deparse(body(source_hr_block)),deparse(body(source_metadata_block)),secret)))
  hparts <- list();raw_chunks <- character();raw_chunk_keys <- list()
  n_hr <- source_parallel_stream(file.path(raw_dir,"endomondoHR.json.gz"),source_hr_block,cluster,common,function(value) {
    hparts[[length(hparts)+1L]] <<- value$rows
    if(length(value$keys)) {
      raw_chunks <<- c(raw_chunks,value$rawpath)
      raw_chunk_keys[[length(raw_chunks)]] <<- value$keys
    }
  })
  h <- data.table::rbindlist(hparts,fill=TRUE);rm(hparts)
  h[,duplicate_session_key:=duplicated(session_hash)|duplicated(session_hash,fromLast=TRUE)]
  if(n_hr!=253020L || sum(h$is_running)!=117902L)stop("FitRec HR population differs from approved source")
  selected <- h[is_running==TRUE,session_hash]
  selected_keys <- list2env(setNames(rep(list(TRUE),length(selected)),selected),hash=TRUE,parent=emptyenv())
  assign(".source_selected_keys",selected_keys,envir=.GlobalEnv)
  if(!is.null(cluster))parallel::clusterCall(cluster,function(keys){assign(".source_selected_keys",list2env(setNames(rep(list(TRUE),length(keys)),keys),hash=TRUE,parent=emptyenv()),envir=.GlobalEnv);NULL},selected)
  points <- new.env(hash=TRUE,parent=emptyenv());mparts <- list();mc <- 0L
  n_meta <- source_parallel_stream(file.path(raw_dir,"endomondoMeta.json.gz"),source_metadata_block,cluster,common,function(value) {
    mparts[[length(mparts)+1L]] <<- value$rows
    if(any(vapply(names(value$points),exists,logical(1L),envir=points,inherits=FALSE)))stop("Duplicate metadata HR point key")
    list2env(value$points,envir=points)
  })
  m <- data.table::rbindlist(mparts,fill=TRUE);rm(mparts)
  if(n_meta!=962190L || length(ls(points,all.names=TRUE))!=length(selected))stop("Metadata population or HR source linkage differs")
  duplicate_m <- duplicated(m$session_hash)|duplicated(m$session_hash,fromLast=TRUE)
  unique_m <- m[!duplicate_m & !is.na(session_hash)]
  ix <- match(h$session_hash,unique_m$session_hash)
  if(anyNA(ix)||any(h$user_hash!=unique_m$user_hash[ix]))stop("Raw HR/metadata linkage differs from approved keys")
  h[,source_row_order:=unique_m$source_line_number[ix]]
  source_save(workspace,"hr_session_audit",h);source_save(workspace,"metadata_sessions",m)
  cutoff <- as.numeric(Sys.time())
  history <- source_metadata_history(m,h,cutoff);source_save(workspace,"stage1b_metadata_history",history)
  selected_h <- h[is_running==TRUE]
  selected_m <- unique_m[match(selected_h$session_hash,unique_m$session_hash)];selected_m[,source_cutoff:=cutoff]
  source_index <- list2env(setNames(as.list(seq_len(nrow(selected_h))),selected_h$session_hash),hash=TRUE,parent=emptyenv())
  # Workers receive only their current chunks, not the full source-point cache.
  signals <- vector("list",length(raw_chunks));clocks <- vector("list",length(raw_chunks))
  for(start in seq.int(1L,length(raw_chunks),by=workers*2L)) {
    ids <- seq.int(start,min(length(raw_chunks),start+workers*2L-1L))
    tasks <- lapply(ids,function(i){
      keys <- raw_chunk_keys[[i]];ix <- match(keys,selected_h$session_hash)
      list(path=raw_chunks[i],points=mget(keys,envir=points,inherits=FALSE),metadata=selected_m[ix],hr=selected_h[ix])
    })
    results <- if(is.null(cluster))lapply(tasks,source_process_task) else parallel::parLapply(cluster,tasks,source_process_task)
    for(j in seq_along(ids)) {signals[[ids[j]]] <- results[[j]]$sessions;clocks[[ids[j]]] <- results[[j]]$clocks}
    message("Prepared ",max(ids)," / ",length(raw_chunks)," running-signal chunks")
  }
  sessions <- data.table::rbindlist(signals,fill=TRUE);clock <- data.table::rbindlist(clocks,fill=TRUE)
  sessions <- source_adjudicate(sessions)
  sessions[,`:=`(start_utc=canonical_start_utc,end_utc=canonical_end_utc,
      screen_eligible=clock_eligible & event_main_keep & primary_collision_clock_eligible & session_quality_pass)]
  source_save(workspace,"stage1b_sessions",sessions)
  source_save(workspace,"stage1b_clock_unzoned",clock)
  if(is.null(assign_zones)) {
    if(exists("assign_gps_zones",mode="function"))assign_zones <- get("assign_gps_zones")
    else assign_zones <- source_timezone_lookup(workspace,download=download)
  }
  clock[,gps_iana_zone:=assign_zones(geo_mean_y,geo_mean_x)]
  source_save(workspace,"stage1b_clock_sessions",clock)
  output_names <- c("hr_session_audit","metadata_sessions","stage1b_metadata_history","stage1b_sessions","stage1b_clock_sessions")
  outputs <- setNames(vapply(output_names,function(n)digest::digest(file=file.path(workspace,"data/interim",paste0(n,".parquet")),algo="sha256"),character(1L)),output_names)
  files <- list.files(.fitrec_source_r_dir,pattern="^source.*[.]R$",full.names=TRUE)
  receipt <- list(stage="source",utc=format(Sys.time(),tz="UTC",usetz=TRUE),inputs=as.list(setNames(raw_hashes,names(expected))),
      code=as.list(setNames(vapply(files,function(p)digest::digest(file=p,algo="sha256"),character(1L)),basename(files))),outputs=as.list(outputs),
      counts=list(hr_records=nrow(h),running_hr_records=sum(h$is_running),metadata_records=nrow(m),metadata_duplicate_rows=sum(duplicate_m),
      clock_eligible=sum(clock$clock_eligible),event_kept=sum(sessions$event_main_keep),screen_eligible=sum(sessions$screen_eligible)),
      runtime=list(R=R.version.string,packages=as.list(setNames(vapply(required,function(p)as.character(utils::packageVersion(p)),character(1L)),required))))
  dest <- file.path(workspace,"data/metadata/source_workflow/source_receipt.json");dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  jsonlite::write_json(receipt,dest,auto_unbox=TRUE,pretty=TRUE)
  invisible(receipt)
}
