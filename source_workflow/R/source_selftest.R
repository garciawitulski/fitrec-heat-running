# Small native-R contracts for the source transformations. This function uses
# synthetic arrays only; it never needs individual FitRec records.
source_selftest <- function() {
  stopifnot(identical(source_parse_record("{'x': [1, 2], 'flag': True, 'missing': None}")$x,1:2))
  bad <- tryCatch({source_parse_record("{'x': system('echo unsafe')}");FALSE},error=function(e)TRUE)
  stopifnot(bad)
  stamps <- source_iso_epoch(c("2021-01-01T00:00:00Z","2021-01-01T01:00:00+01:00","2021-01-01T00:00:00.125Z","2021-01-01T00:00:00"))
  stopifnot(stamps[1L]==stamps[2L],stamps[3L]-stamps[1L]==.125,is.na(stamps[4L]))
  timed <- source_timing(c("2021-01-01T00:00:00Z","2021-01-01T00:00:00Z","2020-12-31T23:59:59Z"))
  stopifnot(timed$timestamp_adjacent_duplicates==1L,timed$timestamp_decreases==1L,timed$timestamp_valid_n==3L)
  bin <- source_bin(c(0,30,70),c(10,40,80),rep(TRUE,3),8L)
  stopifnot(identical(bin$value,c(10,20,30,40,NA_real_,NA_real_,NA_real_,80)),identical(which(bin$interpolated),2:3))
  record <- list(id=1,userId=1,sport="run",gender="MISSING",timestamp=c(0,1,2),heart_rate=c(250,250,250),latitude=c(40,40.001,40.002),longitude=c(0,0,0),altitude=numeric(),speed=numeric())
  audited <- source_hr_audit(record,"synthetic-session","synthetic-runner",1L)
  stopifnot(is.na(audited$hr_mean),audited$hr_min==250,audited$hr_max==250)
  a <- source_arrays(record);a$timestamp<-c(0,0,1);a$heart_rate<-c(100,100,100);a$latitude<-rep(40,3);a$longitude<-rep(1,3)
  repaired <- source_repair(a)
  stopifnot(repaired$repaired_clock_eligible,!repaired$primary_collision_clock_eligible,repaired$exact_duplicate_points_removed==1L,repaired$same_second_affected_fraction==2/3)
  b<-a;b$longitude<-c(0,-0,0);a$longitude<-c(0,0,0)
  stopifnot(identical(source_trace(a),source_trace(b)))
  m <- data.table::data.table(session_hash=paste0("s",1:4),user_hash="u",source_line_number=1:4,sport="run",
    start_utc=c(1609459200,1609459200,1609459200,1609545600),last_utc=c(1609460400,1609460400,1609461000,1609546800),
    timestamp_n=c(3L,3L,4L,3L),timestamp_parse_failures=0L,timestamp_decreases=0L,timestamp_first_year=2021L,
    duration_raw=c(1200,1200,1800,1200),distance_raw=c(5,5,6,5),ascent_raw=0,descent_raw=0)
  history <- source_metadata_history(m,data.table::data.table(session_hash="s1"),1700000000)
  stopifnot(identical(history$metadata_signature_redundant,c(FALSE,TRUE,FALSE,FALSE)),
    identical(history$metadata_nonexact_concurrent_unresolved,c(TRUE,TRUE,TRUE,FALSE)),
    identical(history$eligible_recorded_running_history,c(FALSE,FALSE,FALSE,TRUE)),
    identical(history$has_hr_record,c(TRUE,FALSE,FALSE,FALSE)))
  invisible(TRUE)
}
