# Port of Stage 1B geometry, conservative repair and event adjudication.
# These functions never use outcomes, weather or fitted associations to choose
# a record. Original point order is retained throughout.
source_fields <- c("timestamp", "heart_rate", "latitude", "longitude", "altitude", "speed")
source_arrays <- function(record) setNames(lapply(source_fields, function(k) source_number(record[[k]])), source_fields)
source_gps_valid <- function(y, x) is.finite(y) & is.finite(x) & abs(y) <= 90 & abs(x) <= 180 & !(y == 0 & x == 0)
source_dist <- function(x1, y1, x2, y2) if(length(x1))geosphere::distGeo(cbind(x1, y1), cbind(x2, y2)) else numeric()

source_geometry <- function(a) {
  t <- a$timestamp; y <- a$latitude; x <- a$longitude
  out <- list(geo_start_y = NA_real_, geo_start_x = NA_real_, geo_end_y = NA_real_, geo_end_x = NA_real_,
              geo_mean_y = NA_real_, geo_mean_x = NA_real_, gps_distance_km = NA_real_, route_cells = character())
  if (length(y) != length(t) || length(x) != length(t)) return(out)
  good <- source_gps_valid(y, x)
  ix <- which(good)
  if (!length(ix)) return(out)
  out$geo_start_y <- y[ix[1L]]; out$geo_start_x <- x[ix[1L]]
  out$geo_end_y <- y[ix[length(ix)]]; out$geo_end_x <- x[ix[length(ix)]]
  out$geo_mean_y <- median(y[ix]); out$geo_mean_x <- median(x[ix])
  edge <- which(head(good, -1L) & tail(good, -1L) & diff(t) > 0)
  if (length(edge)) out$gps_distance_km <- sum(source_dist(x[edge], y[edge], x[edge + 1L], y[edge + 1L])) / 1000
  phi <- y[ix] * pi / 180; lambda <- x[ix] * pi / 180
  xyz <- floor(cbind(cos(phi) * cos(lambda), cos(phi) * sin(lambda), sin(phi)) * (6371008.8 / 100))
  out$route_cells <- unique(paste(xyz[,1L], xyz[,2L], xyz[,3L], sep = ","))
  out
}

source_trace <- function(a) {
  con <- rawConnection(raw(), "wb")
  on.exit(close(con))
  writeBin(charToRaw("fitrec-stage1b-numeric-trace-v1"), con); writeBin(as.raw(0), con)
  for (name in source_fields) {
    x <- a[[name]]; x[x == 0 & !is.na(x)] <- 0
    # Use the IEEE quiet-NaN representation used by numpy, not R's NA payload.
    x[is.na(x)] <- NaN
    writeBin(charToRaw(name), con); writeBin(as.raw(0), con)
    writeBin(as.integer(length(x)), con, size = 4L, endian = "little")
    writeBin(as.integer(0), con, size = 4L, endian = "little")
    writeBin(as.double(x), con, size = 8L, endian = "little")
  }
  digest::digest(rawConnectionValue(con), algo = "sha256", serialize = FALSE)
}

source_repair <- function(a) {
  n <- length(a$timestamp)
  out <- list(arrays = a, repaired_clock_eligible = FALSE, primary_collision_clock_eligible = FALSE,
              same_second_affected_fraction = 0, repair_performed = FALSE,
              exact_duplicate_points_removed = 0L, median_collapsed_points_removed = 0L)
  if (n < 2L || !all(is.finite(a$timestamp)) || any(lengths(a[c("heart_rate", "latitude", "longitude")]) != n)) return(out)
  for (k in c("altitude", "speed")) if (length(a[[k]]) != n) a[[k]] <- rep(NA_real_, n)
  mat <- do.call(cbind, a)
  mat[is.na(mat)] <- NA_real_
  seconds <- floor(a$timestamp)
  duplicate_seconds <- duplicated(seconds) | duplicated(seconds, fromLast = TRUE)
  out$same_second_affected_fraction <- mean(duplicate_seconds)
  # data.table duplicated handles numerically equal signed zeros and missing
  # values as the source implementation's canonical numeric byte encoding.
  keep <- !duplicated(data.table::as.data.table(mat))
  dedup <- mat[keep, , drop = FALSE]
  out$exact_duplicate_points_removed <- n - nrow(dedup)
  decreases_after_dedup <- any(diff(dedup[,1L]) < 0)
  run <- cumsum(c(TRUE, diff(floor(dedup[,1L])) != 0))
  if (anyDuplicated(run)) {
    groups <- split(seq_len(nrow(dedup)), run)
    repaired <- t(vapply(groups, function(ix) vapply(seq_len(ncol(dedup)), function(j) {
      x <- dedup[ix,j]; x <- x[is.finite(x)]
      if (length(x)) median(x) else NA_real_
    }, numeric(1L)), numeric(ncol(dedup))))
    colnames(repaired) <- source_fields
  } else repaired <- dedup
  out$median_collapsed_points_removed <- nrow(dedup) - nrow(repaired)
  out$repair_performed <- nrow(repaired) != n
  out$repaired_clock_eligible <- nrow(repaired) >= 2L && !decreases_after_dedup && all(is.finite(repaired[,1L])) && all(diff(repaired[,1L]) > 0)
  out$primary_collision_clock_eligible <- out$repaired_clock_eligible && out$same_second_affected_fraction <= .05
  out$arrays <- setNames(lapply(seq_along(source_fields), function(j) repaired[,j]), source_fields)
  out
}

source_bin <- function(t, value, valid, nbin) {
  index <- floor((t - t[1L]) / 10) + 1L
  good <- valid & is.finite(value) & index >= 1L & index <= nbin
  out <- rep(NA_real_, nbin); interpolated <- rep(FALSE, nbin)
  if (any(good)) {
    bins <- index[good]; times <- t[good]
    first <- !duplicated(bins); last <- !duplicated(bins,fromLast=TRUE)
    positions <- bins[first]
    out[positions] <- as.numeric(rowsum(value[good],bins,reorder=FALSE))/tabulate(bins,nbin)[positions]
    first_time <- times[first];last_time <- times[last]
    if(length(positions)>=2L)for(j in which(diff(positions)>1L & tail(first_time,-1L)-head(last_time,-1L)<=30)) {
      left <- positions[j];right <- positions[j+1L]
      if (right > left + 1L) {
        target <- seq.int(left + 1L, right - 1L)
        out[target] <- out[left] + (out[right] - out[left]) * (target - left) / (right - left)
        interpolated[target] <- TRUE
      }
    }
  }
  list(value = out, interpolated = interpolated)
}

source_grid <- function(a) {
  out <- list(duration_minutes = NA_real_, session_quality_pass = FALSE, reference_segments = 0L)
  t <- a$timestamp; n <- length(t)
  if (n < 2L || !all(is.finite(t)) || any(diff(t) <= 0) || any(lengths(a[c("heart_rate","latitude","longitude")]) != n)) return(out)
  span <- t[n] - t[1L]
  if (span <= 0 || span > 86400) return(out)
  nb <- floor(span / 10)
  if (nb < 1L) return(out)
  hv <- is.finite(a$heart_rate) & a$heart_rate >= 40 & a$heart_rate <= 220
  gv <- source_gps_valid(a$latitude, a$longitude)
  h <- source_bin(t, a$heart_rate, hv, nb)
  y <- source_bin(t, a$latitude, gv, nb)
  x <- source_bin(t, a$longitude, gv, nb)
  valid <- is.finite(h$value) & is.finite(y$value) & is.finite(x$value)
  fraction <- if (any(valid)) sum((h$interpolated | y$interpolated) & valid) / sum(valid) else 1
  out$duration_minutes <- span / 60
  out$session_quality_pass <- out$duration_minutes >= 20 && out$duration_minutes <= 180 &&
    mean(is.finite(h$value)) >= .8 && mean(is.finite(y$value)) >= .8 && sum(valid) >= 120 && fraction <= .2
  if (!out$session_quality_pass) return(out)
  speed <- rep(NA_real_, nb)
  edge <- which(is.finite(head(y$value,-1L)) & is.finite(tail(y$value,-1L)) & is.finite(head(x$value,-1L)) & is.finite(tail(x$value,-1L)))
  if (length(edge)) speed[edge + 1L] <- source_dist(x$value[edge],y$value[edge],x$value[edge+1L],y$value[edge+1L]) / 10
  shifted <- c(if (nb > 6L) h$value[seq.int(7L,nb)] else numeric(), rep(NA_real_,min(6L,nb)))
  windows <- floor(nb / 12L)
  if (windows) for (j in seq_len(windows)) {
    ix <- (j - 1L) * 12L + seq_len(12L)
    v <- speed[ix]; finite <- is.finite(v)
    vv <- v[finite]; average <- if (length(vv)) mean(vv) else NA_real_
    sd_population <- if (length(vv)) sqrt(mean((vv-average)^2)) else NA_real_
    good <- mean(finite) >= .8 && is.finite(average) && average >= 1.5 && average <= 8 &&
      !any(v < .5 | v > 8, na.rm = TRUE) && mean(finite & is.finite(shifted[ix])) >= .8 && sd_population / average <= .1
    out$reference_segments <- out$reference_segments + as.integer(good)
  }
  out
}

source_hr_audit <- function(record, session_hash, user_hash, source_hr_line) {
  a <- source_arrays(record); t <- a$timestamp; n <- length(t)
  sport <- if (is.character(record$sport) && length(record$sport) == 1L) record$sport else "MISSING"
  out <- list(session_hash = session_hash, user_hash = user_hash, source_hr_line = source_hr_line,
    sport = sport, gender = if (is.character(record$gender)) record$gender else "MISSING", is_running = sport == "run",
    valid_identifiers = source_identifier(record$id) && source_identifier(record$userId), timestamp_points = n,
    start_utc = NA_real_, end_utc = NA_real_, duration_minutes = NA_real_,
    hr_mean = NA_real_, hr_min = NA_real_, hr_max = NA_real_, gps_speed_median_m_s = NA_real_,
    geo_mean_y = NA_real_, geo_mean_x = NA_real_, gps_distance_km = NA_real_)
  if (n < 2L || !all(is.finite(t))) return(out)
  out$start_utc <- t[1L]; out$end_utc <- t[n]; out$duration_minutes <- (t[n]-t[1L])/60
  if (any(lengths(a[c("heart_rate","latitude","longitude")]) != n)) return(out)
  h <- a$heart_rate
  valid <- is.finite(h) & h >= 40 & h <= 220
  if (any(valid)) out$hr_mean <- mean(h[valid])
  if (any(is.finite(h))) { out$hr_min <- min(h, na.rm = TRUE); out$hr_max <- max(h, na.rm = TRUE) }
  gv <- source_gps_valid(a$latitude, a$longitude)
  edge <- which(head(gv,-1L) & tail(gv,-1L) & diff(t)>0)
  distance <- source_dist(a$longitude[edge],a$latitude[edge],a$longitude[edge+1L],a$latitude[edge+1L])
  out$gps_distance_km <- sum(distance)/1000
  if (length(edge)) out$gps_speed_median_m_s <- median(distance/diff(t)[edge])
  if (out$is_running && any(gv)) { out$geo_mean_y <- median(a$latitude[gv]); out$geo_mean_x <- median(a$longitude[gv]) }
  out
}

source_event_class <- function(g) {
  if (all(!is.na(g$exact_full_trace_sha256)) && data.table::uniqueN(g$exact_full_trace_sha256) == 1L) return("exact duplicate event")
  probable <- TRUE; separate <- TRUE
  pairs <- combn(seq_len(nrow(g)),2L)
  for (k in seq_len(ncol(pairs))) {
    a <- g[pairs[1L,k]]; b <- g[pairs[2L,k]]
    if (!is.na(a$exact_full_trace_sha256) && a$exact_full_trace_sha256 == b$exact_full_trace_sha256) { separate <- FALSE; next }
    coords <- unlist(c(a[,c("geo_start_y","geo_start_x","geo_end_y","geo_end_x"),with=FALSE],b[,c("geo_start_y","geo_start_x","geo_end_y","geo_end_x"),with=FALSE]),use.names=FALSE)
    if (!all(is.finite(coords))) return("unresolved")
    ds <- source_dist(a$geo_start_x,a$geo_start_y,b$geo_start_x,b$geo_start_y)
    de <- source_dist(a$geo_end_x,a$geo_end_y,b$geo_end_x,b$geo_end_y)
    ca <- a$route_cells[[1L]]; cb <- b$route_cells[[1L]]
    union <- union(ca,cb); jac <- if (length(union)) length(intersect(ca,cb))/length(union) else 0
    da <- a$metadata_span_seconds; db <- b$metadata_span_seconds
    relative <- if (all(is.finite(c(da,db))) && min(da,db)>0) abs(da-db)/max(da,db) else Inf
    probable <- probable && max(ds,de)<=50 && jac>=.9 && relative<=.02
    separate <- separate && min(ds,de)>=1000
  }
  if (probable) "probable duplicate with minor field differences" else if (separate) "concurrent but distinguishable event" else "unresolved"
}

source_adjudicate <- function(d) {
  d[, `:=`(event_class="singleton",event_main_keep=TRUE,event_group_size=1L,event_group_order=source_row_order)]
  groups <- d[!is.na(start_utc_meta), .(ix=list(.I)), by=.(user_hash,start_utc_meta)][lengths(ix)>1L]
  for (ix in groups$ix) {
    g <- d[ix]; classification <- source_event_class(g)
    data.table::set(d,ix,"event_class",classification);data.table::set(d,ix,"event_main_keep",FALSE)
    data.table::set(d,ix,"event_group_size",length(ix));data.table::set(d,ix,"event_group_order",min(g$source_row_order))
    best <- order(!g$clock_eligible,g$event_rank_clock,g$event_rank_negative_coverage,g$source_row_order)[1L]
    if (classification != "unresolved") data.table::set(d,ix[best],"event_main_keep",TRUE)
  }
  d
}
