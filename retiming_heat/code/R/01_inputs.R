# Prepares for Stata the two inputs that Stata cannot read or compute by itself:
#   1. the UTC time of local noon on the day of every run, from the IANA time-zone rules (daylight saving time included);
#   2. the hourly ERA5-Land series around that day, stored as numpy archives (.npz) with one long series per grid cell.
# Nothing is estimated here and no temperature is averaged: the counterfactual itself is built in Stata
# (code/stata/04_counterfactual.do).
#
# Usage, from the folder of run.do: Rscript --vanilla code/R/01_inputs.R [paths.txt]
# paths.txt has one "name=value" line per input; run.do writes it from the globals set by the user.
# Output, in the private work folder (never distributed):
#   run_times.dta    one row per run: session_id, noon_utc and base_utc (seconds since 1970 as days and seconds) and block
#   hourly_air.dta   one row per block (grid cell x day): air temperature t0-t71 and dew point d0-d71 in degrees C for the
#                    72 UTC hours that start 14 hours before local noon
#   hourly_wbgt.dta  the same rows: latitude, longitude, wind speed at 10 m w0-w71 (m/s), pressure p0-p71 (hPa) and
#                    solar irradiance s0-s72 (W/m2, mean of the hour that ends at each stamp)

suppressPackageStartupMessages({
  library(data.table)
  library(haven)
})
args <- commandArgs(trailingOnly = TRUE)
paths_file <- if (length(args)) args[1] else file.path("data", "work", "paths.txt")
p <- readLines(paths_file, warn = FALSE)
p <- setNames(sub("^[^=]*=", "", p), sub("=.*$", "", p))
work <- p[["work"]]

SPAN <- 72L            # hours kept for each run
BEFORE_NOON <- 14L     # the first of them is 14 hours before local noon
MISSING <- 65535L      # code of a missing value in the store of the radiation, wind and pressure series
KELVIN32 <- 273.149993896484375   # 273.15 in single precision, the precision of the ERA5-Land values

# ---------------------------------------------------------------- numpy archives
npz_member <- function(archive, name, dir) {
  file <- paste0(name, ".npy")
  unzip(archive, files = file, exdir = dir, unzip = "internal")
  path <- file.path(dir, file)
  if (!file.exists(path)) stop("cannot extract ", file, " from ", archive)
  path
}
# values of a one-dimensional .npy array of numbers (float, integer) or fixed-width text
read_npy <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  magic <- readBin(con, "raw", 8L)
  stopifnot(identical(magic[2:6], charToRaw("NUMPY")))
  len <- if (as.integer(magic[7]) == 1L) readBin(con, "integer", 1L, size = 2L, signed = FALSE, endian = "little")
         else readBin(con, "integer", 1L, size = 4L, endian = "little")
  head <- rawToChar(readBin(con, "raw", len))
  type <- sub(".*'descr': *'([^']+)'.*", "\\1", head)
  n <- as.numeric(sub(".*'shape': *\\((\\d+),?.*", "\\1", head))
  if (type == "<f4") return(readBin(con, "numeric", n, size = 4L, endian = "little"))
  if (type == "<f8") return(readBin(con, "numeric", n, size = 8L, endian = "little"))
  if (type == "<u2") return(readBin(con, "integer", n, size = 2L, signed = FALSE, endian = "little"))
  if (type == "<i8") {                                       # 64-bit integers below 2^53, read as two halves
    x <- matrix(readBin(con, "integer", 2 * n, size = 4L, endian = "little"), 2L)
    low <- x[1, ]
    return(x[2, ] * 2^32 + ifelse(is.na(low), 2^31, ifelse(low < 0, low + 2^32, low)))
  }
  if (grepl("^<U", type)) {                                  # text stored as 32-bit code points
    width <- as.integer(sub("<U", "", type))
    x <- matrix(readBin(con, "integer", n * width, size = 4L, endian = "little"), width)
    return(apply(x, 2, function(z) intToUtf8(z[z > 0])))
  }
  stop("unsupported numpy type: ", type)
}
float32 <- function(x) readBin(writeBin(as.numeric(x), raw(), size = 4L), "numeric", length(x), size = 4L)

# index of the stored windows of a series: rows of `store` by cell
store_index <- function(archive, dir) {
  keys <- read_npy(npz_member(archive, "keys", dir))
  firsts <- read_npy(npz_member(archive, "firsts", dir))
  offsets <- read_npy(npz_member(archive, "offsets", dir))
  data.table(window = seq_along(keys), cell = keys, first = firsts, start = offsets[-length(offsets)],
             n = diff(offsets))
}
# one row per block, one column per hour: values of `x` at base, base + 1 h, ...; missing where no window covers the hour.
# If two windows of a cell cover an hour the later one in the store is used.
gather <- function(x, index, blocks, hours) {
  out <- matrix(NA_real_, nrow(blocks), hours)
  m <- merge(index, blocks[, .(cell, block, base_utc)], by = "cell", allow.cartesian = TRUE)
  m[, shift := (base_utc - first) / 3600]
  stopifnot(all(m$shift == floor(m$shift)))
  m <- m[shift + hours > 0 & shift < n]
  setorder(m, window)
  for (h in seq_len(hours) - 1L) {
    pos <- m$shift + h
    ok <- pos >= 0 & pos < m$n
    out[cbind(m$block[ok], h + 1L)] <- x[m$start[ok] + pos[ok] + 1]
  }
  out
}
as_columns <- function(m, prefix) {
  d <- as.data.table(m)
  setnames(d, paste0(prefix, seq_len(ncol(m)) - 1L))
  d
}

# ---------------------------------------------------------------- 1. local noon of every run in UTC
s <- as.data.table(read_dta(file.path(p[["panels"]], "sessions.dta"), col_select = c("session_id", "cell_10km", "local_date")))
z <- as.data.table(read_dta(file.path(p[["panels"]], "clock_zones.dta")))
s <- merge(s, z, by = "session_id", all.x = TRUE)
stopifnot(!anyNA(s$gps_iana_zone), all(s$gps_iana_zone %in% OlsonNames()))
s[, date := if (is.character(local_date)) local_date else format(local_date, "%Y-%m-%d")]
# No zone changes its clocks at noon, so local noon always exists and is unique.
s[, noon_utc := as.numeric(as.POSIXct(paste(date, "12:00:00"), format = "%Y-%m-%d %H:%M:%S", tz = gps_iana_zone[1])),
  by = gps_iana_zone]
stopifnot(!anyNA(s$noon_utc))
s[, base_utc := floor((noon_utc - BEFORE_NOON * 3600) / 3600) * 3600]
s[, block := .GRP, by = .(cell_10km, base_utc)]
setorder(s, session_id)
write_dta(s[, .(session_id, block, noon_utc, base_utc)], file.path(work, "run_times.dta"), version = 14)
blocks <- unique(s[, .(block, cell = cell_10km, base_utc)])
setorder(blocks, block)
message(nrow(s), " runs in ", nrow(blocks), " blocks of a grid cell and a day")

# ---------------------------------------------------------------- 2. air temperature and dew point
dir <- file.path(work, "npy")
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
index <- store_index(p[["hourly"]], dir)
air <- blocks[, .(block, base_utc)]
for (v in c("t", "d")) {
  f <- npz_member(p[["hourly"]], v, dir)
  x <- read_npy(f)
  m <- gather(x, index, blocks, SPAN)
  rm(x); invisible(gc())
  file.remove(f)
  m[] <- float32(m - KELVIN32)                               # degrees C in single precision, as the store
  air <- cbind(air, as_columns(m, v))
  message("series ", v, ": ", round(100 * mean(is.finite(m)), 2), "% of the block hours")
}
for (v in names(air)) if (is.double(air[[v]])) set(air, which(!is.finite(air[[v]])), v, NA_real_)
write_dta(air, file.path(work, "hourly_air.dta"), version = 14)
rm(air, m); invisible(gc())

# ---------------------------------------------------------------- 3. wind, pressure and solar irradiance
index <- store_index(p[["wbgt"]], dir)
index[, `:=`(lat = read_npy(npz_member(p[["wbgt"]], "lat", dir)), lon = read_npy(npz_member(p[["wbgt"]], "lon", dir)))]
place <- index[, .(lat = lat[1], lon = lon[1]), by = cell]
out <- merge(blocks[, .(block, cell)], place, by = "cell", all.x = TRUE)
setorder(out, block)
out <- out[, .(block, lat, lon)]
spec <- list(w = list("ws", 100, SPAN), p = list("sp", 50, SPAN), s = list("ssrd", 40, SPAN + 1L))
for (v in names(spec)) {
  f <- npz_member(p[["wbgt"]], spec[[v]][[1]], dir)
  x <- read_npy(f)
  m <- gather(x, index, blocks, spec[[v]][[3]])
  rm(x); invisible(gc())
  file.remove(f)
  m[m == MISSING] <- NA_real_
  m[] <- float32(m / spec[[v]][[2]])
  out <- cbind(out, as_columns(m, v))
}
for (v in names(out)) if (is.double(out[[v]])) set(out, which(!is.finite(out[[v]])), v, NA_real_)
write_dta(out, file.path(work, "hourly_wbgt.dta"), version = 14)
unlink(dir, recursive = TRUE)
message("wrote run_times.dta, hourly_air.dta and hourly_wbgt.dta in ", work)
