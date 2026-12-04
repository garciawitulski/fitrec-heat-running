# Native R readers for the immutable UC San Diego FitRec release.
# No expression in the source text is evaluated. Unrecognised literal syntax fails.
source_parse_record <- function(line) {
  if (!grepl('["\\\\]', line, perl = TRUE)) {
    # The common release format has single-quoted strings and no escapes.
    # Translate literal keywords outside strings in the native regex engine;
    # the skip branch preserves quoted words such as 'None' verbatim.
    json <- chartr("'", '"', line)
    json <- gsub('"[^"\\\\]*"(*SKIP)(*F)|\\bNone\\b', "null", json, perl = TRUE)
    json <- gsub('"[^"\\\\]*"(*SKIP)(*F)|\\bTrue\\b', "true", json, perl = TRUE)
    json <- gsub('"[^"\\\\]*"(*SKIP)(*F)|\\bFalse\\b', "false", json, perl = TRUE)
    out <- jsonlite::fromJSON(json, simplifyVector = TRUE)
  } else {
    out <- tryCatch(jsonlite::fromJSON(line, simplifyVector = TRUE), error = function(e) NULL)
    if (is.null(out)) {
      pattern <- "'(?:[^'\\\\]|\\\\.)*'|\"(?:[^\"\\\\]|\\\\.)*\"|\\b(?:None|True|False)\\b"
      pos <- gregexpr(pattern, line, perl = TRUE)[[1L]]
      if (pos[1L] < 0L) stop("Unsupported FitRec literal")
      len <- attr(pos, "match.length")
      tokens <- substring(line, pos, pos + len - 1L)
      replacement <- vapply(tokens, function(token) {
        if (token %in% c("None", "True", "False")) return(c(None = "null", True = "true", False = "false")[[token]])
        if (substr(token, 1L, 1L) == '"') return(token)
        value <- substr(token, 2L, nchar(token) - 1L)
        # Python's single-quoted literals may escape apostrophes. All other
        # escapes in this release are JSON-compatible; reject anything else.
        value <- gsub("\\\\'", "'", value, perl = TRUE)
        value <- gsub('"', '\\"', value, fixed = TRUE)
        paste0('"', value, '"')
      }, character(1L), USE.NAMES = FALSE)
      pieces <- character(2L * length(pos) + 1L)
      previous <- 1L
      for (i in seq_along(pos)) {
        pieces[2L * i - 1L] <- if (pos[i] > previous) substr(line, previous, pos[i] - 1L) else ""
        pieces[2L * i] <- replacement[i]
        previous <- pos[i] + len[i]
      }
      pieces[length(pieces)] <- if (previous <= nchar(line)) substr(line, previous, nchar(line)) else ""
      out <- jsonlite::fromJSON(paste0(pieces, collapse = ""), simplifyVector = TRUE)
    }
  }
  if (!is.list(out) || is.null(names(out))) stop("Expected a dictionary record")
  out
}

source_number <- function(x) {
  if (is.null(x)) return(numeric())
  if (is.list(x) && any(lengths(x) > 1L)) return(numeric())
  value <- suppressWarnings(as.numeric(x))
  if (length(x) && any(is.na(value) & !is.na(x))) return(numeric())
  value
}

source_identifier <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)
source_scalar <- function(x) if (is.numeric(x) && length(x) == 1L && is.finite(x)) as.numeric(x) else NA_real_

source_iso_epoch <- function(x) {
  if (!is.character(x)) return(rep(NA_real_, length(x)))
  valid <- grepl("(Z|[+-][0-9]{2}:[0-9]{2})$", x)
  out <- rep(NA_real_, length(x))
  standard <- valid & grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}([.][0-9]+)?Z$", x)
  if (any(standard)) {
    value <- x[standard]
    # Grouped calendar-date conversion avoids reparsing the same date for
    # every point. Fractional seconds and the explicit UTC anchor are retained.
    dates <- substr(value, 1L, 10L)
    unique_dates <- unique(dates)
    midnight <- as.numeric(as.Date(unique_dates, format = "%Y-%m-%d")) * 86400
    hh <- suppressWarnings(as.numeric(substr(value, 12L, 13L)))
    mm <- suppressWarnings(as.numeric(substr(value, 15L, 16L)))
    ss <- suppressWarnings(as.numeric(substr(value, 18L, nchar(value) - 1L)))
    good <- hh >= 0 & hh < 24 & mm >= 0 & mm < 60 & ss >= 0 & ss < 60
    computed <- midnight[match(dates, unique_dates)] + hh * 3600 + mm * 60 + ss
    computed[!good] <- NA_real_
    out[standard] <- computed
  }
  other <- valid & !standard
  if (any(other)) {
    value <- sub("Z$", "+0000", x[other])
    value <- sub("([+-][0-9]{2}):([0-9]{2})$", "\\1\\2", value)
    out[other] <- as.numeric(as.POSIXct(strptime(value, "%Y-%m-%dT%H:%M:%OS%z", tz = "UTC")))
  }
  out
}

source_timing <- function(value) {
  x <- source_iso_epoch(value)
  n <- length(value)
  first <- if (n) x[1L] else NA_real_
  last <- if (n) x[n] else NA_real_
  delta <- diff(x)
  list(timestamp_n = n, start_utc = first, last_utc = last,
       time_span_seconds = last - first,
       timestamp_parse_failures = sum(!is.finite(x)), timestamp_valid_n = sum(is.finite(x)),
       timestamp_decreases = sum(delta < 0, na.rm = TRUE),
       timestamp_adjacent_duplicates = sum(delta == 0, na.rm = TRUE),
       timestamp_first_year = if (is.finite(first)) as.integer(format(as.POSIXct(first, origin = "1970-01-01", tz = "UTC"), "%Y")) else NA_integer_,
       timestamps = x)
}

source_pseudonym <- function(value, kind, secret) {
  if (!source_identifier(value)) return(NA_character_)
  digest::hmac(secret, paste0(kind, ":", format(value, scientific = FALSE, trim = TRUE)), algo = "sha256", serialize = FALSE)
}

source_stream <- function(path, callback, chunk_size = 1000L) {
  con <- gzfile(path, "rt", encoding = "UTF-8")
  on.exit(close(con))
  total <- 0L
  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    parsed <- lapply(lines, source_parse_record)
    callback(parsed, total + seq_along(parsed))
    total <- total + length(parsed)
    if (total %% 10000L == 0L) message("Read ", total, " records from ", basename(path))
  }
  total
}
