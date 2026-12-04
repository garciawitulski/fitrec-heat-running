# Timezone boundary data: timezone-boundary-builder 2026d (ODbL).
# This is the upstream vintage in timezonefinder-data 3.2026.4 used by the study.
# Geographic polygon lookup is planar, as in the original point-in-polygon
# implementation. Historical UTC offsets are obtained separately from IANA.
source_timezone_lookup <- function(workspace,download=TRUE) {
  if(!requireNamespace("sf",quietly=TRUE))stop("Install the native R package sf")
  folder <- file.path(workspace,"data/external/timezones")
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  archive <- file.path(folder,"timezones-with-oceans-2026d.shapefile.zip")
  url <- "https://github.com/evansiroky/timezone-boundary-builder/releases/download/2026d/timezones-with-oceans.shapefile.zip"
  if(!file.exists(archive)) {
    if(!download)stop("Timezone-boundary-builder 2026d archive is missing")
    partial <- paste0(archive,".partial")
    utils::download.file(url,partial,mode="wb",method="libcurl")
    if(!file.rename(partial,archive))stop("Unable to install timezone boundaries")
  }
  expected <- "5d85e7343f6c4d0a5e9373b0ea220019cb4ee3983e25b02b2c811d9d1a773bdf"
  if(digest::digest(file=archive,algo="sha256")!=expected)stop("Timezone boundary archive SHA-256 differs from release 2026d")
  extracted <- file.path(folder,"2026d")
  if(!length(list.files(extracted,pattern="[.]shp$",recursive=TRUE))) {
    dir.create(extracted,recursive=TRUE,showWarnings=FALSE)
    members <- utils::unzip(archive,list=TRUE)$Name
    if(any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$))",members)))stop("Unsafe timezone archive member")
    utils::unzip(archive,exdir=extracted)
  }
  shp <- list.files(extracted,pattern="[.]shp$",recursive=TRUE,full.names=TRUE)
  if(length(shp)!=1L)stop("Expected one timezone shapefile")
  component_hashes <- c(dbf="33f03eb556d951c41cb202725a7402ac78c3296904110e3675f9c5f8191998cd",
    prj="a02a27b1d1982c8516d83398e85a3c8b1aef1713c13ef4d84d7bde17430c07c4",
    shp="b668c8ce6240bb3fbd5063f84312473ecb92fa75be2dba346cbc8095e04ad19d",
    shx="dcd5f85bbe94d935ed858841e04e01a14a67a8939965526c2040c4049a81ec47")
  for(extension in names(component_hashes)) {
    component <- sub("[.]shp$",paste0(".",extension),shp)
    if(!file.exists(component)||digest::digest(file=component,algo="sha256")!=component_hashes[[extension]])
      stop("Extracted timezone component differs from the verified archive: ",extension)
  }
  zones <- sf::st_read(shp,quiet=TRUE)
  if(!"tzid" %in% names(zones))stop("Timezone boundary schema changed")
  # Discard the CRS only for the planar predicate; neither coordinates nor the
  # boundary shapes are transformed or rounded.
  geometry <- sf::st_set_crs(sf::st_geometry(zones),NA)
  provenance <- list(provider="timezone-boundary-builder",release="2026d",url=url,
    sha256=digest::digest(file=archive,algo="sha256"),license="Open Database License (ODbL)",
    components=as.list(component_hashes),
    predicate="planar point-in-polygon; GPS median coordinates unchanged")
  jsonlite::write_json(provenance,file.path(folder,"provenance.json"),pretty=TRUE,auto_unbox=TRUE)
  function(latitude,longitude) {
    out <- rep(NA_character_,length(latitude))
    good <- is.finite(latitude)&is.finite(longitude)&abs(latitude)<=90&abs(longitude)<=180
    points <- sf::st_as_sf(data.frame(x=longitude[good],y=latitude[good]),coords=c("x","y"),crs=NA)
    match <- sf::st_intersects(points,geometry,sparse=TRUE)
    out[good] <- vapply(match,function(i) {
      names <- as.character(zones$tzid[i])
      if(!length(names))return(NA_character_)
      if(length(names)==1L)return(names)
      # The upstream Shanghai polygon also covers Urumqi. The original
      # timezonefinder 9 lookup tests the Urumqi candidate first in this
      # overlap. Preserve that existing rule independently of sf row order.
      if(setequal(names,c("Asia/Shanghai","Asia/Urumqi")))return("Asia/Urumqi")
      stop("Unrecognised overlapping timezone polygons: ",paste(names,collapse=", "))
    },character(1L))
    out
  }
}
