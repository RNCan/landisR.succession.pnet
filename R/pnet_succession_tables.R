# The table bridge is deliberately textual: use the exact qualified reader and
# spinup rather than a second implementation of PnET parameter defaults.
.pnet_tokens <- function(x, label) {
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x)) x <- tolower(as.character(x))
  if (is.numeric(x)) {
    if (any(!is.finite(x))) stop("Non-finite value in ", label)
    x <- format(x, digits=17L, scientific=FALSE, trim=TRUE, decimal.mark=".", big.mark="")
  }
  if (!is.character(x) || anyNA(x) || any(!nzchar(x)) || any(grepl("[[:space:]<>\"]", x)))
    stop("Expected non-empty single-token values in ", label)
  x
}
.pnet_input_table <- function(x, required, label, exact=FALSE) {
  if (!is.data.frame(x) || anyDuplicated(tolower(names(x))) || !all(required %in% names(x)) ||
      (exact && !setequal(names(x), required))) stop("Invalid columns: ", label)
  x <- x[c(required, setdiff(names(x),required))]
  for (k in names(x)) .pnet_tokens(x[[k]], paste(label,k))
  x
}
.pnet_int <- function(x, lo, hi, label) {
  if (!is.numeric(x) || any(!is.finite(x) | x != trunc(x) | x < lo | x > hi))
    stop("Invalid integer values: ", label)
  as.integer(x)
}
.pnet_write_table <- function(x, file, header=TRUE) {
  z <- lapply(names(x), function(k) .pnet_tokens(x[[k]],k))
  rows <- if (nrow(x)) do.call(paste,c(z,sep="\t")) else character()
  writeLines(c(if(header) paste(.pnet_tokens(names(x),"column names"),collapse="\t"), rows),file,useBytes=TRUE)
}
.pnet_write_kv <- function(x,file) {
  if (!length(x)) { writeLines(character(),file); return(invisible(NULL)) }
  if (!(is.atomic(x)||is.list(x)) || is.null(names(x)) || anyDuplicated(tolower(names(x))) ||
      !all(lengths(as.list(x))==1L)) stop("Expected uniquely named scalar parameters.")
  values <- vapply(as.list(x),function(z).pnet_tokens(z,"parameter"),character(1L))
  writeLines(paste(.pnet_tokens(names(x),"parameter names"),values,sep="\t"),file,useBytes=TRUE)
}
# HEAD74 is retained byte-for-byte for historical-sized maps. PNET32 is
# a private, little-endian bridge, not a LANDIS-II GIS interchange format.
.pnet_write_gis <- function(values,nr,nc,file) {
  values <- .pnet_int(values,0,.Machine$integer.max,"map code")
  stopifnot(as.double(nr)*nc==length(values),nr>0,nc>0)
  wide <- any(values>255L)
  h <- raw(128L); h[1:6] <- charToRaw(if(wide) "PNET32" else "HEAD74")
  h[9:12] <- writeBin(if(wide) 4L else 1L,raw(),size=4L,endian="little")
  h[17:20] <- writeBin(as.integer(nc),raw(),size=4L,endian="little")
  h[21:24] <- writeBin(as.integer(nr),raw(),size=4L,endian="little")
  con <- base::file(file,"wb"); on.exit(close(con),add=TRUE)
  writeBin(h,con)
  if(wide) writeBin(values,con,size=4L,endian="little") else writeBin(as.raw(values),con)
}
.pnet_write_tables <- function(project,tables,seed,path) {
  if (!inherits(project,"landisR_landscape_project")) stop("Use landis_build_landscape() or landis_read().")
  req <- c("start_year","latitude","seeding_algorithm","generic",
           "pnet_species","pnet_ecoregions","soils","climate","communities","community_map")
  if (!is.list(tables)||anyDuplicated(names(tables))||!all(req%in%names(tables))||
      !all(names(tables)%in%c(req,"generic_defaults","cohort_bin_size","output_sites"))) stop("Invalid PnET tables list; see help.")
  scalar <- function(x) if(length(x)!=1L) stop("Expected scalar parameter.") else x
  seed <- .pnet_int(scalar(seed),0,.Machine$integer.max,"seed")
  yr <- .pnet_int(scalar(tables$start_year),1,9999,"start_year")
  lat <- scalar(tables$latitude)
  if (!is.numeric(lat)||!is.finite(lat)||abs(lat)>90) stop("Invalid latitude.")
  mode <- match.arg(scalar(tables$seeding_algorithm),c("WardSeedDispersal","NoDispersal","UniversalDispersal"))
  ca <- project$canonical; g <- ca$landscape; cells <- g$cells
  if(yr+ca$duration>10000) stop("Calendar exceeds native scope.")
  eco <- .pnet_project_codes(project)
  codes <- suppressWarnings(as.numeric(eco))
  codes <- .pnet_int(codes,0,.Machine$integer.max,"active ecoregion codes")
  if(any(as.character(codes)!=eco)) stop("Active ecoregion labels must be canonical decimal map codes 0..2147483647.")
  if (0L %in% codes && any(!cells$active)) stop("Code zero is reserved for inactive cells when present.")
  ecodes <- sort(unique(codes)); labels <- as.character(ecodes)
  spcols <- c("species","longevity","maturity","shade_tolerance","fire_tolerance","effective_seed_distance",
              "max_seed_distance","vegetative_probability","min_sprout_age","max_sprout_age","post_fire_regeneration")
  sp <- .pnet_input_table(ca$species,spcols,"species")[spcols]
  for(k in spcols[c(2:7,9:10)]) sp[[k]] <- .pnet_int(sp[[k]],0,.Machine$integer.max,k)
  if(!is.numeric(sp$vegetative_probability)||any(!is.finite(sp$vegetative_probability)|sp$vegetative_probability<0|sp$vegetative_probability>1)) stop("Invalid vegetative reproduction.")
  if(!nrow(sp)||anyDuplicated(sp$species))stop("Unique species required.")
  ps <- .pnet_input_table(tables$pnet_species,"species","pnet_species")
  if(anyDuplicated(ps$species)||!setequal(ps$species,sp$species))stop("PnET species catalogue mismatch.")
  pe <- .pnet_input_table(tables$pnet_ecoregions,c("ecoregion","SoilType"),"pnet_ecoregions")
  if(is.numeric(pe$ecoregion)) pe$ecoregion <- as.character(.pnet_int(pe$ecoregion,0,.Machine$integer.max,"PnET ecoregion code"))
  if(anyDuplicated(pe$ecoregion)||!setequal(as.character(pe$ecoregion),labels)||any(tolower(names(pe))=="climatefilename"))stop("PnET ecoregion catalogue mismatch or supplied ClimateFileName.")
  soils <- .pnet_input_table(tables$soils,c("SoilType","Sand","clay","pctOM","densFactor"),"soils")
  if(anyDuplicated(soils$SoilType)||!all(pe$SoilType%in%soils$SoilType))stop("Soil catalogue mismatch.")
  cl <- tables$climate
  if(!is.list(cl)||anyDuplicated(names(cl))||!setequal(names(cl),labels))stop("Climate must be a named list by ecoregion code.")
  cm <- .pnet_input_table(tables$community_map,c("cell_id","community_code"),"community_map",TRUE)
  cm$cell_id <- .pnet_int(cm$cell_id,1,nrow(cells),"community cell_id")
  cm$community_code <- .pnet_int(cm$community_code,0,.Machine$integer.max,"community code")
  if(anyDuplicated(cm$cell_id)||!setequal(cm$cell_id,g$ids))stop("Supply exactly one community code per active cell.")
  co <- .pnet_input_table(tables$communities,c("community_code","species","age"),"communities",TRUE)
  co$community_code <- .pnet_int(co$community_code,0,.Machine$integer.max,"community code")
  co$age <- .pnet_int(co$age,1,min(65535L,yr),"cohort age")
  if(!all(co$species%in%sp$species)||!all(co$community_code%in%cm$community_code)||anyDuplicated(co))stop("Unknown or duplicate initial cohort.")
  sc <- file.path(path,"scenario"); df <- file.path(path,"defaults");dir.create(sc);dir.create(df)
  file <- function(n)file.path(sc,n)
  eco_name <- if(any(codes>255L)) "ecoregions.pnet32" else "ecoregions.gis"
  comm_name <- if(any(cm$community_code>255L)) "initial-communities.pnet32" else "initial-communities.gis"
  .pnet_write_kv(list(Duration=ca$duration,Species="species.txt",Ecoregions="ecoregions.txt",EcoregionsMap=eco_name,CellLength=ca$cell_length,RandomNumberSeed=seed),file("scenario.txt"))
  su <- list(Timestep=ca$timestep,StartYear=yr,SeedingAlgorithm=mode,Latitude=lat,
             InitialCommunities="initial-communities.txt",InitialCommunitiesMap=comm_name,
             PnETGenericParameters="GenericPnETParameters.txt",PnETSpeciesParameters="PnETSpeciesParameters.txt",EcoregionParameters="EcoregionParameters.txt")
  if(!is.null(tables$cohort_bin_size))su$CohortBinSize <- .pnet_int(scalar(tables$cohort_bin_size),ca$timestep,65535,"cohort_bin_size")
  if(!is.null(tables$output_sites)) {
    os <- .pnet_input_table(tables$output_sites,c("site","row","col"),"output_sites",TRUE)
    os$row <- .pnet_int(os$row,1,g$nrow,"output row"); os$col <- .pnet_int(os$col,1,g$ncol,"output column")
    if(!nrow(os)) stop("Omit output_sites instead of supplying an empty table.")
    if(anyDuplicated(os$site)||!all((os$row+(os$col-1L)*g$nrow)%in%g$ids))stop("Invalid output sites.")
    names(os) <- c("PnEToutputsites","Row","Column"); .pnet_write_table(os,file("PnEToutputsites.txt"));su$PnEToutputsites <- "PnEToutputsites.txt"
  }
  .pnet_write_kv(su,file("PnET-succession.txt"))
  defaults <- tables$generic_defaults
  if (is.null(defaults)) defaults <- pnet_succession_defaults()
  .pnet_write_kv(defaults,file.path(df,"1_PnETGenericDefaultParameters.txt"))
  .pnet_write_kv(tables$generic,file("GenericPnETParameters.txt"))
  .pnet_write_table(soils,file.path(df,"2_SaxtonAndRawlsParameters.txt"))
  .pnet_write_table(sp,file("species.txt"),FALSE)
  writeLines(paste("yes",ecodes,paste0("eco",ecodes)),file("ecoregions.txt"))
  .pnet_write_table(ps,file("PnETSpeciesParameters.txt"))
  pe$ecoregion <- paste0("eco",pe$ecoregion); pe$ClimateFileName <- paste0("climate_",sub("^eco","",pe$ecoregion),".txt")
  .pnet_write_table(pe,file("EcoregionParameters.txt"))
  for(k in labels) {
    x <- .pnet_input_table(cl[[k]],c("Year","Month","Tmax","Tmin","PAR","Prec","CO2"),paste("climate",k))
    if(!all(names(x)%in%c("Year","Month","Tmax","Tmin","PAR","Prec","CO2","O3")))stop("Unknown climate columns.")
    x$Month <- .pnet_int(x$Month,1,12,"Month")
    if(!all(grepl("^[0-9]{1,4}(-[0-9]{1,4})?$",as.character(x$Year))))stop("Invalid climate year or range.")
    .pnet_write_table(x,file(paste0("climate_",k,".txt")))
  }
  eco_map <- integer(nrow(cells));eco_map[cells$active] <- codes
  comm_map <- integer(nrow(cells));comm_map[cm$cell_id] <- cm$community_code
  ix <- order(cells$row,cells$col)
  .pnet_write_gis(eco_map[ix],g$nrow,g$ncol,file(eco_name))
  .pnet_write_gis(comm_map[ix],g$nrow,g$ncol,file(comm_name))
  # Build all rows in one ordered pass (no repeated scans by community).
  keys <- sort(unique(cm$community_code))
  headers <- paste("MapCode", keys)
  codes_out <- c(keys,co$community_code)
  lines <- c(headers,if(nrow(co)) paste(co$species,co$age) else character())
  lines <- lines[order(codes_out,seq_along(codes_out),method="radix")]
  writeLines(lines,file("initial-communities.txt"))
  invisible(path)
}
