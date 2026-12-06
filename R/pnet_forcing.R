# Changes are applied at a boundary, persisted in the checkpoint, and do not consume RNG.
.pnet_validate_forcing_table <- function(x, template) {
  if (is.null(x)) return(template)
  if (!is.data.frame(x)||!setequal(names(x),names(template))||anyDuplicated(names(x))) stop("Invalid forcing table columns.")
  x <- x[names(template)]
  for (k in names(x)) {
    if (is.character(template[[k]])) {
      if (!is.character(x[[k]])||anyNA(x[[k]])||any(!nzchar(x[[k]]))) stop("Invalid character column: ",k)
    } else {
      if (!is.numeric(x[[k]])||any(!is.finite(x[[k]]))) stop("Invalid numeric column: ",k)
      if (is.integer(template[[k]])) {
        if (any(x[[k]]!=trunc(x[[k]])|x[[k]]<1|x[[k]]>.Machine$integer.max)) stop("Invalid integer column: ",k)
        x[[k]] <- as.integer(x[[k]])
      }
    }
  }
  x
}
pnet_update <- function(state, climate=NULL, species=NULL, defoliation=NULL, planting=NULL, exclude=NULL) {
  climate <- .pnet_validate_forcing_table(climate,data.frame(ecoregion_code=character(),year=integer(),month=integer(),tmin=double(),tmax=double(),par=double(),co2=double(),o3=double(),prec=double()))
  species <- .pnet_validate_forcing_table(species,data.frame(species=character(),parameter=character(),value=double()))
  defoliation <- .pnet_validate_forcing_table(defoliation,data.frame(row=integer(),col=integer(),species=character(),age=integer(),fraction=double()))
  planting <- .pnet_validate_forcing_table(planting,data.frame(row=integer(),col=integer(),species=character()))
  exclude <- .pnet_validate_forcing_table(exclude,data.frame(row=integer(),col=integer()))
  pnet86_forcing_native(.pnet_ptr(state,"pnet_landscape"),climate,species,defoliation,planting,exclude)
  invisible(state)
}
.pnet_apply_forcing <- function(s, forcing, simulation, year) {
  if (!is.null(forcing)) {
    z <- forcing(pnet_state(s),simulation,year)
    if (!is.list(z)||anyDuplicated(names(z))||!all(names(z)%in%c("climate","species","defoliation","planting","exclude"))||(!is.null(z)&&length(z)&&is.null(names(z)))) stop("Invalid PnET forcing callback.")
    do.call(pnet_update,c(list(state=s),z))
  }
  invisible(s)
}
.pnet_apply_establishment <- function(s, simulation) {
  d <- simulation$establishment
  if (NROW(simulation$pending_regeneration)||landisR::landis_deferred_regeneration(simulation)) stop("Core deferred serotiny/resprouting is not yet supported.")
  if (NROW(d$planting)||length(d$excluded_cells)) {
    nr <- simulation$ctx$nrow
    p <- d$planting; e <- d$excluded_cells
    pos <- function(ids) data.frame(row=as.integer((ids-1L)%%nr+1L),col=as.integer((ids-1L)%/%nr+1L))
    plants <- if(NROW(p)) cbind(pos(p$cell_id),species=as.character(p$species)) else NULL
    pnet_update(s,planting=plants,exclude=if(length(e))pos(e)else NULL)
  }
  simulation$establishment <- NULL
  simulation
}
