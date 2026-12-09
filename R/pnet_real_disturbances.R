# Explicit adapters for the public extension event schemas. The union of cells
# is an aggregate per callback, not a reconstruction of C# allocations.
.pnet_check_external_directives <- function(simulation) {
  if (NROW(simulation$pending_regeneration))
    stop("Core regeneration queue is not supported by PnET; use PnET-owned ordered callbacks.",call.=FALSE)
  if (landisR::landis_deferred_regeneration(simulation))
    stop("Do not use Core deferred regeneration with PnET.",call.=FALSE)
  invisible(TRUE)
}
#' Affected cell extractor for existing disturbance extensions.
pnet_disturbance_cells <- function(type=c("fire","harvest","bda")) {
  type <- match.arg(type); force(type)
  function(before,after,events,year) {
    if (is.null(events)) return(integer())
    ids <- switch(type,
      fire={if(!is.data.frame(events$burned)||!"cell_id"%in%names(events$burned))stop("Invalid Fire burned events"); events$burned$cell_id},
      harvest={if(!is.data.frame(events)||!"cells"%in%names(events))stop("Invalid Harvest cell events"); unlist(events$cells,use.names=FALSE)},
      bda={if(!is.data.frame(events$sites)||!"cell_id"%in%names(events$sites))stop("Use one BDA agent per callback; invalid BDA event"); events$sites$cell_id})
    if (!length(ids)) return(integer())
    if(!is.numeric(ids)||any(!is.finite(ids)|ids!=trunc(ids)))stop("Invalid affected cell IDs")
    unique(as.integer(ids))
  }
}
