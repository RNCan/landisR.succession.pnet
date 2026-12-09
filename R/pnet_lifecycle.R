# Boundary edits on the complete run. Always restore a private session; never
# consume the live cache of another branch. Existing disturbance semantics
# transfer removed material to dead pools (loss fractions zero), without
# spontaneous regeneration or a time step. The native CSR is authoritative.
.pnet_arch56_lifecycle <- function(e) {
  landisR::landis_extension_lifecycle(e,
    persistence=list(package="landisR.succession.pnet",save="pnet_succession_save",load="pnet_succession_load"),
    apply_update=.pnet_arch56_apply,inspect=.pnet_arch56_inspect,update=.pnet_arch56_parameters)
}
.pnet_arch56_inspect <- function(run,id) pnet_succession_state(run,extension=id)
.pnet_arch56_commit <- function(run,id,s) {
  z <- run$extension_states[[id]]
  old <- .pnet_succession_checkpoint(run,id)
  ck <- if(inherits(old,"pnet_checkpoint")) pnet_checkpoint(s) else .pnet_boundary_initial(s,"persistent",NULL)
  if(inherits(z,c("pnet_checkpoint","pnet_file_checkpoint"))) z <- ck else z$checkpoint <- ck
  run$extension_states[[id]] <- z
  run
}
.pnet_arch56_apply <- function(run,update,id) {
  before <- run$simulation
  s <- pnet_restore(.pnet_succession_checkpoint(run,id))
  .pnet_core_check(before,s)
  target <- landisR::landis_apply(before,update)
  if(!identical(before$project,target$project)) stop("Use the receiver's parameter-update hook for PnET.")
  edits <- .pnet_core_edits(target,s,TRUE)
  if(!nrow(edits)) {run$simulation <- target;return(run)}
  if(before$year>=before$project$canonical$duration) stop("Cannot edit a finished PnET session.")
  r <- before$landis_rng
  pnet82_prepare_native(.pnet_ptr(s,"pnet_landscape"),r$state,r$offset,edits,c(0,0,0))
  target <- .pnet_core_sync(target,s)
  if(!identical(r,target$landis_rng)) stop("Unexpected RNG change in boundary edit.")
  .pnet_core_check(target,s)
  run$simulation <- target
  .pnet_arch56_commit(run,id,s)
}
# Only the already supported persistent native parameters. Transient planting,
# defoliation and exclusions remain forcing/Harvest operations, not boundary edits.
.pnet_arch56_parameters <- function(run,id,climate=NULL,species=NULL) {
  if(is.null(climate)&&is.null(species)) return(run)
  s <- pnet_restore(.pnet_succession_checkpoint(run,id));.pnet_core_check(run$simulation,s)
  pnet_update(s,climate=climate,species=species)
  .pnet_core_check(run$simulation,s)
  .pnet_arch56_commit(run,id,s)
}
