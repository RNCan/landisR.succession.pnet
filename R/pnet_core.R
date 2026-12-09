# Restricted coupling: the checkpoint is authoritative; Core CSR is its projection.
.pnet_core_projection <- function(state, nr, ids=NULL) {
  h <- .pnet_ptr(state, "pnet_landscape")
  if (!is.null(ids) && (!is.numeric(ids)||any(!is.finite(ids)|ids!=trunc(ids)|ids<1|ids>.Machine$integer.max)||anyDuplicated(ids)))
    stop("Invalid projection cell IDs.")
  q <- if(is.null(ids)) pnet81_projection_native(h) else pnet885_projection_cells_native(h,as.integer(ids))
  z <- q$cohorts
  q$cohorts <- data.frame(cell_id = as.integer(z$row + (z$col - 1L) * nr),
                           species = as.character(z$species), age = as.numeric(z$age),
                           biomass = as.numeric(z$biomass), stringsAsFactors = FALSE)
  q
}
.pnet_core_normalize <- function(z) {
  z <- data.frame(cell_id = as.integer(z$cell_id), species = as.character(z$species),
                  age = as.numeric(z$age), biomass = as.numeric(z$biomass), stringsAsFactors = FALSE)
  z <- z[order(z$cell_id, z$species, z$age), , drop = FALSE]
  rownames(z) <- NULL
  z
}
.pnet_core_check <- function(sim, state, strict = TRUE) {
  if (!inherits(sim$project, "landisR_landscape_project")) stop("PnET requires a shared landscape project.")
  st <- pnet107_grid_native(.pnet_ptr(state, "pnet_landscape")); m <- state$metadata; ca <- sim$project$canonical
  if (sim$year != st$time || ca$timestep != m$timestep || ca$duration != m$duration ||
      ca$cell_length != m$cell_length || sim$seed != m$seed || ca$landscape$nrow != m$nrow || ca$landscape$ncol != m$ncol ||
      !identical(as.character(ca$species$species), as.character(m$species))) stop("PnET/Core metadata mismatch.")
  sites <- st$sites; nr <- ca$landscape$nrow
  ids <- as.integer(sites$row + (sites$col - 1L)*nr)
  cells <- ca$landscape$cells
  if (!setequal(ids, sim$ctx$ids) || !all(cells$row[ids]==sites$row & cells$col[ids]==sites$col) ||
      !identical(as.character(cells$ecoregion[ids]), as.character(sites$ecoregion_code))) stop("PnET/Core grid mismatch.")
  if (strict) {
    if (!identical(sim$landis_rng,pnet88_rng_native(.pnet_ptr(state,"pnet_landscape")))) stop("Core RNG does not match the initial/current PnET state.")
    if (!.pnet108_csr_equal(sim,state)) {
      # Keep legacy audit for any mismatch or unsupported CSR ordering.
      p <- .pnet_core_projection(state,nr)
      if (!identical(.pnet_core_normalize(landisR::landis_state(sim,"cohorts")), .pnet_core_normalize(p$cohorts)))
        stop("Core cohorts do not match the initial/current PnET state.")
    }
  }
  invisible(TRUE)
}
.pnet_core_sync <- function(sim, state, projection=NULL, ids=NULL) {
  complete <- is.null(projection) && is.null(ids)
  p <- if(is.null(projection)) .pnet_core_projection(state,sim$project$canonical$landscape$nrow,ids=ids) else projection
  if(is.null(ids)) ids <- sim$ctx$ids
  # Internally generated full projections cover precisely the validated grid.
  z <- if(complete) p$cohorts else p$cohorts[p$cohorts$cell_id%in%ids,,drop=FALSE]
  if(length(ids))sim <- landisR::landis_apply_cohort_batch(sim, cohorts=z,
                                           clear_cells=ids, preserve_cohort_order=TRUE)
  sim$landis_rng <- p$rng
  sim
}
.pnet108_core_project <- function(state) {
  st <- pnet107_grid_native(.pnet_ptr(state, "pnet_landscape")); m <- state$metadata
  if (st$time != 0L) stop("Initial PnET state required; resume a coupled run instead.")
  s <- st$sites; nr <- m$nrow; nc <- m$ncol
  ids <- as.integer(s$row + (s$col-1L)*nr)
  all_ids <- seq_len(nr*nc)
  grid <- data.frame(cell_id=all_ids,row=(all_ids-1L)%%nr+1L,col=(all_ids-1L)%/%nr+1L,
                     active=all_ids %in% ids,ecoregion=NA_character_)
  grid$ecoregion[ids] <- as.character(s$ecoregion_code)
  project <- landisR::landis_build_landscape(grid,duration=m$duration,cell_length=m$cell_length,
              timestep=m$timestep,species=pnet85_species_native(.pnet_ptr(state,"pnet_landscape")),name="PnET-Succession 4.0.1")
  # Core landscape projects do not otherwise expose an ecoregion catalogue.
  # Retain the existing ecoregion labels (map codes as character strings).
  eco <- unique(as.character(grid$ecoregion[grid$active]))
  project$canonical$ecoregions <- data.frame(ecoregion=eco,map_code=as.integer(eco),active=TRUE,stringsAsFactors=FALSE)
  project
}
pnet_core_initialize <- function(state) {
  project <- .pnet108_core_project(state)
  sim <- landisR::landis_initialize(project,seed=state$metadata$seed)
  sim <- .pnet_core_sync(sim,state)
  .pnet_core_check(sim,state)
  sim
}
# Factory captures only the initial authoritative checkpoint, never a live session.
.pnet_extension_factory <- function(initial, reductions, loss, forcing=NULL, storage="raw") {
  force(storage); force(initial); force(reductions); force(loss); force(forcing)
  .pnet_arch56_lifecycle(landisR::landis_extension(type="succession",
    initialize=function(simulation) {
      s <- pnet_restore(initial); .pnet_core_check(simulation,s); .pnet_boundary_attach(initial,s,storage)
    },
    step=function(simulation,state,year) {
      s <- .pnet107_profile("restore_or_take",year,.pnet_boundary_take(state,storage)); .pnet107_profile("core_check",year,.pnet_core_check(simulation,s,strict=FALSE))
      disturbance <- .pnet107_profile("external_edits",year,.pnet_core_prepare(simulation,s,reductions,loss))
      if (year != simulation$year + s$metadata$timestep) stop("PnET/Core calendar mismatch.")
      if(!is.null(simulation$recruitment_policy)) simulation <- landisR::landis_recruitment_prepare(simulation,year)
      simulation <- .pnet107_profile("establishment",year,.pnet_apply_establishment(s,simulation))
      .pnet107_profile("forcing",year,.pnet_apply_forcing(s,forcing,simulation,year))
      .pnet_arch34_gate(s,simulation,year)
      .pnet_arch34_serotiny(s,simulation)
      phase <- .pnet107_profile("growth",year,pnet_step(s))
      if (phase$time != year) stop("PnET/Core phase mismatch.")
      updated <- .pnet107_profile("projection_sync",year,.pnet_core_sync(simulation,s))
      if (year == s$metadata$duration) pnet_finish(s)
      list(simulation=updated,state=.pnet107_profile("checkpoint",year,.pnet_boundary_commit(s,state,storage)),events=c(phase,list(external=disturbance)))
    }))
}
pnet_extension <- function(state, reductions = FALSE, loss = c(wood=0,root=0,foliage=0), forcing=NULL, storage=c("persistent","raw","file"), checkpoint_directory=NULL) {
  storage <- match.arg(storage)
  if (pnet107_time_native(.pnet_ptr(state,"pnet_landscape")) != 0L) stop("Initial PnET state required.")
  .pnet108_extension_initial(.pnet_boundary_initial(state,storage,checkpoint_directory),reductions,loss,forcing,storage)
}
.pnet108_extension_initial <- function(initial,reductions,loss,forcing,storage) {
  if (!is.null(forcing)&&!is.function(forcing)) stop("forcing must be a function or NULL.")
  if (!is.logical(reductions)||length(reductions)!=1L||is.na(reductions)) stop("reductions must be TRUE or FALSE")
  if (!is.numeric(loss)||length(loss)!=3L||!identical(names(loss),c("wood","root","foliage"))||any(!is.finite(loss)|loss<0|loss>1)) stop("loss must contain wood, root, foliage fractions in that order")
  .pnet_extension_factory(initial,reductions,loss,forcing,storage)
}

# An opt-in aggregate reduction, not a reconstruction of multiple disturbances.
.pnet_core_edits <- function(sim,state,reductions) {
  if (.pnet108_csr_equal(sim,state)) return(data.frame(row=integer(),col=integer(),species=character(),age=integer(),reduction=integer()))
  nr <- sim$project$canonical$landscape$nrow
  old <- .pnet_core_projection(state,nr)$cohorts
  cur <- .pnet_core_normalize(landisR::landis_state(sim,"cohorts"))
  key <- function(z) paste(z$cell_id,z$species,z$age,sep="\r")
  if (anyDuplicated(key(old))||anyDuplicated(key(cur))) stop("Duplicate cohort key")
  at <- match(key(cur),key(old))
  if (anyNA(at)||any(!is.finite(cur$biomass)|cur$biomass<=0|cur$biomass!=floor(cur$biomass))||any(cur$biomass>old$biomass[at])) stop("External cohort insertion, increase or noninteger biomass is unsupported")
  rem <- numeric(nrow(old)); rem[at] <- cur$biomass
  d <- old$biomass-rem; changed <- d>0
  if (any(changed)&&!reductions) stop("External reductions require pnet_extension(reductions=TRUE)")
  edits <- data.frame(row=as.integer((old$cell_id[changed]-1L)%%nr+1L),col=as.integer((old$cell_id[changed]-1L)%/%nr+1L),species=old$species[changed],age=as.integer(old$age[changed]),reduction=as.integer(d[changed]))
  edits
}
.pnet_core_prepare <- function(sim,state,reductions,loss) {
  .pnet_check_external_directives(sim)
  edits <- if (.pnet108_csr_equal(sim,state)) data.frame(row=integer(),col=integer(),species=character(),age=integer(),reduction=integer()) else .pnet_core_edits(sim,state,reductions)
  r <- sim$landis_rng
  if (!is.list(r)||!is.character(r$state)||length(r$state)!=1L||!is.numeric(r$offset)||length(r$offset)!=1L) stop("Invalid Core RNG")
  pnet82_prepare_native(.pnet_ptr(state,"pnet_landscape"),r$state,r$offset,edits,unname(loss))
}

.pnet108_csr_equal <- function(sim,state) {
  pnet108_csr_equal_native(.pnet_ptr(state,"pnet_landscape"),landisR::landis_csr(sim))
}
