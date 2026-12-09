# Ordered disturbances run inside the external succession extension, so each
# disturbance sees the projection of the updated authoritative PnET state.
# The previous boundary checkpoint remains the restart unit.
.pnet_loss <- function(x, keys) {
  if (!is.numeric(x)||!identical(names(x),keys)||any(!is.finite(x)|x<0|x>1))
    stop("Invalid loss fractions; use named fractions in the documented order.")
  x
}
pnet_disturbance <- function(extension, loss=c(wood=0,root=0,foliage=0),
                             dead_loss=c(woody=0,litter=0),
                             mode=c("site","biomass","age_only"), affected=NULL, loss_by_site=NULL, callbacks=NULL, regeneration=TRUE) {
  mode <- match.arg(mode)
  if (!inherits(extension,"landisR_extension")||!identical(extension$type,"disturbance")||
      !identical(extension$phase,"before_succession")) stop("A disturbance landis_extension is required.")
  loss <- .pnet_loss(loss,c("wood","root","foliage"))
  dead_loss <- .pnet_loss(dead_loss,c("woody","litter"))
  if (!is.null(affected)&&!is.function(affected)) stop("affected must be a function or NULL.")
  if (mode=="biomass"&&is.null(affected)&&is.null(callbacks)) stop("Biomass mode requires all visited cells, including zero-reduction cells.")
  if (!is.null(loss_by_site)&&!is.function(loss_by_site)) stop("loss_by_site must be a function or NULL.")
  if (!is.null(callbacks)&&!is.function(callbacks)) stop("callbacks must be a function or NULL.")
  if (!is.logical(regeneration)||length(regeneration)!=1L||is.na(regeneration)) stop("Invalid regeneration flag.")
  structure(list(callbacks=callbacks,regeneration=regeneration,extension=extension,loss=loss,dead_loss=dead_loss,mode=mode,affected=affected,loss_by_site=loss_by_site),class="pnet_disturbance")
}
# Verify the full encoded stream, not just an offset. No native session is
# advanced here: its checkpoint must remain at a completed phase boundary.
.pnet_prepare_rng <- function(before, after) {
  if (!is.list(after) || !identical(names(after), c("state", "offset")) ||
      !is.character(after$state) || length(after$state)!=1L || is.na(after$state) ||
      !is.numeric(after$offset) || length(after$offset)!=1L || !is.finite(after$offset) ||
      after$offset!=trunc(after$offset)) stop("Invalid prepared disturbance RNG.")
  n <- after$offset-before$offset
  if (n<0 || n>.Machine$integer.max) stop("Invalid preparation RNG advance.")
  expected <- pnet82_advance_rng_native(before$state,before$offset,as.integer(n))
  if (!identical(expected,after)) stop("Prepared RNG is not a continuation.")
  after
}
.pnet_ordered_initialize <- function(initial, disturbances, simulation) {
  extensions <- lapply(disturbances,`[[`,"extension")
  native <- names(disturbances)[vapply(disturbances,function(d)!is.null(d$native_type),logical(1L))]
  z <- landisR::landis_prepare_disturbances(extensions,simulation,native,.pnet_prepare_rng)
  out <- list(checkpoint=initial,disturbances=z$states)
  if(!is.null(z$pending_rng)) out$pending_rng <- z$pending_rng
  out
}
# Reactivation is explicit, before this step's disturbances. A fresh exclusion
# in the same step therefore takes precedence. Do not alter transient forcing.
.pnet_enable_establishment <- function(state, simulation, year, enable_establishment) {
  if (is.null(enable_establishment)) return(state)
  ids <- enable_establishment(simulation, year)
  if (!is.numeric(ids) || any(!is.finite(ids) | ids != trunc(ids)) ||
      anyDuplicated(ids) || !all(ids %in% simulation$ctx$ids))
    stop("Invalid establishment reactivation cell IDs.")
  if (length(ids) && length(state$harvest_excluded))
    state$harvest_excluded <- as.integer(setdiff(state$harvest_excluded, ids))
  state
}
# Receiver-specific biology and legacy rules; Core owns the ordered dispatch.
.pnet_ordered_receive <- function(d, s, before, extension_state, state, year, id) {
  simulation <- before
  nr <- before$project$canonical$landscape$nrow
  if (!is.null(d$native_type)) {
    z <- .pnet_native_run(d,s,before,extension_state,year,id)
    simulation <- z$simulation
    if (identical(d$native_type,"fire")) {
      traits <- .pnet_arch34_serotiny_traits(before)
      if (!is.null(traits) && isTRUE(d$regeneration)) {
        burned <- z$event$events$burned
        if(!is.data.frame(burned)||!all(c("cell_id","severity")%in%names(burned))) stop("Fire producer must report burned cells for explicit serotiny.")
        sources <- landisR::landis_serotiny_sources(before,burned$cell_id[burned$severity>0],traits)
        state$serotiny_sources <- unique(rbind(state$serotiny_sources,sources))
      }
    }
    if (identical(d$native_type,"harvest")) {
      e <- z$event$events$establishment_excluded
      ids <- as.integer(unlist(e,use.names=FALSE))
      if (anyNA(ids) || !all(ids %in% simulation$ctx$ids))
        stop("Invalid native Harvest exclusion cells.")
      if (length(ids)) state$harvest_excluded <- sort(unique(c(state$harvest_excluded,ids)))
    }
    return(list(simulation=simulation,state=z$state,receiver_state=state,event=z$event))
  }
  producer <- attr(d$extension,"landis_disturbance_producer",exact=TRUE)
  if(!is.null(.pnet_arch34_serotiny_traits(before)) && (identical(id,"fire") || identical(producer$kind,"fire")))
    stop("Explicit PnET serotiny requires the native Fire adapter.")
  result <- d$extension$step(before,extension_state,year)
  if (!is.list(result)||!all(c("simulation","state")%in%names(result))) stop("Invalid disturbance result: ",id)
  after <- result$simulation
  if (!inherits(after,"landisR_simulation")||!identical(after$format,before$format)||
      !identical(after$project,before$project)||!identical(after$ctx$ids,before$ctx$ids)||
      !identical(after$ctx$nrow,before$ctx$nrow)||!identical(after$ctx$ncol,before$ctx$ncol)) stop("Disturbance changed project or grid: ",id)
  .pnet_core_check(after,s,strict=FALSE)
  .pnet_check_external_directives(after)
  edits <- .pnet_core_edits(after,s,TRUE)
  rng_before <- pnet88_rng_native(.pnet_ptr(s,"pnet_landscape"))$offset
  if (is.null(d$callbacks)) {
  changed <- unique(as.integer(edits$row+(edits$col-1L)*nr))
  ids <- if(is.null(d$affected)) changed else d$affected(before,after,result$events,year)
  if (!is.numeric(ids)||any(!is.finite(ids)|ids!=trunc(ids))||anyDuplicated(ids)||
      !all(ids%in%before$ctx$ids)||!all(changed%in%ids)) stop("Invalid or incomplete affected cells: ",id)
  ids <- as.integer(ids)
  affected <- data.frame(row=as.integer((ids-1L)%%nr+1L),col=as.integer((ids-1L)%/%nr+1L),
                         woody=rep(unname(d$dead_loss["woody"]),length(ids)),litter=rep(unname(d$dead_loss["litter"]),length(ids)))
  if (!is.null(d$loss_by_site)) {
    l <- .pnet_validate_forcing_table(d$loss_by_site(before,after,result$events,year,ids),
           data.frame(cell_id=integer(),wood=double(),root=double(),foliage=double(),woody=double(),litter=double()))
    if(anyDuplicated(l$cell_id)||!setequal(l$cell_id,ids)||any(as.matrix(l[-1L])<0|as.matrix(l[-1L])>1)) stop("Invalid site-specific losses: ",id)
    for(k in names(l)[-1L]) affected[[k]] <- l[[k]][match(ids,l$cell_id)]
  }
  r <- after$landis_rng
  if (!is.list(r)||!is.character(r$state)||length(r$state)!=1L||!is.numeric(r$offset)||length(r$offset)!=1L) stop("Invalid Core RNG")
  report <- pnet84_prepare_native(.pnet_ptr(s,"pnet_landscape"),r$state,r$offset,edits,unname(d$loss),affected,match(d$mode,c("site","biomass","age_only")))
  } else {
    report <- pnet_apply_callbacks(s,d$callbacks(before,after,result$events,year),rng=after$landis_rng,regeneration=d$regeneration,observe=FALSE)
  }
  # Native rounding is authoritative; log any difference to the requested CSR target.
  requested <- .pnet_core_normalize(landisR::landis_state(after,"cohorts"))
  native_projection <- .pnet_core_projection(s,nr)
  projected <- .pnet_core_normalize(native_projection$cohorts)
  key <- function(z)paste(z$cell_id,z$species,z$age,sep="\r")
  if (!identical(key(requested),key(projected))) stop("Unexpected cohort identities after disturbance: ",id)
  delta <- projected$biomass-requested$biomass
  report$rounding_n <- sum(delta!=0);report$rounding_delta <- sum(delta)
  report$rng_before <- rng_before
  report$rng_after <- after$landis_rng$offset
  report$requested_removed_density <- sum(edits$reduction)
  report$requested_removed_Mg <- report$requested_removed_density*before$project$canonical$cell_length^2/1e6
  simulation <- .pnet_core_sync(after,s,projection=native_projection)
  .pnet_core_check(simulation,s)
  list(simulation=simulation,state=result$state,receiver_state=state,
       event=list(report=report,events=result$events))
}

.pnet_ordered_factory <- function(initial, disturbances, forcing=NULL, enable_establishment=NULL, storage="raw") {
  force(storage);force(initial);force(disturbances);force(forcing);force(enable_establishment)
  .pnet_arch72_nested(.pnet_arch56_lifecycle(landisR::landis_succession_receiver(landisR::landis_extension(type="succession",
    initialize=function(simulation) {
      s <- pnet_restore(initial); .pnet_core_check(simulation,s); .pnet_check_external_directives(simulation)
      .pnet_ordered_initialize(.pnet_boundary_attach(initial,s,storage),disturbances,simulation)
    },
    step=function(simulation,state,year) {
      s <- .pnet107_profile("restore_or_take",year,.pnet_boundary_take(state$checkpoint,storage)); .pnet107_profile("core_check",year,.pnet_core_check(simulation,s)); .pnet_check_external_directives(simulation)
      if (year != simulation$year+s$metadata$timestep) stop("PnET/Core calendar mismatch.")
      # Apply pending preparation only within the first transaction. At year
      # zero the checkpoint and Core simulation still carry the unadvanced RNG.
      # The first disturbance's native commit verifies and absorbs the draws.
      if (!is.null(state$pending_rng)) {
        if (simulation$year!=0L) stop("Pending initialization after year zero.")
        simulation$landis_rng <- .pnet_prepare_rng(simulation$landis_rng,state$pending_rng)
        state$pending_rng <- NULL
      }
      state <- .pnet_enable_establishment(state, simulation, year, enable_establishment)
      dispatched <- landisR::landis_dispatch_disturbances(disturbances, simulation,
        state$disturbances, list(harvest_excluded=state$harvest_excluded), year,
        receive=function(d,before,extension_state,receiver_state,y,id)
          .pnet107_profile(paste0("disturbance_total.",id),y,
            .pnet_ordered_receive(d,s,before,extension_state,receiver_state,y,id)))
      simulation <- dispatched$simulation
      state$disturbances <- dispatched$states
      state$harvest_excluded <- dispatched$receiver_state$harvest_excluded
      events <- dispatched$events
      # Library-Succession v8 PreventEstablishment is a persistent site flag.
      # The manual pnet_update exclusion remains a one-step forcing. Keep
      # native Harvest flags in the outer, serialized extension state.
      if (length(state$harvest_excluded)) {
        if (!all(state$harvest_excluded %in% simulation$ctx$ids))
          stop("Invalid persisted Harvest exclusion cells.")
        planting <- simulation$establishment$planting
        if (NROW(planting) && any(planting$cell_id %in% state$harvest_excluded))
          stop("Planting a persistently excluded site requires explicit reactivation before disturbances.")
        simulation <- landisR::landis_schedule_establishment(simulation,exclude=state$harvest_excluded)
      }
      if(!is.null(simulation$recruitment_policy)) simulation <- landisR::landis_recruitment_prepare(simulation,year)
      simulation <- .pnet107_profile("establishment",year,.pnet_apply_establishment(s,simulation))
      .pnet107_profile("forcing",year,.pnet_apply_forcing(s,forcing,simulation,year))
      .pnet_arch34_gate(s,simulation,year)
      .pnet_arch34_serotiny(s,simulation,dispatched$receiver_state$serotiny_sources)
      phase <- .pnet107_profile("growth",year,pnet_step(s))
      if (phase$time!=year) stop("PnET/Core phase mismatch.")
      simulation <- .pnet107_profile("projection_sync",year,.pnet_core_sync(simulation,s))
      if (year==s$metadata$duration) pnet_finish(s)
      state$checkpoint <- .pnet107_profile("checkpoint",year,.pnet_boundary_commit(s,state$checkpoint,storage))
      list(simulation=simulation,state=state,events=c(phase,list(disturbances=events)))
    }),"pnet401",c("ordered.native.v1","ordered.legacy","segmented.commit","physiology","receipt.csr_projection.v1"))),disturbances)
}
.pnet_arch72_nested <- function(e,disturbances) {
  attr(e,"landis_nested_producers") <- lapply(disturbances,function(d) attr(d$extension,"landis_parameter_state_update",exact=TRUE))
  e
}
pnet_ordered_extension <- function(state, disturbances, forcing=NULL, enable_establishment=NULL, storage=c("persistent","raw","file"), checkpoint_directory=NULL) {
  storage <- match.arg(storage)
  if (pnet107_time_native(.pnet_ptr(state,"pnet_landscape"))!=0L) stop("Initial PnET state required.")
  .pnet108_ordered_initial(.pnet_boundary_initial(state,storage,checkpoint_directory),disturbances,forcing,enable_establishment,storage)
}
.pnet108_ordered_initial <- function(initial,disturbances,forcing,enable_establishment,storage) {
  if (!is.null(enable_establishment) && !is.function(enable_establishment)) stop("enable_establishment must be a function or NULL.")
  if (!is.null(forcing)&&!is.function(forcing)) stop("forcing must be a function or NULL.")
  if (!is.list(disturbances)||!length(disturbances)||is.null(names(disturbances))||
      anyNA(names(disturbances))||any(!nzchar(names(disturbances)))||anyDuplicated(names(disturbances))||
      !all(vapply(disturbances,inherits,logical(1),"pnet_disturbance"))) stop("Supply a named list of pnet_disturbance objects.")
  .pnet_ordered_factory(initial,disturbances,forcing,enable_establishment,storage)
}
