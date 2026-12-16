# Stable user-facing API. No changes to the qualified native engine.
pnet_succession_read <- function(scenario_directory, defaults_directory) {
  x <- pnet_read_engine(scenario_directory, defaults_directory)
  x$species_catalog <- .pnet_import_species(x$scenario_directory)
  x
}

.pnet_import_species <- function(directory) {
  lines <- .pnet_clean(file.path(directory,"scenario.txt"))
  entries <- strsplit(lines,"[[:space:]]+")
  hits <- Filter(function(z) length(z)>=2L && tolower(z[1L])=="species",entries)
  if(length(hits)!=1L) stop("Expected exactly one Species entry in scenario.txt.")
  sp <- .pnet_species(.pnet_file(directory,hits[[1L]][2L]))
  names(sp) <- c("species","longevity","maturity","shade_tolerance","fire_tolerance",
                 "effective_seed_distance","max_seed_distance","vegetative_probability",
                 "min_sprout_age","max_sprout_age","post_fire_regeneration")
  sp
}

.pnet_project_codes <- function(project) {
  cells <- project$canonical$landscape$cells
  if (!is.null(cells$ecoregion_map_code)) {
    z <- cells$ecoregion_map_code[cells$active]
    if(is.numeric(z)&&all(is.finite(z)&z==trunc(z)&z>=0&z<=.Machine$integer.max))
      return(as.character(as.integer(z)))
    return(as.character(z))
  }
  as.character(cells$ecoregion[cells$active])
}

.pnet_numeric_trait <- function(x) suppressWarnings(as.numeric(gsub(",", "", as.character(x), fixed=TRUE)))

pnet_succession_build <- function(inputs = NULL, project = NULL, tables = NULL,
                                  seed = NULL, trace_file = NULL) {
  if (is.null(inputs)) {
    if (is.null(project) || is.null(tables) || is.null(seed))
      stop("Supply inputs, or project, tables and seed.", call. = FALSE)
    path <- tempfile("pnet_tables_")
    dir.create(path)
    on.exit(unlink(path, recursive = TRUE), add = TRUE)
    .pnet_write_tables(project, tables, seed, path)
    inputs <- pnet_succession_read(file.path(path, "scenario"), file.path(path, "defaults"))
  } else {
    if (!is.null(project) || !is.null(tables)) stop("Do not combine imported inputs and R tables.")
    if (!inherits(inputs, "pnet_inputs")) stop("Use pnet_succession_read() for imported inputs.")
    if (!is.null(seed) && !identical(as.double(seed), as.double(inputs$metadata$seed)))
      stop("Imported scenario seed is authoritative; edit inputs before building.")
  }
  state <- pnet_build_engine(inputs, trace_file)
  # Only a completed, pointer-free checkpoint is retained, not the native handle.
  initial <- .pnet_boundary_initial(state, .pnet108_config_mode(), NULL)
  canonical <- .pnet108_core_project(state)
  if (!is.null(inputs$species_catalog)) {
    stopifnot(identical(as.character(inputs$species_catalog$species),as.character(canonical$canonical$species$species)))
    canonical$canonical$species <- inputs$species_catalog
  }
  config <- structure(list(checkpoint = initial, project = canonical, metadata = state$metadata),
                      class = "pnet_succession_config")
  if (!is.null(project)) config$project <- landis_initialize_succession.pnet_succession_config(config,project,seed)$project
  config
}

pnet_succession_project <- function(succession) {
  if (!inherits(succession, "pnet_succession_config")) stop("Expected a PnET succession configuration.")
  succession$project
}

.pnet_succession_initial <- function(succession) {
  if (!inherits(succession, "pnet_succession_config")) stop("Expected a PnET succession configuration.")
  pnet_restore(succession$checkpoint)
}

landis_initialize_succession.pnet_succession_config <- function(succession, project, seed, ...) {
  if (length(list(...))) stop("Biomass Succession options do not apply to PnET.")
  if (!inherits(project, "landisR_landscape_project")) stop("A shared landscape project is required.")
  state <- .pnet_succession_initial(succession)
  ref <- succession$project$canonical
  ca <- project$canonical
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != state$metadata$seed)
    stop("Core seed must match the PnET configuration seed.")
  # Reject mismatched grids, species order, traits and calendar. Extra project
  # attributes are retained; missing native species traits are filled explicitly.
  for (k in c("duration", "timestep", "cell_length"))
    if (!isTRUE(all.equal(ca[[k]], ref[[k]], tolerance = 0))) stop("PnET project mismatch: ", k)
  cols <- c("cell_id", "row", "col", "active", "ecoregion")
  a <- ca$landscape$cells[cols]; b <- ref$landscape$cells[cols]
  if (!identical(.pnet_project_codes(project), .pnet_project_codes(succession$project)) ||
      !identical(a[setdiff(cols,"ecoregion")], b[setdiff(cols,"ecoregion")]))
    stop("PnET project grid/active ecoregion mismatch.")
  if (!identical(as.character(ca$species$species), as.character(ref$species$species)))
    stop("PnET project species order mismatch.")
  for (k in setdiff(names(ref$species), "species")) {
    if (!is.null(ca$species[[k]])) {
      v <- ca$species[[k]]; target <- ref$species[[k]]
      if(is.numeric(target)) v <- .pnet_numeric_trait(v)
      if (!isTRUE(all.equal(v, target, tolerance = 0))) stop("PnET project species trait mismatch: ", k)
    }
    ca$species[[k]] <- ref$species[[k]]
  }
  # The native protocol uses decimal map codes, while landis_read() may use
  # descriptive labels. Retain the original names separately for presentation.
  cells <- ca$landscape$cells
  if (is.null(cells$ecoregion_name)) cells$ecoregion_name <- cells$ecoregion
  cells$ecoregion[cells$active] <- .pnet_project_codes(project)
  ca$landscape$cells <- cells
  if (is.null(ca$ecoregions)) ca$ecoregions <- ref$ecoregions
  else if (all(c("ecoregion","map_code")%in%names(ca$ecoregions))) {
    if (is.null(ca$ecoregions$ecoregion_name)) ca$ecoregions$ecoregion_name <- ca$ecoregions$ecoregion
    ca$ecoregions$ecoregion <- as.character(ca$ecoregions$map_code)
  } else stop("An ecoregion catalogue must contain ecoregion and map_code.")
  project$canonical <- ca
  sim <- landisR::landis_initialize(project, seed = seed)
  sim <- .pnet_core_sync(sim, state)
  .pnet_arch34_serotiny_traits(sim)
  .pnet_core_check(sim, state)
  sim
}

pnet_succession_extension <- function(succession, disturbances = NULL, forcing = NULL,
                                      reductions = FALSE, loss = c(wood=0,root=0,foliage=0),
                                      enable_establishment = NULL, storage = c("persistent","raw","file"),
                                      checkpoint_directory = NULL, disturbance_effects = NULL) {
  storage <- match.arg(storage)
  if (!inherits(succession,"pnet_succession_config")) stop("Expected a PnET succession configuration.")
  force(succession)
  with_initializer <- function(e) {
    attr(e,"landis_project_initializer") <- local({ cfg <- succession
      function(project,seed,...) landisR::landis_initialize(project,seed=seed,succession=cfg,...)
    })
    e
  }
  initial <- succession$checkpoint
  if (inherits(initial,"pnet_file_checkpoint") && storage!="raw" && is.null(checkpoint_directory)) {
    .pnet_file_validate(initial)
  } else if (!inherits(initial,"pnet_checkpoint") || storage!="raw") {
    initial <- .pnet_boundary_initial(pnet_restore(initial),storage,checkpoint_directory)
  }
  if (!is.null(disturbance_effects)) {
    if (length(disturbances) || !identical(reductions,FALSE) || !identical(loss,c(wood=0,root=0,foliage=0)))
      stop("Use either flat-list disturbance_effects or legacy disturbance adapters/reductions.")
    return(with_initializer(.pnet_flat_extension(initial,forcing,enable_establishment,storage,disturbance_effects)))
  }
  if (is.null(disturbances) || identical(disturbances, list())) {
    if (!is.null(enable_establishment)) stop("Reactivation callback requires ordered disturbances.")
    e <- .pnet108_extension_initial(initial,reductions,loss,forcing,storage)
    return(with_initializer(landisR::landis_succession_receiver(e,"pnet401",c("physiology","legacy.reductions"))))
  }
  if (!identical(reductions, FALSE) || !identical(loss, c(wood=0,root=0,foliage=0)))
    stop("Specify losses on each ordered disturbance adapter, not on the succession extension.")
  e <- .pnet108_ordered_initial(initial,disturbances,forcing,enable_establishment,storage)
  attr(e,"landis_exclusive_disturbances") <- TRUE
  with_initializer(e)
}

# Bind at Core initialization, with no RNG draws and no native restore.
.pnet_flat_extension <- function(initial,forcing,enable_establishment,storage,effects) {
  force(initial);force(forcing);force(enable_establishment);force(storage);force(effects)
  if (!is.list(effects) || !length(effects) || is.null(names(effects)) || anyNA(names(effects)) ||
      any(!nzchar(names(effects))) || anyDuplicated(names(effects)))
    stop("disturbance_effects must be a nonempty named list, keyed by extension ID.")
  bind <- function(extensions) {
    if (!setequal(names(extensions),names(effects))) stop("disturbance_effects must match disturbance IDs exactly.")
    adapters <- lapply(names(extensions),function(id) {
      e <- extensions[[id]]; p <- attr(e,"landis_disturbance_producer",exact=TRUE)
      if (!is.list(p) || !identical(p$version,1L) || length(p$kind)!=1L || !p$kind %in% c("fire","harvest","bda","custom"))
        stop("Unsupported ordered producer: ",id)
      policy <- effects[[id]]
      if (!is.list(policy) || (length(policy) && (is.null(names(policy)) || anyNA(names(policy)) ||
          anyDuplicated(names(policy)) || !all(names(policy) %in% c("loss","dead_loss","loss_by_site","harvest_age_only","keep_journal","keep_receipts")))))
        stop("Invalid disturbance effects for ",id)
      do.call(pnet_native_disturbance,c(list(extension=e,type=p$kind),policy))
    })
    names(adapters) <- names(extensions)
    .pnet108_ordered_initial(initial,adapters,forcing,enable_establishment,storage)
  }
  # An unbound placeholder cannot be stepped directly or serialized as a run.
  e <- landisR::landis_extension(type="succession",
    initialize=function(simulation) stop("Bind flat disturbances using landis_sim()."),
    step=function(simulation,state,year) stop("Unbound succession."))
  attr(e,"landis_bind_disturbances") <- bind
  landisR::landis_succession_receiver(e,"pnet401",c("ordered.native.v1","ordered.legacy","segmented.commit","physiology","receipt.csr_projection.v1"))
}

pnet_succession_disturbance <- function(extension, type = c("fire", "harvest", "bda", "custom"), ...) {
  pnet_native_disturbance(extension, type = match.arg(type), ...)
}

.pnet_succession_checkpoint <- function(x, extension) {
  if (inherits(x, "pnet_succession_config")) return(x$checkpoint)
  if (inherits(x, "pnet_checkpoint") || inherits(x, "pnet_file_checkpoint")) return(x)
  if (inherits(x, "pnet_landscape")) return(pnet_checkpoint(x))
  if (inherits(x, "landisR_coupled_run")) {
    z <- x$extension_states[[extension]]
    if (is.list(z) && !inherits(z,"pnet_file_checkpoint")) z <- z$checkpoint
    if (inherits(z, "pnet_checkpoint") || inherits(z,"pnet_file_checkpoint")) return(z)
  }
  stop("No PnET checkpoint found; specify the name of the succession extension.")
}

pnet_succession_state <- function(x, extension = "pnet") {
  pnet_state(pnet_restore(.pnet_succession_checkpoint(x, extension)))
}

pnet_succession_update <- function(state, climate=NULL, species=NULL, defoliation=NULL,
                                   planting=NULL, exclude=NULL) {
  # Deliberately explicit: coupled dynamic edits must use the forcing callback;
  # silently changing only the native half of a coupled run would be unsafe.
  if (inherits(state,"pnet_succession_config")) {
    live <- .pnet_succession_initial(state)
    pnet_update(live, climate, species, defoliation, planting, exclude)
    state$checkpoint <- .pnet_boundary_initial(live,if(inherits(state$checkpoint,"pnet_file_checkpoint")) "persistent" else "raw",NULL)
    return(state)
  }
  if (!inherits(state, "pnet_landscape"))
    stop("For coupled simulations use forcing= in pnet_succession_extension(); supply an initial configuration or live native state here.")
  pnet_update(state, climate, species, defoliation, planting, exclude)
}

# Internal diagnostic switch, not needed for ordinary simulations.
.pnet108_config_mode <- function() match.arg(getOption("landisR.pnet.internal_config_storage","persistent"),c("persistent","raw"))
