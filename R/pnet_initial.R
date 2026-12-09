# An ephemeral import inventory. Cohort biomass is not assigned: it is an
# outcome of the C# initialization algorithm and cannot be reconstructed
# from species ages alone. The rows here are not a second forest state.

#' Build a deterministic initial inventory from LANDIS-II communities and maps
#'
#' @param model A pnet_model_config object made by pnet_build().
#' @return A list of cell and cohort tables and a 0-based CSR offset vector.
#'   These are import staging data only. No biomass or NSC is initialized.
#' @export
pnet_initial_inventory <- function(model) {
  if (!inherits(model, "pnet_model_config"))
    stop("Un objet pnet_model_config est requis.", call. = FALSE)
  nr <- nrow(model$ecoregions_map)
  nc <- ncol(model$ecoregions_map)
  eco <- as.integer(t(model$ecoregions_map))
  comm <- as.integer(t(model$communities_map))
  active <- eco != 0L
  ncell <- length(eco)
  cell <- data.frame(
    cell_id = seq_len(ncell),
    row = rep(seq_len(nr), each = nc),
    column = rep(seq_len(nc), times = nr),
    ecoregion_code = eco,
    community_code = comm,
    active = active,
    stringsAsFactors = FALSE
  )
  # Preserve the order of cohorts in initial-communities.txt within each cell.
  init <- model$initial_communities
  split_init <- split(seq_len(nrow(init)), as.character(init$map_code))
  sites <- which(active)
  count <- integer(ncell)
  for (site in sites) {
    idx <- split_init[[as.character(comm[[site]])]]
    count[[site]] <- length(idx)
  }
  cohort_cell_id <- rep.int(seq_len(ncell), count)
  source_row <- integer(length(cohort_cell_id))
  write_at <- 1L
  for (site in sites) {
    idx <- split_init[[as.character(comm[[site]])]]
    if (length(idx)) {
      dest <- seq.int(write_at, length.out = length(idx))
      source_row[dest] <- idx
      write_at <- write_at + length(idx)
    }
  }
  cohorts <- data.frame(
    cohort_id = seq_along(cohort_cell_id),
    cell_id = as.integer(cohort_cell_id),
    species = init$species[source_row],
    species_id = match(init$species[source_row], model$species$species),
    age = as.integer(init$age[source_row]),
    stringsAsFactors = FALSE
  )
  # Standard CSR offsets, 0 based. Model landisR owns the actual forest CSR.
  offsets <- c(0, cumsum(as.double(count)))
  if (max(offsets) > .Machine$integer.max)
    stop("Trop de cohortes pour un index CSR entier.", call. = FALSE)
  offsets <- as.integer(offsets)
  stopifnot(nrow(cohorts) == offsets[[ncell + 1L]])
  structure(list(cells = cell, cohorts = cohorts, offsets = offsets,
                 nrow = nr, ncol = nc), class = "pnet_initial_inventory")
}

#' Prepare an uninitialized PnET physiological sidecar for a shared CSR
#'
#' @param cohort_id Identifiers aligned with the unique landisR CSR rows.
#' @param cell_id Active cell identifiers aligned with landisR's cell order.
#' @return A lightweight sidecar with NA placeholders for fields whose
#'   correct C# v4.0.1 initial values have not yet been verified.
#' @export
pnet_state_template <- function(cohort_id, cell_id) {
  if (anyNA(cohort_id) || anyDuplicated(cohort_id) ||
      anyNA(cell_id) || anyDuplicated(cell_id))
    stop("Identifiants de cohortes/cellules invalides ou dupliques.",
         call. = FALSE)
  n <- length(cohort_id)
  nsite <- length(cell_id)
  # The field set is provisional until the 4.0.1 source is pinned.
  # NEVER use an NA state for pnet_step(), pnet_extension(), or succession.
  fields <- c("foliage_biomass", "wood_biomass", "root_biomass",
              "nonstructural_carbon", "lai")
  cohort <- as.data.frame(stats::setNames(rep(list(rep(NA_real_, n)),
                                              length(fields)), fields),
                          optional = TRUE)
  site <- data.frame(soil_water = rep(NA_real_, nsite),
                     snow = rep(NA_real_, nsite),
                     dead_wood = rep(NA_real_, nsite),
                     dead_foliage = rep(NA_real_, nsite))
  structure(list(cohort_id = cohort_id, cell_id = cell_id,
                 cohort = cohort, site = site,
                 initialized = FALSE,
                 source_revision = NA_character_),
            class = "pnet_physiology_state")
}

#' Verify positional alignment of a PnET sidecar and landisR cohort IDs
#'
#' @param state A pnet_physiology_state object.
#' @param cohort_id Cohort identifiers from the live central CSR.
#' @param cell_id Cell identifiers from the central landscape.
#' @return TRUE or an informative error.
#' @export
pnet_check_alignment <- function(state, cohort_id, cell_id) {
  if (!inherits(state, "pnet_physiology_state"))
    stop("Etat physiologique PnET invalide.", call. = FALSE)
  if (!identical(state$cohort_id, cohort_id) ||
      !identical(state$cell_id, cell_id))
    stop("Etat PnET desynchronise du CSR central : liaison refusee.",
         call. = FALSE)
  TRUE
}
