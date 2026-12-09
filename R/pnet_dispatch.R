# Legacy calls retain their original default; explicit defaults select the engine.
pnet_read <- function(dossier = NULL, scenario = "scenario.txt",
                      scenario_directory = NULL, defaults_directory = NULL) {
  if (!is.null(scenario_directory)) {
    if (!is.null(dossier) || !missing(scenario)) stop("Supply only scenario_directory and defaults_directory.")
    return(pnet_read_engine(scenario_directory, defaults_directory))
  }
  if (!is.null(defaults_directory)) {
    if (!missing(scenario)) stop("Custom scenario filename is not supported by the engine.")
    return(pnet_read_engine(dossier, defaults_directory))
  }
  if (is.character(scenario) && length(scenario) == 1L && dir.exists(scenario))
    return(pnet_read_engine(dossier, scenario))
  pnet_read_legacy(dossier, scenario)
}
pnet_build <- function(params = NULL, species = NULL, ecoregions = NULL,
                       pnet_species = NULL, pnet_ecoregions = NULL,
                       generic = NULL, climate = NULL, initial_communities = NULL,
                       ecoregions_map = NULL, communities_map = NULL,
                       scenario = NULL, config = NULL, output_sites = NULL,
                       inputs = NULL, trace_file = NULL) {
  if (!is.null(inputs)) {
    if (!is.null(params)) stop("Supply inputs or params, not both.")
    params <- inputs
  }
  if (inherits(params, "pnet_inputs")) {
    others <- list(ecoregions, pnet_species, pnet_ecoregions, generic, climate,
                   initial_communities, ecoregions_map, communities_map, scenario, config, output_sites)
    if (any(!vapply(others, is.null, logical(1)))) stop("Engine inputs cannot be combined with legacy tables.")
    if (!is.null(species)) {
      if (!is.character(species) || length(species) != 1L || !is.null(trace_file)) stop("Invalid engine trace argument.")
      trace_file <- species
    }
    return(pnet_build_engine(params, trace_file))
  }
  if (!is.null(inputs) || !is.null(trace_file)) stop("Engine inputs required.")
  pnet_build_legacy(params, species, ecoregions, pnet_species, pnet_ecoregions,
                    generic, climate, initial_communities, ecoregions_map,
                    communities_map, scenario, config, output_sites)
}
