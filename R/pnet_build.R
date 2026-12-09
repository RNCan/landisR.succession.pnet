# Structural scenario assembly only. No physiology is calculated here.

.pnet_check_columns <- function(x, columns, name) {
  if (!is.data.frame(x) || !all(columns %in% names(x)))
    stop(name, " : colonnes requises : ", paste(columns, collapse = ", "),
         call. = FALSE)
  invisible(TRUE)
}
.pnet_unique_names <- function(x, name) {
  if (anyNA(x) || any(!nzchar(trimws(as.character(x)))) || anyDuplicated(x))
    stop(name, " : identifiants vides, NA ou dupliques.", call. = FALSE)
  invisible(TRUE)
}
.pnet_numeric <- function(x, label, min = -Inf) {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x < min))
    stop(label, " : valeurs numeriques finies >= ", min, " requises.", call. = FALSE)
  invisible(TRUE)
}

.pnet_validate_build <- function(x) {
  .pnet_check_columns(x$species, c("species", "longevity"), "species")
  .pnet_check_columns(x$ecoregions, c("active", "map_code", "name"), "ecoregions")
  .pnet_check_columns(x$pnet_species, "PnETSpeciesParameters", "pnet_species")
  .pnet_check_columns(x$pnet_ecoregions,
                      c("EcoregionParameters", "ClimateFileName"), "pnet_ecoregions")
  .pnet_check_columns(x$initial_communities, c("map_code", "species", "age"),
                      "initial_communities")
  .pnet_unique_names(x$species$species, "species")
  .pnet_unique_names(x$ecoregions$name, "ecoregions")
  .pnet_unique_names(x$ecoregions$map_code, "ecoregion map_code")
  .pnet_unique_names(x$pnet_species$PnETSpeciesParameters, "pnet_species")
  .pnet_unique_names(x$pnet_ecoregions$EcoregionParameters, "pnet_ecoregions")
  if (!setequal(x$species$species, x$pnet_species$PnETSpeciesParameters))
    stop("Especes physiologiques differentes des especes LANDIS-II.", call. = FALSE)
  if (!setequal(x$ecoregions$name, x$pnet_ecoregions$EcoregionParameters))
    stop("Ecoregions physiologiques differentes des ecoregions LANDIS-II.",
         call. = FALSE)
  # Completeness checks for the physiological parameters in v4.0.1.
  # Do not invent parameter bounds from later versions of PnET.
  species_fields <- c("FolN", "SLWmax", "SLWDel", "TOfol", "AmaxA",
    "AmaxB", "HalfSat", "H3", "H4", "PsnAgeRed", "PsnTMin",
    "PsnTOpt", "PsnTMax", "k", "FracFol", "FrActWd", "KWdLit",
    "FolLignin", "EstMoist", "EstRad", "CO2HalfSatEff")
  .pnet_check_columns(x$pnet_species, species_fields, "pnet_species")
  for (key in species_fields)
    .pnet_numeric(x$pnet_species[[key]], paste0("pnet_species$", key))
  eco_fields <- c("RootingDepth", "LeakageFrac", "PrecLossFrac",
                  "SnowSublimFrac")
  .pnet_check_columns(x$pnet_ecoregions,
                      c("SoilType", eco_fields), "pnet_ecoregions")
  for (key in eco_fields)
    .pnet_numeric(x$pnet_ecoregions[[key]], paste0("pnet_ecoregions$", key), min = 0)
  if (anyNA(x$pnet_ecoregions$SoilType) ||
      any(!nzchar(as.character(x$pnet_ecoregions$SoilType))))
    stop("Types de sols absents.", call. = FALSE)
  generic_required <- c("MaxCanopyLayers", "MaxDevLyrAv", "IMAX",
     "BFolResp", "MaintResp", "DNSC", "FracBelowG", "PrecipEvents",
     "PreventEstablishment", "Wythers", "DTEMP", "CO2AmaxBeff")
  if (!all(generic_required %in% names(x$generic)))
    stop("Parametres generiques PnET incomplets.", call. = FALSE)
  for (key in setdiff(generic_required, c("PreventEstablishment", "Wythers", "DTEMP")))
    .pnet_numeric(x$generic[[key]], paste0("generic$", key))
  for (key in c("PreventEstablishment", "Wythers", "DTEMP"))
    if (!is.logical(x$generic[[key]]) || length(x$generic[[key]]) != 1L ||
        is.na(x$generic[[key]]))
      stop("Parametre logique invalide : ", key, call. = FALSE)
  .pnet_numeric(x$species$longevity, "longevity", min = 1)
  .pnet_numeric(x$initial_communities$age, "age", min = 1)
  .pnet_numeric(x$initial_communities$map_code, "initial map_code", min = 0)
  if (any(x$initial_communities$age != floor(x$initial_communities$age)))
    stop("Les ages initiaux doivent etre entiers.", call. = FALSE)
  if (!all(x$initial_communities$species %in% x$species$species))
    stop("Especes inconnues dans les communautes initiales.", call. = FALSE)
  if (!all(x$initial_communities$map_code %in% as.vector(x$communities_map))) {
    # Un fichier initial peut contenir des communautes absentes de la carte.
    # Ne pas refuser les configurations historiques pour cette raison.
    invisible(NULL)
  }
  if (!identical(dim(x$communities_map), dim(x$ecoregions_map)))
    stop("Cartes de communautes et d'ecoregions de dimensions differentes.",
         call. = FALSE)
  eco_codes <- unique(as.vector(x$ecoregions_map))
  if (!all(eco_codes %in% c(0L, x$ecoregions$map_code)))
    stop("Codes d'ecoregion inconnus dans la carte.", call. = FALSE)
  active <- x$ecoregions_map != 0L
  active_codes <- unique(x$communities_map[active])
  if (!all(active_codes %in% x$initial_communities$map_code))
    stop("Codes de communautes actifs non definis dans les cohortes initiales.",
         call. = FALSE)
  if (!is.list(x$climate) || length(x$climate) < 1L ||
      is.null(names(x$climate)) || anyDuplicated(names(x$climate)))
    stop("climate doit etre une liste nommee de tables mensuelles.", call. = FALSE)
  if (!all(x$pnet_ecoregions$ClimateFileName %in% names(x$climate)))
    stop("ClimateFileName manquant dans la liste climate.", call. = FALSE)
  required <- c("Year", "Month", "Tmax", "Tmin", "PAR", "Prec", "CO2")
  for (name in names(x$climate)) {
    cli <- x$climate[[name]]
    .pnet_check_columns(cli, required, paste0("climate[[", name, "]]"))
    if (!is.numeric(cli$Month) || anyNA(cli$Month) ||
        any(!(cli$Month %in% 1:12)))
      stop("Mois climatiques invalides : ", name, call. = FALSE)
    for (key in c("Tmax", "Tmin", "PAR", "Prec", "CO2"))
      .pnet_numeric(cli[[key]], paste0("climate$", name, "$", key))
    if (any(cli$Tmin > cli$Tmax))
      stop("Tmin > Tmax dans ", name, call. = FALSE)
    if (anyDuplicated(paste(cli$Year, cli$Month, sep = "_")))
      stop("Mois climatiques dupliques pour une meme annee : ", name,
           call. = FALSE)
  }
  if (!is.list(x$generic) || !is.list(x$config) || !is.list(x$scenario))
    stop("generic, config et scenario doivent etre des listes.", call. = FALSE)
  invisible(TRUE)
}

#' Build a PnET 4.0.1 configuration using R tables and raster codes
#'
#' @param params Optional pnet_parameters object from pnet_read().
#' @param species,ecoregions,pnet_species,pnet_ecoregions Data frames.
#' @param generic Named list with generic PnET parameters.
#' @param climate Named list of monthly climate data frames.
#' @param initial_communities Data frame with map_code, species and age.
#' @param ecoregions_map,communities_map Code matrices or HEAD74 .gis paths.
#' @param scenario,config Named lists of scenario/extension options.
#' @param output_sites Optional data frame with output-site declarations.
#' @return A pnet_model_config list. No dynamic physiological state is created.
#' @export
pnet_build_legacy <- function(params = NULL, species = NULL, ecoregions = NULL,
                       pnet_species = NULL, pnet_ecoregions = NULL,
                       generic = NULL, climate = NULL,
                       initial_communities = NULL,
                       ecoregions_map = NULL, communities_map = NULL,
                       scenario = NULL, config = NULL, output_sites = NULL) {
  if (!is.null(params)) {
    if (!inherits(params, "pnet_parameters"))
      stop("params doit provenir de pnet_read().", call. = FALSE)
    if (!is.null(species) || !is.null(ecoregions) || !is.null(pnet_species) ||
        !is.null(pnet_ecoregions) || !is.null(initial_communities) ||
        !is.null(ecoregions_map) || !is.null(communities_map) ||
        !is.null(generic) || !is.null(climate) || !is.null(config) ||
        !is.null(scenario))
      stop("Avec params, utiliser pnet_build(params) sans autres tables.",
           call. = FALSE)
    species <- params$species
    ecoregions <- params$ecoregions
    pnet_species <- params$pnet_species
    pnet_ecoregions <- params$pnet_ecoregions
    generic <- params$generic
    climate <- params$climate
    initial_communities <- params$initial_communities
    ecoregions_map <- params$paths$ecoregions_map
    communities_map <- params$paths$initial_communities_map
    scenario <- params$scenario
    config <- params$config
    output_sites <- params$output_sites
  }
  out <- list(
    species = species, ecoregions = ecoregions,
    pnet_species = pnet_species, pnet_ecoregions = pnet_ecoregions,
    generic = generic, climate = climate,
    initial_communities = initial_communities,
    ecoregions_map = .pnet_map_matrix(ecoregions_map, "ecoregions_map"),
    communities_map = .pnet_map_matrix(communities_map, "communities_map"),
    scenario = if (is.null(scenario)) list() else scenario,
    config = if (is.null(config)) list() else config,
    output_sites = output_sites
  )
  .pnet_validate_build(out)
  class(out) <- "pnet_model_config"
  out
}
