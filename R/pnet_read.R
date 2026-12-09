# Premier module de lecture de LANDIS-II / PnET-Succession 4.0.1.
# Aucun calcul physiologique n'est encore implemente dans ce prototype.

.pnet_file <- function(base, name) {
  if (length(name) != 1L || is.na(name) || !nzchar(name))
    stop("Nom de fichier PnET absent.", call. = FALSE)
  # LANDIS-II file paths may be wrapped in quotation marks.
  name <- trimws(name)
  name <- sub('^"', '', name)
  name <- sub('"$', '', name)
  name <- sub("^'", "", name)
  name <- sub("'$", "", name)
  name <- gsub("\\\\", "/", name)
  candidate <- if (grepl("^(/|[A-Za-z]:/)", name)) name else file.path(base, sub("^\\./", "", name))
  if (file.exists(candidate)) return(normalizePath(candidate, mustWork = TRUE))
  possibles <- list.files(dirname(candidate), all.files = TRUE, full.names = TRUE)
  correspond <- possibles[tolower(basename(possibles)) == tolower(basename(candidate))]
  if (length(correspond) == 1L)
    return(normalizePath(correspond, mustWork = TRUE))
  stop("Fichier PnET introuvable : ", candidate, call. = FALSE)
}

.pnet_clean <- function(path) {
  x <- readLines(path, warn = FALSE, encoding = "UTF-8")
  x <- sub("\\s*>>.*$", "", x, perl = TRUE)
  x <- sub("\\s*<<.*$", "", x, perl = TRUE)
  x <- trimws(x)
  x[nzchar(x)]
}

.pnet_value <- function(x) {
  if (!length(x)) return(x)
  if (all(tolower(x) %in% c("true", "false")))
    return(tolower(x) == "true")
  # Les fichiers LANDIS-II utilisent le point decimal et parfois
  # la virgule de regroupement de milliers (exemple : 5,000).
  y <- gsub(",", "", x, fixed = TRUE)
  numerique <- grepl("^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$", y)
  if (all(numerique)) return(as.numeric(y))
  x
}

.pnet_key_values <- function(path, allowed = NULL) {
  lignes <- .pnet_clean(path)
  out <- list()
  for (ligne in lignes) {
    valeurs <- strsplit(ligne, "[[:space:]]+")[[1L]]
    if (length(valeurs) < 2L || identical(tolower(valeurs[[1L]]), "landisdata")) next
    if (!is.null(allowed) && !(valeurs[[1L]] %in% allowed)) next
    if (length(valeurs) > 2L) next  # pas une paire cle / valeur
    out[[valeurs[[1L]]]] <- .pnet_value(valeurs[[2L]])
  }
  out
}

.pnet_table <- function(path) {
  lignes <- .pnet_clean(path)
  lignes <- lignes[!grepl("^LandisData[[:space:]]", lignes, ignore.case = TRUE)]
  if (length(lignes) < 2L) stop("Table PnET vide : ", path, call. = FALSE)
  tab <- utils::read.table(text = paste(lignes, collapse = "\n"),
                           header = TRUE, sep = "", quote = "\"",
                           colClasses = "character", stringsAsFactors = FALSE,
                           check.names = FALSE, comment.char = "", fill = TRUE)
  for (k in names(tab)) tab[[k]] <- .pnet_value(tab[[k]])
  tab
}

.pnet_species <- function(path) {
  lignes <- .pnet_clean(path)
  lignes <- lignes[!grepl("^LandisData[[:space:]]", lignes, ignore.case = TRUE)]
  colonnes <- c("species", "longevity", "sexual_maturity", "shade_tolerance",
                "fire_tolerance", "effective_seed_distance", "maximum_seed_distance",
                "vegetative_reprod_prob", "sprout_age_min", "sprout_age_max", "post_fire_regen")
  tab <- utils::read.table(text = paste(lignes, collapse = "\n"),
                           header = FALSE, col.names = colonnes, sep = "",
                           quote = "\"", colClasses = "character",
                           stringsAsFactors = FALSE, comment.char = "")
  for (k in names(tab)) tab[[k]] <- .pnet_value(tab[[k]])
  tab
}

.pnet_ecoregions <- function(path) {
  lignes <- .pnet_clean(path)
  lignes <- lignes[!grepl("^LandisData[[:space:]]", lignes, ignore.case = TRUE)]
  tab <- utils::read.table(text = paste(lignes, collapse = "\n"), header = FALSE,
                           col.names = c("active", "map_code", "name", "description"),
                           sep = "", quote = "\"", colClasses = "character",
                           stringsAsFactors = FALSE, comment.char = "")
  tab$map_code <- as.integer(tab$map_code)
  tab
}

.pnet_initial_communities <- function(path) {
  lignes <- .pnet_clean(path)
  map_code <- NA_integer_
  result <- list()
  pos <- 0L
  for (ligne in lignes) {
    valeurs <- strsplit(ligne, "[[:space:]]+")[[1L]]
    if (tolower(valeurs[[1L]]) == "landisdata") next
    if (valeurs[[1L]] == "MapCode") {
      map_code <- as.integer(valeurs[[2L]])
      next
    }
    if (is.na(map_code) || length(valeurs) < 2L)
      stop("Ligne des communautes initiales invalide : ", ligne, call. = FALSE)
    ages <- as.integer(valeurs[-1L])
    if (anyNA(ages)) stop("Age de cohorte invalide : ", ligne, call. = FALSE)
    pos <- pos + 1L
    result[[pos]] <- data.frame(map_code = rep(map_code, length(ages)),
                                 species = rep(valeurs[[1L]], length(ages)), age = ages,
                                 stringsAsFactors = FALSE)
  }
  do.call(rbind, result)
}

#' Lire un scenario PnET-Succession historique (LANDIS-II v7)
#'
#' Ce premier module importe les fichiers de parametres de la reference
#' PnET-Succession 4.0.1. Il n'initialise pas encore les variables
#' physiologiques et ne simule aucune croissance.
#'
#' @param dossier Dossier contenant scenario.txt et les fichiers lies.
#' @param scenario Nom du fichier scenario LANDIS-II, par defaut scenario.txt.
#' @return Liste de classe `pnet_parameters` contenant les tables `species`,
#'   `ecoregions`, `pnet_species`, `pnet_ecoregions`, `generic`, `climate`,
#'   `initial_communities`, `output_sites` et les chemins des rasters.
#' @export
pnet_read_legacy <- function(dossier, scenario = "scenario.txt") {
  if (!dir.exists(dossier)) stop("Dossier scenario inexistant : ", dossier, call. = FALSE)
  dossier <- normalizePath(dossier, mustWork = TRUE)
  scen_path <- .pnet_file(dossier, scenario)
  lignes <- .pnet_clean(scen_path)
  marque <- grep('^"?PnET-Succession"?[[:space:]]+',
                 lignes, ignore.case = TRUE, value = TRUE)
  if (length(marque) != 1L)
    stop("Le scenario doit declarer exactement une extension PnET-Succession.", call. = FALSE)
  pnet_file <- sub('^"?PnET-Succession"?[[:space:]]+', '', marque, ignore.case = TRUE)
  pnet_file <- strsplit(pnet_file, '[[:space:]]+')[[1L]][[1L]]

  scenario_params <- .pnet_key_values(scen_path,
    allowed = c("Duration", "Species", "Ecoregions", "EcoregionsMap",
                "CellLength", "RandomNumberSeed"))
  config <- .pnet_key_values(.pnet_file(dossier, pnet_file),
    allowed = c("Timestep", "StartYear", "SeedingAlgorithm", "Latitude",
                "PNEToutputsites", "InitialCommunities", "InitialCommunitiesMap",
                "PnETGenericParameters", "PnETSpeciesParameters", "EcoregionParameters"))
  obligatoires <- c("Species", "Ecoregions", "EcoregionsMap", "CellLength")
  if (!all(obligatoires %in% names(scenario_params)))
    stop("Parametres du scenario incomplets.", call. = FALSE)
  necessaires <- c("Timestep", "StartYear", "PnETGenericParameters",
                   "PnETSpeciesParameters", "EcoregionParameters",
                   "InitialCommunities", "InitialCommunitiesMap", "PNEToutputsites")
  if (!all(necessaires %in% names(config)))
    stop("Parametres de PnET-Succession incomplets.", call. = FALSE)

  species <- .pnet_species(.pnet_file(dossier, scenario_params$Species))
  ecoregions <- .pnet_ecoregions(.pnet_file(dossier, scenario_params$Ecoregions))
  pnet_species <- .pnet_table(.pnet_file(dossier, config$PnETSpeciesParameters))
  pnet_ecoregions <- .pnet_table(.pnet_file(dossier, config$EcoregionParameters))
  generic <- .pnet_key_values(.pnet_file(dossier, config$PnETGenericParameters))
  climate_files <- unique(pnet_ecoregions$ClimateFileName)
  climate <- stats::setNames(lapply(climate_files, function(nom) {
    .pnet_table(.pnet_file(dossier, nom))
  }), climate_files)
  initial <- .pnet_initial_communities(.pnet_file(dossier, config$InitialCommunities))
  output_sites <- .pnet_table(.pnet_file(dossier, config$PNEToutputsites))
  if (!setequal(species$species, pnet_species[[1L]]))
    stop("Especes LANDIS-II et PnET incoherentes.", call. = FALSE)
  if (!setequal(ecoregions$name, pnet_ecoregions[[1L]]))
    stop("Ecoregions LANDIS-II et PnET incoherentes.", call. = FALSE)
  if (!all(initial$species %in% species$species))
    stop("Especes inconnues dans les communautes initiales.", call. = FALSE)
  out <- list(scenario = scenario_params, config = config, species = species,
              ecoregions = ecoregions, pnet_species = pnet_species,
              pnet_ecoregions = pnet_ecoregions, generic = generic,
              climate = climate, initial_communities = initial,
              output_sites = output_sites,
              paths = list(ecoregions_map = .pnet_file(dossier, scenario_params$EcoregionsMap),
                           initial_communities_map = .pnet_file(dossier, config$InitialCommunitiesMap)))
  class(out) <- "pnet_parameters"
  out
}
