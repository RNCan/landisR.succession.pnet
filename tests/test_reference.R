# Test R de lecture; ne necessite aucun package supplementaire.
library(landisR.succession.pnet)
p <- pnet_read(system.file("extdata", "pnet401", package = "landisR.succession.pnet"))
stopifnot(
  inherits(p, "pnet_parameters"),
  nrow(p$species) == 16L,
  nrow(p$ecoregions) == 2L,
  nrow(p$pnet_species) == 16L,
  nrow(p$pnet_ecoregions) == 2L,
  length(p$climate) == 1L,
  nrow(p$climate[[1]]) == 12L,
  p$scenario$Duration == 50,
  p$scenario$RandomNumberSeed == 546798046,
  p$config$Timestep == 10,
  p$species$maximum_seed_distance[p$species$species == "betupapy"] == 5000,
  isTRUE(p$generic$PreventEstablishment),
  length(unique(p$initial_communities$map_code)) == 7L,
  nrow(p$output_sites) == 1L
)
cat("PASS tests read-only du format PnET v4.0.1.\n")
