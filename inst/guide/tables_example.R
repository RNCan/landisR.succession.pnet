# Fully R-defined illustrative scenario, using calibration values from the
# qualified Ward16 fixture. The scenario itself has not yet been qualified.
# No external input files required. 16 cells, 1 species, 1 ecoregion, 20 years.
library(landisR)
library(landisR.succession.pnet)
cells <- expand.grid(row=1:4,col=1:4)
cells$cell_id <- seq_len(nrow(cells)); cells$active <- TRUE; cells$ecoregion <- "1"
species <- data.frame(species="abiebals",
  longevity=200,
  maturity=25,
  shade_tolerance=5,
  fire_tolerance=1,
  effective_seed_distance=30,
  max_seed_distance=160,
  vegetative_probability=0,
  min_sprout_age=0,
  max_sprout_age=0,
  post_fire_regeneration="none")
project <- landis_build_landscape(cells,duration=20L,cell_length=100,timestep=10L,species=species)
# Historical generic defaults are supplied automatically by the builder.
generic <- list(`MaxCanopyLayers`=2,
  `MaxDevLyrAv`=8000,
  `IMAX`=5,
  `BFolResp`=0.1,
  `MaintResp`=0.005,
  `DNSC`=0.05,
  `FracBelowG`=0.33,
  `PrecipEvents`=11,
  `PreventEstablishment`=FALSE,
  `Wythers`=TRUE,
  `DTEMP`=TRUE,
  `CO2AmaxBeff`=1.0)
pnet_species <- data.frame(`species`="abiebals",
  `FolN`=1.1,
  `SLWmax`=170,
  `SLWDel`=0,
  `TOfol`=0.25,
  `AmaxA`=5.3,
  `AmaxB`=21.5,
  `HalfSat`=154,
  `H3`=105,
  `H4`=143,
  `PsnAgeRed`=5,
  `PsnTMin`=2,
  `PsnTOpt`=19,
  `PsnTMax`=36,
  `k`=0.5,
  `FracFol`=0.07,
  `FrActWd`=0.00004,
  `KWdLit`=0.023,
  `FolLignin`=0.2,
  `EstMoist`=0.5,
  `EstRad`=0.1,
  `CO2HalfSatEff`=-0.1,check.names=FALSE)
pnet_ecoregions <- data.frame(`ecoregion`="1",
  `RootingDepth`=1000,
  `SoilType`="CLAY",
  `LeakageFrac`=1.0,
  `PrecLossFrac`=0.0,
  `SnowSublimFrac`=0.15,
check.names=FALSE)
soils <- data.frame(`SoilType`="CLAY",
  `Sand`=0.13,
  `clay`=0.55,
  `pctOM`=2.88,
  `densFactor`=1,
  `gravel`=0,check.names=FALSE)
climate <- data.frame(`Year`=c("1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300","1500-2300"),
  `Month`=c(1,2,3,4,5,6,7,8,9,10,11,12),
  `Tmax`=c(-2.53,-0.87,5.08,13.7,20.21,25.32,27.6,26,21.21,15.54,5.9,-0.53),
  `Tmin`=c(-13.84,-13.43,-7.35,-0.28,4.91,10.6,13.16,12.06,7.58,2.61,-4.17,-10.02),
  `PAR`=c(350,520,685,889,996,968,908,816,692,510,318,287),
  `Prec`=c(35.46,25.87,43.34,75.55,110.41,129.3,96.06,112.18,92.83,59.78,61.27,4054),
  `CO2`=c(375,375,375,375,375,375,375,375,375,375,375,375))
tables <- list(start_year=2000L,latitude=42,seeding_algorithm="WardSeedDispersal",
  generic=generic,pnet_species=pnet_species,
  pnet_ecoregions=pnet_ecoregions,soils=soils,climate=list(`1`=climate),
  communities=data.frame(community_code=1L,species="abiebals",age=60L),
  community_map=data.frame(cell_id=cells$cell_id,community_code=1L))
succession <- pnet_succession_build(project=project,tables=tables,seed=546798046L)
sim <- landis_initialize(project,seed=succession$metadata$seed,succession=succession)
run <- landis_sim(sim,extensions=list(pnet=pnet_succession_extension(succession)),progress=FALSE)
print(utils::head(landis_state(run$simulation,"cohorts")))
