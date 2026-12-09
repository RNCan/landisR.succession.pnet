# Compare new public API with the legacy native and coupled paths.
library(landisR.succession.pnet)
local({
  directory <- tempfile("test_pnet108_");dir.create(directory)
  options(landisR.pnet.projection_threads=1L,landisR.pnet.internal_checkpoint_directory=directory)
  d <- system.file("extdata","ward16",package="landisR.succession.pnet")
  sc <- file.path(d,"scenario_inputs"); df <- file.path(d,"defaults")
  inputs <- pnet_succession_read(sc,df)
  config <- pnet_succession_build(inputs)
  old <- pnet_build_engine(pnet_read_engine(sc,df))
  stopifnot(identical(pnet_checkpoint(pnet_restore(config$checkpoint)),pnet_checkpoint(old)))
  project <- pnet_succession_project(config); seed <- config$metadata$seed
  sim <- landisR::landis_initialize(project,seed=seed,succession=config)
  oldsim <- pnet_core_initialize(old)
  stopifnot(identical(sim$landis_rng,oldsim$landis_rng),
            identical(landisR::landis_csr(sim),landisR::landis_csr(oldsim)))
  run <- landisR::landis_sim(sim,steps=0L,extensions=list(pnet=pnet_succession_extension(config)),progress=FALSE)
  err <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
  stopifnot(err(landisR::landis_initialize(project,seed=seed+1,succession=config)))
  bad <- project; bad$canonical$species <- bad$canonical$species[rev(seq_len(nrow(bad$canonical$species))),]
  stopifnot(err(landisR::landis_initialize(bad,seed=seed,succession=config)))
  bad <- project; bad$canonical$landscape$cells$ecoregion[1L] <- "255"
  stopifnot(err(landisR::landis_initialize(bad,seed=seed,succession=config)))
  # Explicit mapping from landis_read-style descriptive labels to codes.
  named <- project; g <- named$canonical$landscape$cells
  g$ecoregion_map_code <- as.integer(g$ecoregion)
  g$ecoregion <- paste0("eco",g$ecoregion); named$canonical$landscape$cells <- g
  sim2 <- landisR::landis_initialize(named,seed=seed,succession=config)
  stopifnot(identical(sim2$landis_rng,sim$landis_rng),identical(landisR::landis_csr(sim2),landisR::landis_csr(sim)))
  # The configuration is pointer-free and can be serialized before running.
  cfg2 <- unserialize(serialize(config,NULL)); stopifnot(identical(cfg2,config))
  for(j in 1:2){
    pnet_step(old); if(j==2L)pnet_finish(old)
    f <- tempfile(); saveRDS(run,f); run <- landisR::landis_sim(readRDS(f),steps=1L,progress=FALSE); unlink(f)
    stopifnot(identical(pnet_checkpoint(pnet_restore(run$extension_states$pnet)),pnet_checkpoint(old)),identical(pnet_succession_state(run),pnet_state(old)))
  }
  stopifnot(pnet_succession_state(run)$rng_offset==576561)
  # New update on a config returns a copy; existing state is not mutated.
  s <- pnet_restore(config$checkpoint)
  change <- data.frame(species=project$canonical$species$species[1L],parameter="AmaxA",value=5.4)
  pnet_update(s,species=change)
  u <- pnet_succession_update(config,species=change)
  stopifnot(identical(pnet_checkpoint(pnet_restore(u$checkpoint)),pnet_checkpoint(s)),identical(config$checkpoint,cfg2$checkpoint))
  # Rebuild the exact same scenario using only R objects as input. Helpers
  # below read the fixture solely to obtain the independent test tables.
  ns <- asNamespace("landisR.succession.pnet")
  tab <- function(f) get(".pnet_table",ns)(f)
  kv <- function(f) get(".pnet_key_values",ns)(f)
  ps <- tab(file.path(sc,"PnETSpeciesParameters.txt"));names(ps)[1L] <- "species"
  pe <- tab(file.path(sc,"EcoregionParameters.txt"));names(pe)[1L] <- "ecoregion"
  pe$ecoregion <- sub("^eco","",pe$ecoregion); pe$ClimateFileName <- NULL
  # Include only the active eco codes represented in the fixture grid.
  ids <- project$canonical$landscape$ids; cells <- project$canonical$landscape$cells
  labels <- sort(unique(cells$ecoregion[ids])); pe <- pe[pe$ecoregion%in%labels,,drop=FALSE]
  cl <- setNames(lapply(labels,function(k)tab(file.path(sc,"Climate.txt"))),labels)
  soils <- tab(file.path(df,"2_SaxtonAndRawlsParameters.txt"));names(soils)[1L] <- "SoilType"
  cm <- data.frame(cell_id=ids,community_code=as.vector(pnet_read_gis(file.path(sc,"initial-communities.gis")))[ids])
  co <- get(".pnet_initial_communities",ns)(file.path(sc,"initial-communities.txt"));names(co)[1L] <- "community_code"
  co <- co[co$community_code%in%cm$community_code,,drop=FALSE]
  tables <- list(start_year=2000L,latitude=42,seeding_algorithm="WardSeedDispersal",
                 generic_defaults=kv(file.path(df,"1_PnETGenericDefaultParameters.txt")),generic=kv(file.path(sc,"GenericPnETParameters.txt")),
                 pnet_species=ps,pnet_ecoregions=pe,soils=soils,climate=cl,communities=co,community_map=cm)
  # The native reader includes all declared ecoregions, even if unused. The
  # table builder declares only active grid codes, so compare states/full RNG.
  # The default file includes a historical two-column title, not a parameter.
  defaults <- pnet_succession_defaults()
  expected <- tables$generic_defaults; expected[["PnETGenericDefaultParameters"]] <- NULL
  stopifnot(identical(defaults,expected),length(defaults)==51L,
            identical(defaults$O3StomataSens,"NA"), identical(defaults$MaxFolN,-9999),
            identical(defaults$Permafrost,FALSE))
  d2 <- pnet_succession_defaults(list(q10=2.2,MaxCanopyLayers=4L))
  stopifnot(identical(d2$Q10,2.2),identical(d2$MaxCanopyLayers,4L),
            identical(d2[setdiff(names(d2),c("Q10","MaxCanopyLayers"))],
                      defaults[setdiff(names(defaults),c("Q10","MaxCanopyLayers"))]),
            identical(pnet_succession_defaults(),defaults),
            err(pnet_succession_defaults(list(unknown=1))),
            err(pnet_succession_defaults(list(Q10=1,q10=2))),
            err(pnet_succession_defaults(list(Q10=NA_real_))),
            err(pnet_succession_defaults(list(Q10=c(1,2)))))
  # Prove automatic and explicit defaults generate the same complete inputs.
  explicit <- tables; explicit$generic_defaults <- defaults
  implicit <- tables; implicit$generic_defaults <- NULL
  custom <- tables; custom$generic_defaults <- d2
  dirs <- vapply(seq_len(3L),function(i)tempfile("defaults_test_"),character(1L))
  for(d in dirs)stopifnot(dir.create(d))
  writer <- get(".pnet_write_tables",ns)
  writer(named,explicit,seed,dirs[1L]); writer(named,implicit,seed,dirs[2L]); writer(named,custom,seed,dirs[3L])
  fs <- list.files(dirs[1L],recursive=TRUE)
  hashes <- function(d) unname(tools::md5sum(file.path(d,fs)))
  stopifnot(identical(fs,list.files(dirs[2L],recursive=TRUE)),identical(hashes(dirs[1L]),hashes(dirs[2L])))
  changed <- fs[hashes(dirs[1L])!=hashes(dirs[3L])]
  stopifnot(identical(changed,"defaults/1_PnETGenericDefaultParameters.txt"))
  check <- kv(file.path(dirs[3L],changed))
  stopifnot(isTRUE(all.equal(check$Q10,2.2)),isTRUE(all.equal(check$MaxCanopyLayers,4)))
  unlink(dirs,recursive=TRUE)
  # The existing independent comparison with the imported fixture now exercises
  # the automatic default profile, including spinup, growth and RNG.
  t <- pnet_succession_build(project=named,tables=implicit,seed=seed)
  a <- pnet_restore(config$checkpoint); b <- pnet_restore(t$checkpoint)
  rng <- get("pnet88_rng_native",ns)
  for(j in 0:2){
    stopifnot(identical(pnet_state(a),pnet_state(b)),identical(rng(a$handle),rng(b$handle)))
    stopifnot(identical(pnet_checkpoint(b),pnet_checkpoint(pnet_restore(pnet_checkpoint(b)))))
    if(j<2){pnet_step(a);pnet_step(b)}
  }
  stopifnot(err(pnet_succession_build(project=project,tables=within(tables,{community_map<-community_map[-1L,]}),seed=seed)))
  cat("PASS_V94_STANDARD_API_TABLES_RESTART_AND_RNG\n")
})
