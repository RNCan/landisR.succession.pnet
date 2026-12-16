# PnET-Succession in LANDIS-R: user guide

ARCH09B candidate version 0.0.0.9053. Historical evidence below concerns earlier versions. The v108 Windows Core-only qualification passed; the historical evidence below also includes earlier engine versions. Real disturbances must be requalified and the final R checks completed before publication.

## Preferred standard API (v94 candidate)

Use `pnet_succession_read()` and `pnet_succession_build()` for imported scenarios, or build directly from a Core landscape and R tables. The built configuration is pointer-free. Pass it to `landis_initialize(..., succession=...)` and use `pnet_succession_extension()` in `landis_sim()`. The explicit seed must match the scenario seed. The original APIs below remain available for compatibility and diagnostics.

```r
# Standard public API. No LANDIS-II installation required.
library(landisR)
library(landisR.succession.pnet)
d <- system.file("extdata", "ward16", package = "landisR.succession.pnet")
inputs <- pnet_succession_read(file.path(d,"scenario_inputs"), file.path(d,"defaults"))
succession <- pnet_succession_build(inputs)
project <- pnet_succession_project(succession)
sim <- landis_initialize(project,seed=succession$metadata$seed,succession=succession)
run <- landis_sim(sim,steps=1L,extensions=list(pnet=pnet_succession_extension(succession)),progress=FALSE)
f <- tempfile("pnet_bundle_")
pnet_succession_save(run, f)
run <- landis_sim(pnet_succession_load(f), steps=1L, progress=FALSE)
print(utils::head(landis_state(run$simulation,"cohorts")))
print(utils::head(pnet_succession_state(run)$sites))
```

For a fully R-defined scenario see `tables_example.R`. Omit `generic_defaults` to use the 51 historical defaults bundled with PnET, or inspect them using `pnet_succession_defaults()`. To customize a complete default profile, use `pnet_succession_defaults(overrides = list(Q10=2.2))` and assign the result to `tables$generic_defaults`. The scenario-specific `generic` and calibrated species, soil and climate tables are still required; the defaults are not a species calibration. The table builder writes temporary native-reader inputs, validates them with the same engine, spins up once and retains a checkpoint. The temporary community path is serialized as provenance. A different path may change checkpoint bytes without changing the state. See `?pnet_succession_read` for the required schema and tested-scope restrictions. Core's `landis_save_run()` and `landis_load_run()` handle production run descriptors, not `landisR_coupled_run`; use `pnet_succession_save()` and `pnet_succession_load()` instead for portable coupled runs. Ordinary RDS files retain local checkpoint paths and are not self-contained. Do not omit the succession extension. Native disturbance adapters are now exposed through `pnet_succession_disturbance()`, and the ordered list is supplied to `pnet_succession_extension(..., disturbances=...)`. The old names below are compatibility/advanced examples. The v108 Core-only interface passed Windows qualification; requalification with real native disturbances remains pending.

## 1. Model setup and input contract

The autonomous engine reads historical LANDIS-II v7 scenarios and original PnET default tables. Supply both `scenario_directory` and `defaults_directory`. The default tables must match the intended calibration; the engine does not download climate or infer missing inputs. The scenario defines the simulation duration, timestep, cell length, random seed, species/ecoregions, initial communities and raster maps. PnET inputs include species and ecoregional physiology, monthly climate, soil settings and disturbance reduction fractions. `pnet_read_gis()` supports the tested 8-bit HEAD74 map subset. Thermal soil types qualified here are CLAY and SAND; IMAX=5 and one to five canopy layers. Other configurations require further validation.

The legacy one-directory call `pnet_read(folder)` returns structural parameters, not a live engine. `pnet_build_legacy()` can assemble tables and map matrices, but does not simulate physiology. Use `pnet_read_engine()` and `pnet_build_engine()` explicitly for new workflows.

## 2. Autonomous simulation

```r
library(landisR.succession.pnet)
d <- system.file("extdata", "ward16", package = "landisR.succession.pnet")
x <- pnet_read_engine(file.path(d, "scenario_inputs"), file.path(d, "defaults"))
s <- pnet_build_engine(x)
initial <- pnet_checkpoint(s)
pnet_step(s)                         # year 10
z <- pnet_state(s)                    # site/cohort/phase tables
saveRDS(pnet_checkpoint(s), "year10.rds")
s <- pnet_restore(readRDS("year10.rds"))
pnet_step(s)                         # year 20
pnet_finish(s)
```

Use `pnet_run(x, progress=FALSE)` to run the full scenario. Optional `trace_file` must be a new filename. Traces are expensive diagnostic outputs, not needed for ordinary simulations. An assignment such as `b <- s` aliases the same live C++ pointer. `pnet_restore(initial)` creates an independent state. Checkpoints contain effective inputs, physiological pools, full RNG and phase history. Only restore trusted checkpoints. Do not save a live external pointer with `saveRDS`.

## 3. Core integration

```r
s <- pnet_restore(initial)           # at year zero
sim <- pnet_core_initialize(s)
run <- landisR::landis_sim(sim, steps=1L,
  extensions=list(pnet=pnet_extension(s)), progress=FALSE)
pnet_succession_save(run, "coupled_bundle")
run <- landisR::landis_sim(pnet_succession_load("coupled_bundle"), steps=1L, progress=FALSE)
forest <- landisR::landis_state(run$simulation, "cohorts")
physiology <- pnet_state(pnet_restore(run$extension_states$pnet))
```

Core biomass is projected integer aboveground biomass in g/m2. Native physiological tables expose internal pools, not interchangeable with aboveground biomass. Use actual variable semantics and units. The entire coupled run must be saved, especially with ordered disturbances. In the ordered adapter the native checkpoint is `run$extension_states$pnet$checkpoint`, not the full extension-state list. The simulation duration and timestep are set by inputs; `steps` counts intervals, not years. Use `landis_sim()` for the PnET succession extension, not a direct Core growth call.

## 4. Ordered disturbances

Qualified versions: landisR 0.1.0.9017, landisR.fire 0.1.0.9029, landisR.harvest 0.0.0.9040, landisR.bda 0.0.0.9017. These are optional producers, not dependencies required for standalone PnET. Construct the original extensions using their own package APIs. Use actual fractions from the intended historical `DisturbanceReductions.txt` (wood, root, foliage, woody debris and litter losses). The following template assumes `fire`, `harvest`, `bda` and each loss vector were prepared for the same Core grid and species catalogue:

```r
wrapped <- list(
  fire = pnet_native_disturbance(fire, "fire", loss=fire_live, dead_loss=fire_dead),
  harvest = pnet_native_disturbance(harvest, "harvest", loss=harvest_live,
    dead_loss=harvest_dead, harvest_age_only=age_only_prescriptions),
  bda = pnet_native_disturbance(bda, "bda", loss=bda_live, dead_loss=bda_dead))
s <- pnet_restore(initial)
sim <- pnet_core_initialize(s)
run <- landisR::landis_sim(sim, steps=1L,
  extensions=list(pnet=pnet_ordered_extension(s, wrapped)), progress=FALSE)
```

Use the exact intended execution order, rather than assuming that all historical scenarios have Fire, Harvest and BDA in this order. Do not register wrapped disturbance extensions separately. The shared Core RNG must continue the native RNG. Native BDA automatically prepares its calendar before the first disturbance and persists the pending initialization. Do not call `bda_prepare_coupling()` separately in this path. Fire should use `rng_mode="landis_v7"` and `stochastic_serotiny=FALSE` (PnET owns regeneration). Harvest must use `allocation_mode="landis_compatible"`; `harvest_age_only` names the prescriptions using the age-only historical interface. The generic `pnet_disturbance()` and `pnet_disturbance_cells()` adapters have more limited guarantees. Advanced custom producers can use an exact ordered `pnet_apply_callbacks()` journal; a journal must come from actual allocation decisions, not from aggregate differences. See the function help for schema and units.

Native Harvest PlantOnly passes planting directives without manufacturing biomass callbacks. In the historical test, all eight admissible cells were planted per step with zero harvested area and biomass. The historical Biomass Harvest 4.4 reported total was twice the actual species-level removal in two age-only examples; LANDIS-R retains actual removals. Persistent `PreventEstablishment` exclusions remain until explicit reactivation. A new exclusion in the same step takes precedence. Repeated Harvest visits to the same site within a step remain rejected; full SingleRepeat import is not qualified.

## 5. Dynamic management and climate

`pnet_update(state, climate=..., species=..., defoliation=..., planting=..., exclude=...)` modifies a live state at a completed boundary. Climate: ecoregion_code (character), year, month, tmin, tmax, par, co2, o3, prec (all six climate values required for each future record). Species: species, parameter, value; supported names EstRad, EstMoist, MaxPest, ColdTol, AmaxA, AmaxB. Species changes persist. Structural changes are rejected. Defoliation: row, col, species, age, fraction [0,1]. Planting: row, col, species. Temporary exclusion: row, col. Manual directives last for the next succession step; they differ from persistent Harvest exclusions. See `?pnet_update` for details. An optional forcing callback of `(state, simulation, year)` returns a named list of arguments to `pnet_update()` after disturbances and before growth (the `state` argument supplied to the callback is an inspected state, not a live pointer). The ordered adapter also accepts `enable_establishment=function(simulation,year) ...` returning unique active integer cell IDs or `integer(0)` for persistent Harvest reactivation. Save the full coupled run to retain these states. No RNG is consumed by deterministic forcing updates themselves.

## 6. Performance settings

`options(landisR.pnet.projection_threads=1L)` is the default. Multiple independent monothread R processes are recommended for ensembles; optional 2 to 64 threads affect the read-only projection only, require OpenMP and apply above a 256-selected-site threshold. Growth and RNG are sequential. Restore a trusted initial checkpoint for scenarios that genuinely share initial inputs and seed. Different seeds require their own spinup for historical reproducibility. Avoid trace files and unnecessary snapshots during benchmarks.

## 7. Qualification, limits and interpretation

v92 Windows: 7/7 qualification blocks passed; 10 autonomous historical scenarios yielded 2,563,140 exact field comparisons. Fire, Harvest, BDA and combined scenarios included restart checks. NoDispersal, UniversalDispersal, serotiny, plantation, exclusion and PlantOnly were additionally qualified. Reactivation and projection are tested LANDIS-R protocols. The ordinary Biomass Succession regression passed its tested scope; this is not a universal proof. The eleven native historical v91 checks included six conditional disturbance replays plus stress histories; conditional replay does not mean autonomous disturbance decisions. No general guarantee is made for untested inputs.

| Ward active cells | C# v90 median (s) | R 9039 v92 median (s) | Ratio |
|---:|---:|---:|---:|
| 256 | 21.15 | 1.28 | 16.52 |
| 4096 | 129.99 | 7.67 | 16.95 |
| 16384 | 618.91 | 29.67 | 20.86 |

Each median uses three repeats; the campaigns were separate on the same host and CPU load was not controlled. The R benchmark compares final checkpoint hashes across R versions and repeats, not every C# state on these large landscapes. The comparison of R 9038 against R 9039 in v92 had only one baseline repeat. Do not extrapolate the ratios automatically to a million cells, centuries or simultaneous ensembles. Full R CMD check and final release-candidate qualification are pending.

## 8. Function index

See `api.csv` in this directory for every exported function, its category, help topic and short role. Public simulation functions, legacy input helpers, diagnostics and advanced protocols are distinguished. Internal Rcpp diagnostic kernels are not a public simulation API. See `NOTICE` for provenance. The source fixture redistribution and maintainer metadata must be confirmed before publication.

## Automatic storage and portable saves

Normal use requires no `storage` or `checkpoint_directory` argument. The native session is reused when possible; immutable boundary files are authoritative for branching and error recovery. On Windows the default root is `%LOCALAPPDATA%/landisR_pnet/boundaries`; on other platforms it is the package user cache. Files accumulate and must not be removed while any run or ordinary RDS refers to them. An explicit portable save is a new directory containing all required native checkpoints and the R object. Move it as a whole; load only trusted bundles and use compatible packages. Do not delete the bundle while a loaded object refers to it. No automatic cleanup or disk-space ceiling is claimed.

### R-defined wide map codes
The table builder accepts nonnegative signed 32-bit community and active ecoregion codes (0..2147483647). Ecoregion zero remains reserved for inactive cells in a mixed active/inactive grid. The private PNET32 bridge is not a LANDIS-II file format. Historical HEAD74 GIS import remains byte-only. A large number of distinct communities may increase spinup cost.
