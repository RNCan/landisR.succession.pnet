\name{pnet_succession_read}
\alias{pnet_succession_read}
\alias{pnet_succession_build}
\alias{pnet_succession_project}
\alias{pnet_succession_extension}
\alias{pnet_succession_disturbance}
\alias{pnet_succession_state}
\alias{pnet_succession_update}
\title{Standard LANDIS-R PnET succession interface}
\description{Import or build a PnET configuration, initialize the shared landscape with the generic Core initializer, and construct a succession extension. The established native engine remains authoritative.}
\usage{
pnet_succession_read(scenario_directory, defaults_directory)
pnet_succession_build(inputs = NULL, project = NULL, tables = NULL,
  seed = NULL, trace_file = NULL)
pnet_succession_project(succession)
pnet_succession_extension(succession, disturbances = NULL,
  forcing = NULL, reductions = FALSE,
  loss = c(wood = 0, root = 0, foliage = 0),
  enable_establishment = NULL, storage = c("persistent", "raw", "file"),
  checkpoint_directory = NULL, disturbance_effects = NULL)
pnet_succession_disturbance(extension, type = c("fire", "harvest", "bda", "custom"), ...)
pnet_succession_state(x, extension = "pnet")
pnet_succession_update(state, climate = NULL, species = NULL,
  defoliation = NULL, planting = NULL, exclude = NULL)
}
\arguments{
\item{storage}{Experimental boundary storage: raw (historical diagnostic), file (restore from disk each step), or persistent (default) (reuse the native session when available, with a file checkpoint at every boundary).}
\item{checkpoint_directory}{Optional diagnostic override. By default an automatic local directory is used. Files must remain accessible to runs and saved branches.}

\item{scenario_directory, defaults_directory}{Directories containing the supported scenario and default calibration files.}
\item{inputs}{Output of \code{pnet_succession_read()}. Do not mix with \code{project} and \code{tables}.}
\item{project}{A shared landscape project from Core. When constructing from tables, supply the full species catalogue and map codes.}
\item{tables}{Named list of R input tables; see Details.}
\item{seed}{Explicit nonnegative integer seed for the table path. For imported inputs the scenario seed is authoritative.}
\item{trace_file}{Optional new diagnostic filename for the native spinup only. Normal coupled growth uses checkpoint restoration without a trace.}
\item{succession}{Pointer-free configuration returned by \code{pnet_succession_build()}.}
\item{disturbances}{Optional named list of legacy ordered PnET disturbance adapters. Do not register them separately with Core.}
\item{disturbance_effects}{Candidate flat-list interface. Named list keyed by the disturbance IDs passed directly to landis_sim. Each value is a list of ecological arguments to pnet_native_disturbance (loss, dead_loss, loss_by_site, harvest_age_only, keep_journal, keep_receipts). An empty list explicitly accepts the historical defaults. Mutually exclusive with nested adapters or aggregate reductions.}
\item{forcing}{Optional function of inspected native state, Core simulation and year, returning a named list of forcing tables.}
\item{reductions, loss}{Opt-in aggregate external reductions, only in the non-ordered mode. See \code{\link{pnet_extension}}.}
\item{enable_establishment}{Optional ordered-mode reactivation callback. See \code{\link{pnet_ordered_extension}}.}
\item{extension}{A Core disturbance extension for the adapter, or the name of the PnET entry in a coupled run for state extraction.}
\item{type, ...}{Native disturbance type and arguments passed to \code{\link{pnet_native_disturbance}}.}
\item{x}{A configuration, native state, native checkpoint or coupled run.}
\item{state}{Initial configuration or live native state. For a coupled run use the forcing callback instead.}
\item{climate, species, defoliation, planting, exclude}{Forcing tables; see \code{\link{pnet_update}} for schemas and supported parameters.}
}
\details{
Use \code{landisR::landis_initialize(project, seed = config$metadata$seed, succession = config)} followed by \code{landisR::landis_sim()} with the PnET succession extension. Do not omit the extension: Core alone does not advance PnET physiology. The supplied project must match the initial state in grid, active cells, species order, calendar and seed. Descriptive ecoregion labels from \code{landis_read()} are normalized to decimal map codes and retained in \code{ecoregion_name}. Supply \code{ecoregion_map_code} when using descriptive labels. The read path preserves the full original species catalogue, including fire and vegetative traits.

The table path requires the following list elements: \code{start_year}, \code{latitude}, \code{seeding_algorithm} (WardSeedDispersal, NoDispersal or UniversalDispersal), \code{generic} (named scalar parameters), \code{pnet_species}, \code{pnet_ecoregions}, \code{soils}, \code{climate}, \code{communities}, \code{community_map}. Optional \code{generic_defaults} (defaults to \code{\link{pnet_succession_defaults}()} if omitted or NULL), \code{cohort_bin_size} and \code{output_sites} (site, row, col). Species in the Core project have columns species, longevity, maturity, shade_tolerance, fire_tolerance, effective_seed_distance, max_seed_distance, vegetative_probability, min_sprout_age, max_sprout_age, post_fire_regeneration. PnET species table starts with species followed by historical PnET parameter names. Ecoregion table starts with ecoregion (decimal code) and SoilType, followed by PnET parameters; omit ClimateFileName. Soil table starts with SoilType, Sand, clay, pctOM, densFactor. Climate is a named list by active ecoregion code, with Year (year or inclusive year range), Month, Tmax, Tmin, PAR, Prec, CO2, optional O3. Climate must cover spinup and simulation. Community table: community_code, species, age. Community map: cell_id, community_code, exactly one row per active cell. Community and active ecoregion codes are nonnegative signed 32-bit integers (0 through 2147483647). Ecoregion zero is reserved for inactive cells if any are present; community zero remains valid in active cells. Historical byte HEAD74 maps are preserved; wide codes use a private PNET32 intermediate map, not a LANDIS-II interchange format. An empty community has a map code but no cohort rows. The bundled historical generic defaults are used only when no explicit default table is supplied. Species, climate and soil calibrations are not inferred. The native reader validates the effective inputs and performs spinup. Temporary text and maps are removed after construction; their path is retained in the native checkpoint as provenance. Consequently different table builds need not have byte-identical checkpoints even if states and RNG are identical. See the installed \code{guide/tables_example.R} for a self-contained table example.

For a portable save use \code{pnet_succession_save()} and \code{pnet_succession_load()}; ordinary RDS files reference local checkpoints. Core's production run descriptors are not the same as coupled run objects. Do not serialize the live inputs pointer; build a configuration first. Updates on a configuration return a modified independent configuration; updates on a native state mutate the live pointer. Existing coupled runs must use the configured forcing callback. Older exports remain available for compatibility. The new R interfaces require qualification; native parity evidence from earlier versions does not automatically establish parity of every new input configuration.
}
\note{Default file-backed storage requires retaining boundary files and the complete coupled run. The optional live cache is consumed before mutation; after serialization or branching the immutable checkpoint is restored. File-backed runs are not self-contained RDS files. Do not edit or delete checkpoint files while they are referenced. The legacy raw mode is unchanged.}
\value{\code{read} returns native inputs; \code{build} returns a \code{pnet_succession_config} with checkpoint, project and metadata; \code{project} returns the Core landscape; \code{extension} returns a Core succession extension; \code{disturbance} returns an ordered adapter; \code{state} returns native physiological tables; \code{update} returns a modified configuration or the live state invisibly.}
\examples{
\dontrun{
d <- system.file("extdata", "ward16", package="landisR.succession.pnet")
cfg <- pnet_succession_build(pnet_succession_read(
  file.path(d, "scenario_inputs"), file.path(d, "defaults")))
project <- pnet_succession_project(cfg)
sim <- landisR::landis_initialize(project, seed=cfg$metadata$seed,
  succession=cfg)
run <- landisR::landis_sim(sim, steps=1L,
  extensions=list(pnet=pnet_succession_extension(cfg)))
pnet_succession_state(run)$sites
}
}

