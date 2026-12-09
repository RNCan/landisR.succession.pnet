\name{pnet_core_initialize}
\alias{pnet_core_initialize}
\alias{pnet_extension}
\title{PnET adapter for the shared LANDIS-R landscape}
\usage{
pnet_core_initialize(state)
pnet_extension(state, reductions = FALSE,
  loss = c(wood=0, root=0, foliage=0), forcing = NULL, storage = c("persistent", "raw", "file"),
  checkpoint_directory = NULL)
}
\arguments{\item{state}{Initial live PnET landscape (time zero).}
\item{reductions}{Opt in to one aggregate external cohort reduction per step.}
\item{loss}{Named fractions of removed wood, roots and foliage lost rather than transferred to dead pools.}
\item{forcing}{Optional function of \code{state, simulation, year} returning a named list of arguments for \code{pnet_update()}, or an empty list.}
\item{storage}{Experimental boundary storage: raw (historical diagnostic), file (restore from disk each step), or persistent (default) (reuse the native session when available, with a file checkpoint at every boundary).}
\item{checkpoint_directory}{Optional diagnostic override. By default an automatic local directory is used. Files must remain accessible to runs and saved branches.}
}
\description{Construct a shared Core landscape with aboveground biomass projected from the PnET state, and an external succession extension for \code{landisR::landis_sim}.}
\note{Default file-backed storage requires retaining boundary files and the complete coupled run. The optional live cache is consumed before mutation; after serialization or branching the immutable checkpoint is restored. File-backed runs are not self-contained RDS files. Do not edit or delete checkpoint files while they are referenced. The legacy raw mode is unchanged.}
\value{A \code{landisR_simulation} or \code{landisR_extension}, respectively.}
\details{The shared Core catalogue and grid are constructed from PnET metadata. The Core stores projected integer aboveground biomass in g/m2 (rounded aboveground wood plus truncated foliage); the native physiological checkpoint is authoritative. External aggregate reductions must be explicitly enabled and must not insert cohorts or increase biomass. The aggregate adapter is not a substitute for the ordered native disturbance protocol (\code{pnet_ordered_extension}). Core deferred regeneration is not supported by this aggregate adapter. Do not call the internal Core growth step for PnET. For a portable save use \code{pnet_succession_save} and \code{pnet_succession_load}. Ordinary RDS files reference local checkpoints. Resume with \code{landisR::landis_sim} at completed succession boundaries. The option \code{options(landisR.pnet.projection_threads = 1L)} controls read-only projection independently for each R process. Values 2 to 64 require an OpenMP-enabled build; parallel work is used for at least 256 selected sites. Growth, reproduction and RNG remain sequential. The default one thread is recommended for concurrent independent replicates.}
\examples{
\dontrun{
x <- pnet_read_engine("scenario_inputs", "defaults")
s <- pnet_build_engine(x)
sim <- pnet_core_initialize(s)
run <- landisR::landis_sim(sim, steps=2,
  extensions=list(pnet=pnet_extension(s)))
saveRDS(run,"run.rds")
run <- landisR::landis_sim(readRDS("run.rds"), steps=3)
}}
