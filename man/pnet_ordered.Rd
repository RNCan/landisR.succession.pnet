\name{pnet_ordered_extension}
\alias{pnet_ordered_extension}
\alias{pnet_disturbance}
\title{Ordered disturbance adapter for PnET succession}
\usage{
pnet_disturbance(extension, loss = c(wood=0, root=0, foliage=0),
  dead_loss = c(woody=0, litter=0),
  mode = c("site", "biomass", "age_only"), affected = NULL, loss_by_site = NULL,
  callbacks = NULL, regeneration = TRUE)
pnet_ordered_extension(state, disturbances, forcing = NULL,
  enable_establishment = NULL, storage = c("persistent", "raw", "file"),
  checkpoint_directory = NULL)
}
\arguments{
\item{storage}{Experimental boundary storage: raw (historical diagnostic), file (restore from disk each step), or persistent (default) (reuse the native session when available, with a file checkpoint at every boundary).}
\item{checkpoint_directory}{Optional diagnostic override. By default an automatic local directory is used. Files must remain accessible to runs and saved branches.}

\item{extension}{An existing Core disturbance extension, not a succession or output extension.}
\item{loss}{Named fractions of removed live wood, roots and foliage lost instead of transferred.}
\item{dead_loss}{Named fractions of preexisting woody debris and litter removed at each allocation or site visit, according to mode.}
\item{mode}{\code{site}: once per affected site before live transfers. \code{biomass}: each visited cohort, including zero-reduction callbacks. \code{age_only}: each removed cohort only, no partial reductions.}
\item{affected}{Optional function of \code{before, after, events, year} returning unique numeric active cell IDs (integer(0) if no visits). All changed cells must be included. Required in biomass mode; must enumerate sites actually visited by the disturbance.}
\item{loss_by_site}{Optional function of before, after, events, year, ids returning a data frame of cell_id, wood, root, foliage, woody and litter. All affected IDs must occur exactly once; fractions must be in [0,1]. Return a zero-row table for no affected sites. Overrides constant loss fractions.}
\item{callbacks}{Optional function of before, after, events, year returning the exact ordered allocation journal documented in \code{pnet_apply_callbacks}. Overrides aggregate loss and affected-cell reconstruction.}
\item{regeneration}{Enable historical PnET-owned deferred regeneration in explicit callback mode. Ignored by the legacy adapter.}
\item{forcing}{Optional function of state, simulation, year returning named arguments for \code{pnet_update()}, applied after all disturbances.}
\item{enable_establishment}{Optional deterministic function of simulation and year returning unique active cell IDs to reactivate before this step's disturbances, or integer(0). Only persistent native Harvest exclusions are removed; new exclusions in the same step take precedence. Default NULL preserves all persistent exclusions. Save the complete coupled run to preserve this state.}
\item{state}{Initial PnET landscape.}
\item{disturbances}{Nonempty named list of objects returned by \code{pnet_disturbance}, in actual execution order.}
}
\description{Executes a named sequence of disturbances before PnET succession, propagating native PnET cohort projections, pool transfers and RNG to each subsequent disturbance.}
\details{Native producers (\code{pnet_native_disturbance}) are recommended for historical Fire, Harvest and BDA coupling. Use the actual historical order in the named list. The permanent preparation hook consumes the shared RNG before the first disturbance and retains pending initialization in the year-zero run. Do not prepare BDA a second time. Autonomous Fire, Harvest, BDA, combined, serotiny, plantation, persistent exclusion and PlantOnly scenarios passed v92 Windows qualification. The generic site adapter remains a convention rather than historical parity; aggregate reconstruction is not equivalent to an exact native allocation journal. Repeated Harvest visits to the same site within one step remain rejected, and the legacy reader does not cover all prescriptions (including unqualified SingleRepeat import). A persistent Harvest exclusion remains until explicitly reactivated; a new exclusion in the same step takes precedence. Planting on an excluded site requires reactivation. The native checkpoint is authoritative; retain the complete coupled run, including nested disturbance states, pending RNG and exclusions. Do not also register the wrapped disturbances separately with \code{landisR::landis_sim}. Unwrapped external changes are rejected. Separate output extensions may be registered. Restart only at completed succession boundaries.}
\note{Default file-backed storage requires retaining boundary files and the complete coupled run. The optional live cache is consumed before mutation; after serialization or branching the immutable checkpoint is restored. File-backed runs are not self-contained RDS files. Do not edit or delete checkpoint files while they are referenced. The legacy raw mode is unchanged.}
\value{A disturbance specification or a Core succession extension.}
\examples{
\dontrun{
wrapped <- pnet_disturbance(fire, mode="age_only",
  loss=c(wood=.2,root=.1,foliage=.3))
run <- landisR::landis_sim(sim, steps=1,
  extensions=list(pnet=pnet_ordered_extension(state,list(fire=wrapped))))
s <- pnet_restore(run$extension_states$pnet$checkpoint)
}}
