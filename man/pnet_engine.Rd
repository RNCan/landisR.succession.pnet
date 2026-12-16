\name{pnet_engine}
\alias{pnet_read_engine}
\alias{pnet_build_engine}
\alias{pnet_step}
\alias{pnet_state}
\alias{pnet_finish}
\alias{pnet_run}
\title{Autonomous PnET succession engine}
\description{Read scenario inputs, perform spin-up, advance one succession interval at a time, and inspect the predicted landscape. No reference oracle is required.}
\usage{
pnet_read_engine(scenario_directory, defaults_directory)
pnet_build_engine(inputs, trace_file = NULL)
pnet_step(state)
pnet_state(state)
pnet_finish(state)
pnet_run(inputs, trace_file = NULL, progress = interactive())
}
\arguments{
\item{scenario_directory}{Directory containing the original LANDIS-II input files.}
\item{defaults_directory}{Directory containing the original PnET default tables.}
\item{inputs}{Object returned by \code{pnet_read_engine()}. Keep inputs unchanged until build.}
\item{trace_file}{Optional new file for validation predictions. Default: no trace.}
\item{state}{Live landscape object returned by \code{pnet_build_engine()} or \code{pnet_run()}.}
\item{progress}{Logical; display completed succession intervals.}
}
\value{\code{pnet_read_engine()} returns a \code{pnet_inputs} object with metadata; \code{pnet_build_engine()} and \code{pnet_run()} return a live \code{pnet_landscape} object. \code{pnet_step()} mutates that landscape and returns a phase summary. \code{pnet_state()} returns copied site and cohort tables and phase summaries. Biomass columns expose internal PnET state, not a landisR aboveground biomass layer. Pool rates and respiration are diagnostic. \code{pnet_finish()} closes the trace after the last step and invisibly returns the phase table.}
\details{The autonomous engine accepts the tested LANDIS-II v7 HEAD74 byte map subset and the private PNET32 intermediate map (nonnegative signed 32-bit identifiers from the R table builder), inactive and initially bare cells, three dispersal modes (WardSeedDispersal, NoDispersal and UniversalDispersal), IMAX=5, one to five canopy layers and thermal soils CLAY and SAND. The variable calendar, precipitation events, ecoregional latitude and WinterSTD are read from effective inputs. Only tested combinations are qualified; see the installed guide. Growth and RNG remain sequential. Caches are rebuilt from effective parameters at the appropriate phase boundary. Live pointers are mutable and alias when assigned to another R object. Serialize \code{pnet_checkpoint(state)}, not the live pointer. A failed step invalidates the session; restore a trusted earlier checkpoint. Interrupt checks occur between steps. Trace generation is for diagnostics and can be expensive.}
\examples{
folder <- system.file("extdata", "ward16", package = "landisR.succession.pnet")
inputs <- pnet_read_engine(file.path(folder, "scenario_inputs"),
                           file.path(folder, "defaults"))
state <- pnet_build_engine(inputs)
phase <- pnet_step(state)
cohorts <- pnet_state(state)$cohorts
state <- pnet_restore(pnet_checkpoint(state))
pnet_step(state)
pnet_finish(state)
}
