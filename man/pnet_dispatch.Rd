\name{pnet_read}
\alias{pnet_read}
\alias{pnet_build}
\title{Read and build PnET configurations or autonomous landscapes}
\description{Compatibility entry points for the historical configuration reader and the autonomous engine. Supply a defaults directory to select the engine; the original one-directory call retains its structural behavior.}
\usage{
pnet_read(dossier = NULL, scenario = "scenario.txt",
          scenario_directory = NULL, defaults_directory = NULL)
pnet_build(params = NULL, species = NULL, ecoregions = NULL,
           pnet_species = NULL, pnet_ecoregions = NULL,
           generic = NULL, climate = NULL, initial_communities = NULL,
           ecoregions_map = NULL, communities_map = NULL,
           scenario = NULL, config = NULL, output_sites = NULL,
           inputs = NULL, trace_file = NULL)
}
\arguments{
\item{dossier,scenario_directory}{Scenario directory (use only one).}
\item{scenario}{Legacy scenario filename for reading, a scenario settings list for building, or a defaults directory in the two-positional-argument engine call.}
\item{defaults_directory}{Directory of original PnET default tables, selecting the autonomous reader.}
\item{params,inputs}{Legacy parameters or autonomous inputs returned by the reader.}
\item{species,ecoregions,pnet_species,pnet_ecoregions,generic,climate,initial_communities,ecoregions_map,communities_map,config,output_sites}{Legacy configuration tables and settings; see \code{pnet_build_legacy}.}
\item{trace_file}{Optional new file for autonomous engine validation predictions.}
}
\value{A legacy configuration or autonomous inputs/landscape, according to the selected mode.}
\seealso{\code{\link{pnet_read_legacy}}, \code{\link{pnet_build_legacy}}, \code{\link{pnet_read_engine}}, \code{\link{pnet_core_initialize}}}
