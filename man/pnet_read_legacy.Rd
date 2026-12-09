\name{pnet_read_legacy}
\alias{pnet_read_legacy}
\title{Read a historical LANDIS-II PnET-Succession 4.0.1 scenario}
\usage{pnet_read_legacy(dossier, scenario = "scenario.txt")}
\arguments{
  \item{dossier}{Directory containing the LANDIS-II scenario and linked files.}
  \item{scenario}{Scenario filename, default \code{scenario.txt}.}
}
\value{A \code{pnet_parameters} list containing \code{scenario},
\code{config}, \code{species}, \code{ecoregions},
\code{pnet_species}, \code{pnet_ecoregions}, \code{generic},
\code{climate}, \code{initial_communities}, \code{output_sites},
and paths to the two input GIS maps.}
\description{Imports the historical v4.0.1 scenario parameter files with
invariant-dot numeric interpretation and the LANDIS-II thousands separators.
The version does not yet execute any physiology or initialize CSR cohorts.}
\details{The routine resolves filenames without case sensitivity, to accommodate
historical Windows scenarios. Maps are returned as paths; they are not read.}
\examples{
dossier <- system.file("extdata", "pnet401", package = "landisR.succession.pnet")
p <- pnet_read_legacy(dossier)
nrow(p$species)
nrow(p$pnet_species)
length(p$climate)
}
