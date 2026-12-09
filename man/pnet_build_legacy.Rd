\name{pnet_build_legacy}
\alias{pnet_build_legacy}
\title{Build a validated PnET-Succession 4.0.1 model configuration}
\usage{
pnet_build_legacy(params = NULL, species = NULL, ecoregions = NULL,
           pnet_species = NULL, pnet_ecoregions = NULL,
           generic = NULL, climate = NULL, initial_communities = NULL,
           ecoregions_map = NULL, communities_map = NULL,
           scenario = NULL, config = NULL, output_sites = NULL)
}
\arguments{
\item{params}{Optional \code{pnet_parameters} object from \code{pnet_read()}.}
\item{species}{LANDIS-II species data frame.}
\item{ecoregions}{LANDIS-II ecoregions data frame.}
\item{pnet_species}{Species physiology parameter table.}
\item{pnet_ecoregions}{Ecoregion PnET parameter table.}
\item{generic}{Named list of generic physiological parameters.}
\item{climate}{Named list of monthly climate tables.}
\item{initial_communities}{Initial community cohorts with map_code, species and age.}
\item{ecoregions_map}{Integer code matrix or .gis HEAD74 file path.}
\item{communities_map}{Integer code matrix or .gis HEAD74 file path.}
\item{scenario}{Named list of LANDIS-II scenario settings.}
\item{config}{Named list of PnET options.}
\item{output_sites}{Optional table of diagnostic sites.}
}
\value{A \code{pnet_model_config} configuration object with validated parameter tables and raster code matrices.}
\description{Assembles PnET data from the legacy reader or directly from R data frames and matrices. Does not initialize biomass, perform photosynthesis or create a succession extension.}
\examples{
dossier <- system.file("extdata", "pnet401", package = "landisR.succession.pnet")
if (nzchar(dossier)) {
  params <- pnet_read(dossier)
  m <- pnet_build_legacy(params)
  dim(m$ecoregions_map)
}
}
