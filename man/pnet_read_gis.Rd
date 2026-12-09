\name{pnet_read_gis}
\alias{pnet_read_gis}
\title{Read the tested 8-bit LANDIS-II v7 HEAD74 map subset}
\usage{pnet_read_gis(path)}
\arguments{\item{path}{Path to an 8-bit HEAD74 .gis file.}}
\value{An integer matrix in raster row-column order.}
\description{Reads the binary HEAD74 format observed in the PnET 4.0.1 reference. Rejects unsupported GIS variants. No GIS package is required.}
\details{Import-only; does not allocate or modify a shared landisR forest state.}
\examples{
path <- system.file("extdata", "pnet401", "ecoregions.gis", package = "landisR.succession.pnet")
if (nzchar(path)) dim(pnet_read_gis(path))
}
