\name{pnet_initial_inventory}
\alias{pnet_initial_inventory}
\title{Expand LANDIS-II communities into an initial cohort inventory}
\usage{pnet_initial_inventory(model)}
\arguments{\item{model}{A \code{pnet_model_config} from \code{pnet_build()}.}}
\value{A \code{pnet_initial_inventory} list containing \code{cells}, \code{cohorts}, and 0-based \code{offsets}.}
\description{Builds a deterministic, ephemeral import table in row-major cell order. Biomass and physiological pools are deliberately not inferred from ages. The actual forest state must be stored in the single shared landisR CSR.}
\examples{
dossier <- system.file("extdata", "pnet401", package = "landisR.succession.pnet")
if (nzchar(dossier)) {
  inv <- pnet_initial_inventory(pnet_build(pnet_read(dossier)))
  nrow(inv$cohorts)
}
}
