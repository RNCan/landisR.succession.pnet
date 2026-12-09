\name{pnet_spinup_birth_schedule}
\alias{pnet_spinup_birth_schedule}
\title{Schedule historical cohort births during PnET 4.0.1 SpinUp}
\usage{pnet_spinup_birth_schedule(inventory, start_year)}
\arguments{
\item{inventory}{A pnet_initial_inventory obtained from pnet_initial_inventory().}
\item{start_year}{LANDIS-II simulation starting year (integer).}
}
\value{A data.frame with cell_id, cohort_id, species, input_age, and birth_year.}
\description{Reconstructs the historical birth calendar from SiteCohorts.SpinUp.
It does not perform growth or initialize carbon pools.}
\examples{
\dontrun{
  params <- pnet_read("path/to/reference")
  model <- pnet_build(params)
  calendar <- pnet_spinup_birth_schedule(pnet_initial_inventory(model), 2000L)
}}
