\name{pnet_state_template}
\alias{pnet_state_template}
\title{Create an explicitly uninitialized PnET physiological sidecar}
\usage{pnet_state_template(cohort_id, cell_id)}
\arguments{
\item{cohort_id}{Cohort IDs, ordered as the shared landisR CSR rows.}
\item{cell_id}{Active landscape cell IDs, ordered as the shared landisR landscape.}}
\value{A \code{pnet_physiology_state} list with \code{initialized = FALSE} and unfilled NA physiological fields.}
\description{Allocates an alignment scaffold for PnET-specific variables only. Not a scientific initialization and must not be used for growth or disturbance simulation.}
\details{Fields are provisional and their exact definitions and C# initialization require verification against PnET-Succession 4.0.1 source. No copy of cohort biomass, species or age is stored.}
\examples{
s <- pnet_state_template(cohort_id = 1:3, cell_id = 1:2)
stopifnot(!s$initialized)
}
