\name{pnet_check_alignment}
\alias{pnet_check_alignment}
\title{Check alignment between PnET state and the central CSR}
\usage{pnet_check_alignment(state, cohort_id, cell_id)}
\arguments{
\item{state}{An uninitialized or initialized PnET sidecar state.}
\item{cohort_id}{Cohort IDs in live shared CSR order.}
\item{cell_id}{Cell IDs in shared landscape order.}}
\value{\code{TRUE} if aligned, otherwise an error.}
\description{Rejects mismatched cohort and cell ordering before any future physiological state handoff.}
\examples{
s <- pnet_state_template(1:3, 1:2)
pnet_check_alignment(s, 1:3, 1:2)
}
