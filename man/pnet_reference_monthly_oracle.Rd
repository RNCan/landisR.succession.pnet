\name{pnet_reference_monthly_oracle}
\alias{pnet_reference_monthly_oracle}
\title{Construct a read-only monthly physiological oracle}
\usage{pnet_reference_monthly_oracle(index, through_year = NULL)}
\arguments{
\item{index}{Result of pnet_reference_cohort_index().}
\item{through_year}{Optional final year of the reference simulation.}}
\value{A list with \code{coverage} and \code{monthly} data.frames.}
\description{Imports and validates observed PnET 4.0.1 monthly diagnostic CSVs for future R/Rcpp numerical comparisons. It does not implement physiological calculations.}
