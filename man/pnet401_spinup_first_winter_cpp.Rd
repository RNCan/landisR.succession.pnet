\name{pnet401_spinup_first_winter_cpp}
\alias{pnet401_spinup_first_winter_cpp}
\title{PnET 4.0.1: coupled first four leafless months of a cohort}
\description{
Developer Rcpp kernel for a strictly limited, monthly state-carrying
January-April 1651 trajectory of one newly established cohort.
The observed RNG position before this SpinUp is supplied explicitly.
This is not an operational PnET-Succession extension or a complete SpinUp.
}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_first_winter_cpp(month, doy, tmin, tmax, prec, par0,
  seed, initial_rng_cursor, latitude, initial_nsc, woody_root_biomass,
  q10, psn_min, psn_opt, psn_max, maintenance_rate, sand, clay,
  organic_matter, density_factor, gravel, rooting_depth_mm,
  snow_sublim_fraction, prec_interception, precip_loss_fraction,
  precipitation_events, imax)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
  \item{month, doy}{Four consecutive months 1:4 and corresponding 15th-of-month days of year.}
  \item{tmin, tmax, prec, par0}{Four monthly weather observations from original historical inputs.}
  \item{seed}{MT19937 seed 546798046 for the reference test.}
  \item{initial_rng_cursor}{Exact number of already-consumed NextDouble calls, observed in lot 02U.}
  \item{latitude}{Latitude in degrees.}
  \item{initial_nsc, woody_root_biomass}{Initial cohort states.}
  \item{q10, psn_min, psn_opt, psn_max, maintenance_rate}{Species and model physiology parameters.}
  \item{sand, clay, organic_matter, density_factor, gravel}{Saxton-Rawls soil texture parameters.}
  \item{rooting_depth_mm}{Rooting depth in mm.}
  \item{snow_sublim_fraction, prec_interception, precip_loss_fraction}{Hydrological parameters.}
  \item{precipitation_events}{Exactly 11 events in this reference test.}
  \item{imax}{Exactly five sublayers in this reference test.}
}
\value{List containing monthly state table, exact NextDouble trace, canopy layer permutation, and terminal state and RNG cursor.}
\details{Developer kernel available after loading \code{src/pnet401_rcpp.cpp} with \code{Rcpp::sourceCpp()}. The operational \code{landis_sim()} interface is not implemented.}
\examples{
\dontrun{
source("02W_tester_premiere_trajectoire_couplee_PnET401_RGui.R")
}}
