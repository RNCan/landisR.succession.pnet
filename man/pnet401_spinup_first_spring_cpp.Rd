\name{pnet401_spinup_first_spring_cpp}
\alias{pnet401_spinup_first_spring_cpp}
\title{PnET 4.0.1: continuous first five months of a newly established cohort}
\description{Developer Rcpp kernel restricted to January-May 1651 for the reference
single-cohort site. The fifth month includes independently computed first foliage,
light extinction, active photosynthesis, soil water and transpiration. Not a full
SpinUp or operational succession extension.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_first_spring_cpp(month, doy, tmin, tmax, prec, par0,
  seed, initial_rng_cursor, latitude, initial_nsc, woody_root_biomass,
  q10, psn_min, psn_opt, psn_max, maintenance_rate, sand, clay,
  organic_matter, density_factor, gravel, rooting_depth_mm,
  snow_sublim_fraction, prec_interception, precip_loss_fraction,
  leakage_fraction, precipitation_events, imax, co2, frac_fol,
  fr_active_wood, cfrac_biomass, slwmax, slwdel, halfsat,
  co2_halfsat_effect, extinction, fol_n, amax_a, amax_b,
  dvpd1, dvpd2, h3, h4, psn_age_red, leaf_on_min_t, age, longevity)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
  \item{month, doy}{January to May, days of year at the middle of each month.}
  \item{tmin, tmax, prec, par0}{Five original climate observations.}
  \item{seed, initial_rng_cursor}{Seed and exact starting count from instrumented C#.}
  \item{latitude}{Latitude of the original site.}
  \item{initial_nsc, woody_root_biomass}{Initial cohort carbon and woody biomass.}
  \item{q10, psn_min, psn_opt, psn_max, maintenance_rate}{Species physiology.}
  \item{sand, clay, organic_matter, density_factor, gravel}{Saxton-Rawls texture.}
  \item{rooting_depth_mm, snow_sublim_fraction, prec_interception, precip_loss_fraction, leakage_fraction}{Soil and precipitation parameters.}
  \item{precipitation_events, imax}{Exactly 11 events and five sublayers in this test.}
  \item{co2, frac_fol, fr_active_wood, cfrac_biomass, slwmax, slwdel, halfsat, co2_halfsat_effect, extinction, fol_n, amax_a, amax_b, dvpd1, dvpd2, h3, h4, psn_age_red, leaf_on_min_t}{Species-level first-month active physiology.}
  \item{age, longevity}{Age 1 and LANDIS-II species longevity.}
}
\value{A list with a five-month state table, 120 sampled RNG values, the rain-event allocation of May, and the final water, snow, NSC and RNG cursor.}
\details{Available only after using \code{Rcpp::sourceCpp()} on the development source. Strictly limited to the reference case; does not integrate a shared CSR landscape or \code{landis_sim()}.}
\examples{
\dontrun{
source("02X_tester_transition_mai_couplee_PnET401_RGui.R")
}}
