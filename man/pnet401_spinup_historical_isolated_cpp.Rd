\name{pnet401_spinup_historical_isolated_cpp}
\alias{pnet401_spinup_historical_isolated_cpp}
\title{PnET 4.0.1: long single-cohort isolated diagnostic}
\description{Compile with Rcpp::sourceCpp(). Replays monthly physiological growth from January 1651 to the requested December (up to 350 years of climate), carrying water, snow, carbon, biomass, age and random-state counter. Does not implement competing cohorts or full community SpinUp.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_historical_isolated_cpp(...)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{\item{...}{Same parameter list as pnet401_spinup_ten_years_cpp, except all climate vectors can be 120 to 4200 months long in chronological full years beginning in 1651.}}
\value{A list containing continued_years, random traces, final states, and scope. The historical model reference is not used as physiological forcing.}
\note{Do not treat an isolated 349-year trajectory as qualification of LANDIS-II multi-cohort SpinUp or RNG parity.}
