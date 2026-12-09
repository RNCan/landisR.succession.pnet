\name{pnet401_spinup_first_annual_cpp}
\alias{pnet401_spinup_first_annual_cpp}
\title{Prototype PnET 4.0.1: first annual trajectory of one cohort}
\description{Reproduces January through December of the first historical SpinUp year of one newly born pinustro cohort, with explicit RNG offset, active-season physiology, autumn foliage loss, December woody turnover, carbon allocation and aging. This is not a full PnET succession extension.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_first_annual_cpp(...)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{\item{...}{Monthly climate vectors and physiological, hydrological and RNG parameters. See the executable lot 02Z RGui script for the currently supported parameter set.}}
\value{A list with \code{monthly} (12 months of hydrology and physiological fluxes), \code{annual} (cohort biomass, age, senescence and allocation), RNG values and final state.}
\details{Restricted to one cohort and five sublayers. The observed offset applies only to the instrumented reference SpinUp. The standalone C++ test passes; the RGui qualification must be run separately.}
