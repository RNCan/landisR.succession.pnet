\name{pnet401_spinup_ten_years_cpp}
\alias{pnet401_spinup_ten_years_cpp}
\title{Experimental continuous 10-year PnET 4.0.1 single-cohort trajectory}
\description{Simulates the reference pinustro cohort from January 1651 to
December 1660 without using LANDIS-II output fluxes as forcings. Soil water,
snow, NSC, foliage, age, woody biomass and the RNG cursor are inherited between
calendar years.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_ten_years_cpp(...)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{\item{...}{120 chronological months of climate with the correct
historical day-of-year, reference seed, initial RNG offset, and physiological
parameters. See \code{02AB_tester_dix_cycles_PnET401_RGui.R} for the complete call.}}
\value{A list with \code{continued_years}, a 108-month data frame for
1652-1660 containing physiological and hydrological outputs, plus
\code{nextdouble_first_year}, \code{nextdouble_continued_years},
\code{rain_events_continued_years}, initial reference year state and final
state and RNG cursor.}
\details{Validation prototype for one cohort only. Assumes a single continuous
C# Grow segment with five canopy layers, eleven precipitation events and
annually repeated climate. Leap-year day-of-year corrections occur in 1652,
1656 and 1660. This is not a complete PnET SpinUp, does not simulate
recruitment or multi-cohort competition, and is not wired to landis_sim.
Individual random values after the first 256 samples of 1651 are not directly
validated against C# RNG traces. The corresponding RGui driver checks 20
scientific output variables for 108 additional months against historical C# files.}
\examples{\dontrun{
source("U:/YBoulanger/LANDIS/LANDIS_R/PNET/PNET401_Lot02_preparation/02AB_tester_dix_cycles_PnET401_RGui.R")
}}
