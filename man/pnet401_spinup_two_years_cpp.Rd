\name{pnet401_spinup_two_years_cpp}
\alias{pnet401_spinup_two_years_cpp}
\title{Experimental two-year PnET 4.0.1 single-cohort SpinUp trajectory}
\description{Reproduces 1651-1652 monthly soil water, snow, photosynthesis,
NSC and woody biomass for one reference white-pine cohort. The 1651 end
state, including RNG cursor, is carried forward into 1652 without using
LANDIS-II output variables as model forcings.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_two_years_cpp(...)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{\item{...}{Monthly climate for exactly January 1651 to December 1652,
reference seed and measured initial RNG cursor, historical species/soil/climate
parameters. See \code{02AA_tester_deux_cycles_PnET401_RGui.R} for all arguments.}}
\value{A list containing \code{second_year} (12 predicted months),
\code{nextdouble_first_year}, \code{nextdouble_second_year},
end-of-year states, age, and RNG cursors.}
\details{Restricted validation prototype, not a general PnET SpinUp engine.
One cohort, no ozone, no defoliation, no permafrost, no recruitment, five
canopy layers, and eleven precipitation events. Calendar day-of-year in leap
1652 differs from the model's fixed 28-day February for some monthly processes.
Only the first 256 RNG values of 1651 are directly checked against C# samples;
1652 RNG positions are inferred from faithfully translated calls but are
not sampled directly in the current reference. No landis_sim integration.}
\examples{\dontrun{
source("U:/YBoulanger/LANDIS/LANDIS_R/PNET/PNET401_Lot02_preparation/02AA_tester_deux_cycles_PnET401_RGui.R")
}}
