\name{pnet401_first_foliage_cpp}
\alias{pnet401_first_foliage_cpp}
\title{PnET 4.0.1 first spring foliage allocation subkernel (development)}
\description{
Reproduces a constrained first spring foliage flush from the PnET-Succession
v4.0.1 C# code, for cohorts with no foliage, no prior defoliation and no cold kill.
Maintenance respiration is subtracted from the first subcanopy layer before
foliage is allocated. This is not a full monthly succession step.
}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_first_foliage_cpp(nsc_before, biomass, active_fraction,
  frac_fol, cfrac_biomass, maint_coefficient, tmin, leaf_on_min_t,
  slwmax, slwdel, month, imax)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
  \item{nsc_before}{gC per m2, end of preceding month.}
  \item{biomass}{gDW per m2, root plus wood.}
  \item{active_fraction}{Active woody biomass fraction, 0 to 1.}
  \item{frac_fol}{Foliage fraction for the first year.}
  \item{cfrac_biomass}{Carbon mass fraction of foliage, 0 to 1.}
  \item{maint_coefficient}{Monthly temperature-adjusted maintenance coefficient.}
  \item{tmin}{Minimum temperature for current month, Celsius.}
  \item{leaf_on_min_t}{Minimum temperature threshold for leaf-on, Celsius.}
  \item{slwmax,slwdel}{Specific leaf mass parameters used by PnET LAI.}
  \item{month}{Month number. Constrained to January-May.}
  \item{imax}{Number of canopy sublayers.}
}
\value{A data frame of first maintenance, ideal foliage, actual foliage,
foliage carbon cost, NSC after first allocation, cumulative LAI and leaf-on flag.
All vector arguments must have identical lengths.}
\details{Compiled for development via \code{Rcpp::sourceCpp()}, not an installed
public package API. Only the first-subcanopy-layer physiological sequence is
reproduced; active net photosynthesis is not calculated here.}
\examples{
\dontrun{
  pnet401_first_foliage_cpp(6.432642, 140, 0.9944156,
    0.075, 0.45, 0.00283098, 4.91, 3, 185, 0, 5L, 5L)
}}
