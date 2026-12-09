\name{pnet401_first_active_carbon_closure_cpp}
\alias{pnet401_first_active_carbon_closure_cpp}
\title{Diagnostic-driven monthly carbon closure for first PnET spring flush}
\description{Checks a monthly NSC balance using externally supplied PnET
photosynthesis and maintenance respiration totals.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_first_active_carbon_closure_cpp(nsc_april, fol_april, fol_may,
  cfrac_biomass, maintenance_total, net_psn_total)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
 \item{nsc_april}{NSC at previous month end, gC/m2.}
 \item{fol_april,fol_may}{Previous and current foliage, gDW/m2.}
 \item{cfrac_biomass}{Fraction of foliage dry mass that is carbon.}
 \item{maintenance_total}{External monthly total maintenance respiration, gC/m2.}
 \item{net_psn_total}{External monthly net photosynthesis, gC/m2.}
}
\value{A data frame containing NSC at end of month, net C change,
and carbon allocated to foliage.}
\details{\strong{Important:} This is a diagnostic closure, NOT independent
photosynthesis simulation. The script for lot 02J supplies net photosynthesis
and maintenance from LANDIS-II CSV output.}
\examples{
\dontrun{
 pnet401_first_active_carbon_closure_cpp(6.432642,0,10.44136,
   0.45,0.396337,2.848675)
}}
