\name{pnet401_spinup_first_summer_cpp}
\alias{pnet401_spinup_first_summer_cpp}
\title{Premiere trajectoire mensuelle continue de janvier a septembre (prototype PnET 4.0.1)}
\description{Pilote de validation Rcpp reproduisant les etats d'une cohorte pinustro depuis janvier jusqu'a septembre 1651. Calcule les flux et l'eau du sol sans forcer leurs sorties C#; etat initial RNG externe mesure dans 02U. Fonction chargee avec Rcpp::sourceCpp, pas encore une API de package installee.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_spinup_first_summer_cpp(month, doy, tmin, tmax, prec, par0,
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
\item{month, doy}{Vecteurs de neuf mois consecutifs (1 a 9) et jours de l'annee.}
\item{tmin, tmax, prec, par0}{Vecteurs des climats historiques originaux.}
\item{seed, initial_rng_cursor}{Graine fixe et position RNG instrumentee au SpinUp 7 de la reference.}
\item{latitude}{Latitude de la reference.}
\item{initial_nsc, woody_root_biomass}{Etats initiaux de la cohorte en janvier.}
\item{q10, psn_min, psn_opt, psn_max, maintenance_rate}{Parametres thermiques et de respiration.}
\item{sand, clay, organic_matter, density_factor, gravel}{Proprietes du sol Saxton-Rawls.}
\item{rooting_depth_mm, snow_sublim_fraction, prec_interception, precip_loss_fraction, leakage_fraction}{Parametres de bilan hydrique. prec_interception provient des Defaults originaux PnET v4.0.1.}
\item{precipitation_events, imax}{Nombre d'evenements pluvieux et de sous-couches.}
\item{co2, frac_fol, fr_active_wood, cfrac_biomass, slwmax, slwdel, halfsat, co2_halfsat_effect, extinction, fol_n, amax_a, amax_b, dvpd1, dvpd2, h3, h4, psn_age_red, leaf_on_min_t}{Parametres physiologiques PnET et de l'espece.}
\item{age, longevity}{Age et longevite de la cohorte temoin.}
}
\value{Liste avec monthly (data frame de neuf mois : eau, neige, interception, drainage, flux de carbone, feuillage, rayonnement, curseur RNG), nextdouble (208 valeurs attendues), compteurs d'evenements pluvieux et etats finaux.}
\details{Seulement une cohorte initiale, sol CLAY, sans ozone, gel, defoliation ni senescence dans les mois actifs. Il ne s'agit pas d'un SpinUp complet, d'une extension de succession operationnelle ou d'un simulateur multi-cellules.}
\examples{
\dontrun{
source("U:/YBoulanger/LANDIS/LANDIS_R/PNET/PNET401_Lot02_preparation/02Y_tester_croissance_juin_septembre_PnET401_RGui.R")
}
}
