\name{pnet401_first_may_psn_cpp}
\alias{pnet401_first_may_psn_cpp}
\title{Premiers flux photosynthetiques de mai (PnET 4.0.1, conditionnels)}
\description{Calcule la photosynthese nette et brute, la respiration foliaire et la transpiration a partir des equations historiques de Cohort.CalculatePhotosynthesis, avec fRad moyen et pression du sol observes. Ne constitue pas un moteur de succession autonome.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_first_may_psn_cpp(foliage, lai, frad_mean, pressure_head, age, longevity, psn_age_red, h3, h4, fol_n, amax_a, amax_b, dvpd1, dvpd2, psnmin, psnopt, psnmax, tmin, tmax, co2, q10, doy, latitude, water, rooted_depth_mm, imax)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
\item{foliage}{Biomasse foliaire g/m2 calculee sans flux C# de mai.}
\item{lai}{LAI deja calcule par le noyau 02J.}
\item{frad_mean}{fRad moyen des sous-couches, encore observe dans C#.}
\item{pressure_head}{Pression hydrique observee dans C#, pour isoler fWater.}
\item{age}{Age de la cohorte.}
\item{longevity}{Longevite de l'espece.}
\item{psn_age_red}{Parametre de diminution de photosynthese avec l'age.}
\item{h3}{Seuil de stress hydrique H3.}
\item{h4}{Seuil H4.}
\item{fol_n}{Teneur foliaire en azote; identique a AdjFolN dans la reference.}
\item{amax_a}{Parametre AmaxA.}
\item{amax_b}{Parametre AmaxB, avec CO2AMaxBEff=1.}
\item{dvpd1}{Parametre de sensibilite VPD1.}
\item{dvpd2}{Parametre de sensibilite VPD2.}
\item{psnmin}{Temperature minimum de photosynthese.}
\item{psnopt}{Temperature optimale de photosynthese.}
\item{psnmax}{Temperature maximale de photosynthese.}
\item{tmin}{Temperature minimale mensuelle (degres C).}
\item{tmax}{Temperature maximale mensuelle (degres C).}
\item{co2}{Concentration de CO2 (ppm).}
\item{q10}{Coefficient de respiration Q10.}
\item{doy}{Jour de l'annee du calcul climatique.}
\item{latitude}{Latitude en degres.}
\item{water}{Eau du sol volumique, utilisee ici pour verifier l'absence de limitation.}
\item{rooted_depth_mm}{Profondeur racinaire active en mm.}
\item{imax}{Nombre de sous-couches de canopee.}
}
\value{Data frame avec net_psn, fol_resp, gross_psn, transpiration et les facteurs de climat et de stress.}
\details{Calcul strictement limite au premier mois actif du scenario PnET 4.0.1: Wythers TRUE, ozone nul, pas de limitation hydrique. Les flux sont des predictions Rcpp; la competition lumineuse et la pression du sol sont des forçages C# et doivent etre portees dans des lots subsequents.}
