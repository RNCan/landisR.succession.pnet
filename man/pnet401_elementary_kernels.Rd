\name{pnet401_birth_cpp}
\alias{pnet401_birth_cpp}
\alias{pnet401_fage_cpp}
\alias{pnet401_frad_cpp}
\alias{pnet401_fwater_cpp}
\alias{pnet401_nsc_fraction_cpp}
\alias{pnet401_add_water_cpp}
\alias{pnet401_lai_cpp}
\title{Source-derived elementary physiological kernels for PnET 4.0.1}
\description{Initial birth state and selected physiological response equations
translated from LANDIS-II PnET-Succession v4.0.1 Cohort.cs and Hydrology.cs.
The full SpinUp, monthly growth, and LANDIS-R coupling are not implemented.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_birth_cpp(initial_nsc, dnsc, frac_below_g, fr_act_wd)
pnet401_fage_cpp(age, longevity, psn_age_red)
pnet401_frad_cpp(radiation, half_sat)
pnet401_fwater_cpp(h1, h2, h3, h4, pressure_head)
pnet401_nsc_fraction_cpp(nsc, fol, biomass, factive)
pnet401_add_water_cpp(water, add_mm, depth_mm)
pnet401_lai_cpp(foliage, slwmax, slwdel, imax)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
\item{initial_nsc,dnsc,frac_below_g,fr_act_wd}{Species input vectors with equal lengths.}
\item{age,longevity,psn_age_red}{Age response inputs.}
\item{radiation,half_sat}{Radiation response inputs.}
\item{h1,h2,h3,h4,pressure_head}{PnET water-stress thresholds and pressure head.}
\item{nsc,fol,biomass,factive}{NSC fraction inputs.}
\item{water,add_mm,depth_mm}{Water content, input in mm, and active soil depth in mm.}
\item{foliage,slwmax,slwdel,imax}{Leaf mass, specific leaf weight and number of sublayers.}
}
\value{A data.frame for birth, a numeric matrix for LAI, or a numeric vector for other kernels.}
\note{Single-precision computations replicate selected C# float expressions.
Last-bit identity is not guaranteed across .NET and C++ math libraries.
Compile src/pnet401_rcpp.cpp with Rcpp::sourceCpp() for interactive testing.}
