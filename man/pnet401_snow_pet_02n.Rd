\name{pnet401_snow_rain_series_cpp}
\alias{pnet401_snow_rain_series_cpp}
\alias{pnet401_pet_cpp}
\alias{pnet401_evaporation_cpp}
\alias{pnet401_rain_event_counts_cpp}
\alias{pnet401_shuffle_bin_cpp}
\title{PnET 4.0.1 isolated snow, rain, potential evapotranspiration and evaporation kernels}
\description{Source-derived native calculations for monthly snow and precipitation partition, potential evapotranspiration, conditional soil evaporation and deterministic mapping of externally provided random draws to canopy layers. These are diagnostic kernels, not a complete PnET succession engine.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_snow_rain_series_cpp(tave, precipitation, month, canopy_lai,
  initial_snowpack, sublim_frac, prec_int_const, prec_loss_frac, precip_events)
pnet401_pet_cpp(subcanopy_par, tday)
pnet401_evaporation_cpp(water, rooting_depth, frost_free, pet,
  transpiration, sand, clay, organic_matter, density_factor, gravel)
pnet401_rain_event_counts_cpp(sublayers, draws)
pnet401_shuffle_bin_cpp(bin, draw_indices)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
\item{tave}{Numeric vector of monthly mean air temperature in degrees C.}
\item{precipitation}{Numeric vector of monthly precipitation in mm.}
\item{month}{Integer month vector 1 to 12, in chronological sequence.}
\item{canopy_lai}{Numeric vector of LAI at beginning of each month.}
\item{initial_snowpack}{Initial snow water equivalent in mm.}
\item{sublim_frac}{Fraction of new snow lost to sublimation, 0 to 1.}
\item{prec_int_const}{PnET 4.0.1 precipitation interception coefficient.}
\item{prec_loss_frac}{Fraction of surface rain lost before soil entry.}
\item{precip_events}{Count of rain events per month, a positive integer.}
\item{subcanopy_par}{Subcanopy PAR from prior canopy calculations, micromol m-2 s-1.}
\item{tday}{Mean daytime temperature, degrees C.}
\item{water}{Volumetric soil water fraction prior to evaporation.}
\item{rooting_depth}{Rooting depth, mm.}
\item{frost_free}{Proportion of rooting zone unfrozen, 0 to 1.}
\item{pet}{Monthly potential evapotranspiration, mm.}
\item{transpiration}{Already calculated monthly transpiration, mm.}
\item{sand}{Sand fraction, 0 to 1.}
\item{clay}{Clay fraction, 0 to 1.}
\item{organic_matter}{Organic matter parameter, as given in SaxtonAndRawlsParameters.txt.}
\item{density_factor}{Soil bulk-density multiplier.}
\item{gravel}{Gravel fraction, 0 to 1.}
\item{sublayers}{Number of subcanopy layers.}
\item{draws}{Explicit LANDIS-II sampled layer indices, 1-based. No RNG is performed here.}
\item{bin}{Vector of sublayer IDs in a canopy bin.}
\item{draw_indices}{Explicit 1-based indices into the shrinking bin. No RNG is performed here.}
}
\value{Snow and evaporation return data frames of monthly state and fluxes; PET returns a numeric vector; rain-event counts and the shuffled bin return integer vectors.}
\details{The historical month-day sequence assumes 28 days in February even in leap years. PET uses a fixed 30-day multiplier and may be nonzero at zero PAR. C# behavior is retained. The snow component is not a complete hydrological model and does not predict soil water across all months. Both rain-event sampling and canopy shuffle require external random draws.}
\examples{
\dontrun{
pnet401_snow_rain_series_cpp(-8.185, 35.46, 1L, 0, 0, 0.15, 0, 0, 11L)
pnet401_pet_cpp(0, -5.3575)
pnet401_rain_event_counts_cpp(5L, c(1L, 1L, 3L))
}
}
