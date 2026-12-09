\name{pnet401_soil_properties_cpp}
\alias{pnet401_soil_properties_cpp}
\alias{pnet401_pressure_head_cpp}
\alias{pnet401_canopy_sequence_cpp}
\alias{pnet401_rain_subcanopy_cpp}
\title{Isolated PnET 4.0.1 soil pressure, canopy light and rainfall kernels}
\description{Development-only Rcpp functions reproducing source-derived
Saxton-Rawls soil pressure lookup, explicitly ordered canopy light attenuation,
and an isolated rainfall/infiltration/leakage branch. Not a complete PnET
succession engine. Intended for sourceCpp use and numerical tests only.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_soil_properties_cpp(sand, clay, pct_om, dens_factor, gravel)
pnet401_pressure_head_cpp(water, sand, clay, pct_om, dens_factor, gravel)
pnet401_canopy_sequence_cpp(par0, co2, lai, extinction, halfsat,
                           co2_effect, order)
pnet401_rain_subcanopy_cpp(water, event_mm, events, root_mm,
                          frost_free_prop, porosity, fieldcap,
                          leakage_frac, capture_capacity, surface_water)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
\item{sand,clay}{Sand and clay fractions of the soil.}
\item{pct_om}{Organic matter percentage, as in SaxtonAndRawlsParameters.txt.}
\item{dens_factor}{Density correction factor.}
\item{gravel}{Gravel fraction, retained for source consistency.}
\item{water}{Volumetric soil water, mm/mm. All vectors must have equal length.}
\item{par0}{Incident photosynthetically active radiation.}
\item{co2}{Atmospheric carbon dioxide concentration.}
\item{lai}{Vector of leaf-area indices, one per sublayer.}
\item{extinction}{Vector of species-specific canopy extinction coefficients.}
\item{halfsat}{Vector of base half-saturation parameters.}
\item{co2_effect}{Vector of CO2 adjustment parameters to half-saturation.}
\item{order}{A permutation, 1-based, giving the exact processing order of sublayers. This function does not reproduce the C# random generator.}
\item{event_mm}{Precipitation amount per assigned event, in millimetres.}
\item{events}{Number of precipitation events assigned to this sublayer.}
\item{root_mm}{Rooting depth in millimetres.}
\item{frost_free_prop}{Fraction of rooting depth above frost.}
\item{porosity}{Volumetric soil porosity.}
\item{fieldcap}{Volumetric soil field capacity.}
\item{leakage_frac}{Fast leakage fraction.}
\item{capture_capacity}{Surface runoff capture capacity in millimetres.}
\item{surface_water}{Stored surface water.}
}
\value{A data.frame of soil properties, a numeric vector of pressure heads, a
  data.frame of radiation per ordered sublayer, or a data.frame of rain fluxes,
  respectively. Rcpp functions require sourceCpp compilation.}
\details{PressureHead is reproduced using a 0.01 volumetric-water lookup,
  .NET midpoint-to-even rounding and float32 coefficients. The rainfall
  helper preserves a historical 4.0.1 surface-water units inconsistency;
  do not assume full mass closure when surface capture is enabled.
  There is no full hydrological state, snow or active transpiration coupling.}
\examples{
\dontrun{
# After Rcpp::sourceCpp("src/pnet401_rcpp.cpp"):
pnet401_soil_properties_cpp(0.13, 0.55, 2.88, 1, 0)
pnet401_pressure_head_cpp(0.4292353, 0.13, 0.55, 2.88, 1, 0)
}
}
