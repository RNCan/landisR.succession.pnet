\name{pnet401_hydro_sequence_cpp}
\alias{pnet401_hydro_sequence_cpp}
\title{Conditional sequential subcanopy water and carbon fluxes (PnET 4.0.1)}
\description{Executes the PnET 4.0.1 order of melt infiltration, event-counted
rainfall, fast leakage, transpiration capping, and reverse calculation of
gross and net photosynthesis for explicitly ordered sublayers. This is a
conditional native kernel, not a full monthly succession step.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_hydro_sequence_cpp(water_initial, surface_initial,
  rooting_depth_mm, frost_free_prop, porosity, fieldcap, leakage_frac,
  runoff_capture, rain_mm_per_event, rain_event_count, melt_mm,
  gross_psn_potential, folresp, jco2_over_jh2o, leaf_on, order)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
\item{water_initial}{Initial volumetric soil water content (fraction).}
\item{surface_initial}{Surface water store (historical C# units; use zero for mass-closure tests).}
\item{rooting_depth_mm}{Rooting depth, mm.}
\item{frost_free_prop}{Frost-free fraction of rooting depth, 0 to 1.}
\item{porosity}{Soil porosity (fraction).}
\item{fieldcap}{Field capacity (fraction).}
\item{leakage_frac}{Fraction of water above field capacity removed by fast leakage.}
\item{runoff_capture}{Maximum historical surface water capture.}
\item{rain_mm_per_event}{Millimetres of rain per event assigned to each sublayer.}
\item{rain_event_count}{Number of rain events for each sublayer, supplied externally.}
\item{melt_mm}{Meltwater assigned to each sublayer in mm.}
\item{gross_psn_potential}{Potential gross photosynthesis for each sublayer, supplied externally.}
\item{folresp}{Foliar respiration in each sublayer.}
\item{jco2_over_jh2o}{Water use gas-flow ratio used by the C# back calculation.}
\item{leaf_on}{Whether the sublayer has active leaves.}
\item{order}{One-based permutation defining processing order of sublayers.}
}
\value{List containing \code{layers}, a data frame in execution order, and
\code{water_end}, \code{surface_end}, \code{runoff_total}, \code{leakage_total},
\code{transpiration_total}. Fluxes are conditional on externally supplied
potential photosynthesis, precipitation events, and sublayer order.}
\details{This kernel follows \code{Cohort.CalculatePhotosynthesis} in the tag
\code{v4.0.1}. It retains historical surface-water behavior, including mixed
units in one recharge operation. It does not compute stochastic precipitation
assignment, canopy order, snowmelt, active photosynthesis, monthly evaporation,
or full spin-up. Do not interpret this function as a standalone LANDIS-R
succession simulator.}
\examples{
if (requireNamespace("Rcpp", quietly = TRUE)) {
  # After sourceCpp() has made the native function available:
  if (exists("pnet401_hydro_sequence_cpp", mode = "function")) {
    result <- pnet401_hydro_sequence_cpp(.4, 0, 1000, 1, .5, .3, .5, 0,
      c(10, 10), c(1L, 1L), c(0, 0), c(6, 3), c(1, 1),
      c(.01227, .01227), c(TRUE, TRUE), c(1L, 2L))
    print(result$water_end)
  }
}
}
