\name{pnet401_monthly_kernels}
\alias{pnet401_monthly_kernels}
\title{Monthly PnET-Succession 4.0.1 kernels (experimental)}
\description{Native numerical subkernels for climate factors, dormancy respiration and canopy radiation based on the historical LANDIS-II v7 PnET-Succession 4.0.1 C# sources. These kernels are currently compiled from \code{src/pnet401_rcpp.cpp} by \code{Rcpp::sourceCpp()} for testing and are NOT yet part of a functioning succession extension.}
\examples{\dontrun{
  # Development only: run from a checkout with Rcpp installed.
  Rcpp::sourceCpp("landisR.succession.pnet/src/pnet401_rcpp.cpp")
}}
\details{\code{pnet401_dormant_months_cpp()} consumes the nonstructural carbon of each specified cohort through monthly maintenance respiration. It preserves the C# sequential update over IMAX canopy sublayers. It is valid only where foliage and photosynthesis are zero, as verified for January through April in the reference scenario. \code{pnet401_monthly_climate_cpp()} returns temperature, VPD, daylight and temperature-response factors. \code{pnet401_canopy_layer_cpp()} returns CO2-adjusted half-saturation, radiation response and transmitted PAR. All intermediate computations use C#-style \code{float} precision.}
\value{Data frames with monthly climatic factors, NSC and respiration, or canopy radiation responses.}
\note{These are physiological building blocks, not \code{pnet_step()} or \code{pnet_extension()}. Do not simulate complete forest succession with these functions.}
