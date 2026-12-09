\name{pnet_rng_candidate_trace}
\alias{pnet_rng_candidate_trace}
\title{Experimental seeded MT19937 candidate for the PnET 4.0.1 replay adapter}
\description{Generates a candidate stream and uses the validated lot 02O deterministic replay. No equivalence to LANDIS-II v7 has been established.}
\usage{pnet_rng_candidate_trace(seed, bins, precip_events, n_raw = NULL)}
\arguments{
\item{seed}{Unsigned 32-bit integer stored as a numeric scalar.}
\item{bins}{List of 1-based cohort positions partitioned into canopy bins.}
\item{precip_events}{Positive integer number of precipitation events.}
\item{n_raw}{Optional number of primitive draws. Defaults to exactly twice the number of discrete calls.}}
\value{List containing candidate generator values, a trace of discrete calls, an MT state checkpoint, and an explicit FALSE flag for LANDIS-II parity.}
\details{The C++ primitive uses std::mt19937 and the unverified normalization uint32/2^32. It has NOT been matched to the .NET Troschuetz.Random 4.3.0 binary or the initialization and preceding draws in the LANDIS-II Core. This function is for research and tests, not scientific scenario simulations.}
\examples{\dontrun{
pnet_rng_candidate_trace(546798046, list(1:2, 3:4, 5L), 4L)
}}
