\name{pnet401_mt19937_troschuetz_cpp}
\alias{pnet401_mt19937_troschuetz_cpp}
\title{PnET401: test a MT19937 to Troschuetz NextDouble conversion}
\description{Internal Rcpp diagnostic. Generates uint32 words with std::mt19937 and converts them to doubles by discarding the least significant bit. The conversion is only qualified after comparison to the genuine .NET DLL in lot 02R. Does not establish LANDIS-II global RNG alignment.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_mt19937_troschuetz_cpp(seed, n, state = NULL)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
  \item{seed}{Unsigned 32-bit integral seed represented exactly in an R double.}
  \item{n}{Number of output numbers between 0 and 200000.}
  \item{state}{Optional MT19937 serialized checkpoint from an earlier call; NULL uses seed.}
}
\value{List with \code{uint32_values}, \code{nextdouble}, \code{discarded_low_bit}, \code{checkpoint}, \code{n_draws}, \code{conversion}, and explicit parity limitations.}
\examples{
\dontrun{
Rcpp::sourceCpp("src/pnet401_rcpp.cpp")
x <- pnet401_mt19937_troschuetz_cpp(5489, 100L)
stopifnot(all(x$nextdouble >= 0), all(x$nextdouble < 1))
}}
\seealso{\code{pnet401_mt19937_candidate_cpp}}
