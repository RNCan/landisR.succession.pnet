\name{pnet401_rng_order_trace_cpp}
\alias{pnet401_rng_order_trace_cpp}
\title{Rejouer l'ordre de sous-couches PnET 4.0.1 avec un flux uniforme fourni}
\description{Reproduit, sous condition d'un flux uniforme externe, les deux appels a
\code{NextDouble} de chaque tirage entier dans la version historique C# 4.0.1,
le tirage sans remise de \code{GetRandomRange} et l'attribution des pluies. Ne genere
pas la sequence aleatoire du noyau LANDIS-II. Fonction native exposee par
\code{Rcpp::sourceCpp()} lors des tests du prototype.}
\section{Signatures C++ de developpement}{
\preformatted{
pnet401_rng_order_trace_cpp(bins, raw_uniforms, precip_events, first_raw_cursor = 1L)
}
Ces fonctions ne sont disponibles que dans les bancs de test via \code{Rcpp::sourceCpp()}. Elles ne sont pas exportees par le paquet installe.
}

\arguments{
\item{bins}{Liste de vecteurs entiers de positions de sous-couches, indices R bases sur 1, representant les bins deja formes.}
\item{raw_uniforms}{Vecteur des valeurs brutes uniformes normalisees dans [0,1) fournies pour la relecture.}
\item{precip_events}{Nombre entier strictement positif d'evenements de pluie a attribuer.}
\item{first_raw_cursor}{Position initiale basee sur 1 dans \code{raw_uniforms}, utile pour les reprises.}
}
\value{Liste avec \code{visitation}, \code{events_by_cohort}, \code{rain_assignments},
\code{draw_ledger}, \code{first_raw_cursor}, \code{next_raw_cursor},
\code{raw_uniforms_consumed} et \code{discrete_calls}. Les nombres de
\code{visitation} sont des positions de cohortes, et non des identifiants CSR persistants.}
\examples{
if (exists("pnet401_rng_order_trace_cpp", mode = "function")) {
  u <- as.vector(rbind(rep(0.93, 9),
                       c(.2, .99, .01, .7, .5, .1, .4, .8, .2)))
  x <- pnet401_rng_order_trace_cpp(list(c(1L,2L), c(3L,4L),5L), u, 4L)
  stopifnot(x$raw_uniforms_consumed == 18L)
}
}
