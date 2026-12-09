\name{pnet_succession_defaults}
\alias{pnet_succession_defaults}
\title{Historical generic PnET-Succession defaults}
\description{Return the 51 scalar parameters in the bundled PnET 4.0.1 generic default table as a named R list. No species-specific calibration is inferred.}
\usage{pnet_succession_defaults(overrides = NULL)}
\arguments{
\item{overrides}{Optional named list of scalar replacements for existing default parameters. Names are matched case-insensitively; unknown or duplicate names are rejected.}
}
\details{Numeric values and logical flags are typed; the literal string \code{"NA"} and numeric sentinel \code{-9999} retain their historical meaning. The native reader resolves sentinel values where applicable. The function checks scalar shape and names but does not establish biological validity or support for every parameter combination. Use \code{tables$generic_defaults} to supply an explicit full alternative default table. When that element is missing or NULL, \code{\link{pnet_succession_build}} uses this historical profile automatically. Existing explicit tables and imported LANDIS-II directories are not changed. Scenario-specific generic settings and species or ecoregion parameters can override these defaults as in the native reader. Required parameters not in the historical profile (e.g. FracBelowG), species traits, climate and soil inputs must still be supplied in the appropriate tables.}
\value{Named list of scalar numeric, logical and character values, independent on each call.}
\examples{
d <- pnet_succession_defaults()
d$Q10
pnet_succession_defaults(list(Q10 = 2.2, MaxCanopyLayers = 4L))
}
