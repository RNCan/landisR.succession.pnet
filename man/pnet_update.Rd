\name{pnet_update}
\alias{pnet_update}
\title{Update future PnET forcing at a succession boundary}
\usage{pnet_update(state, climate = NULL, species = NULL, defoliation = NULL,
  planting = NULL, exclude = NULL)}
\arguments{
\item{state}{A live PnET landscape at a completed succession boundary.}
\item{climate}{Data frame with ecoregion_code (character), year, month, tmin, tmax (degrees C), par (original PnET units), co2 (ppm), o3 (original cumulative exposure units), prec (mm). All six monthly climate values must be supplied. Only future records can be changed.}
\item{species}{Data frame with species, parameter and value. Supported effective fields: EstRad, EstMoist (positive), MaxPest ([0,1]), ColdTol, AmaxA, AmaxB. Parameter names are case-sensitive. Changes persist until explicitly replaced.}
\item{defoliation}{Data frame with row, col, species, age and fraction in [0,1]. Matches the unique living cohort at the boundary, before growth. Applies to the next Grow call only; annual application follows the existing PnET defoliation kernel.}
\item{planting}{Data frame with row, col and species. Explicit age-one recruitment during reproduction after growth, bypassing natural seed availability and establishment probability. The direct forcing interface is a LANDIS-R management API; historical native Harvest planting is qualified on selected scenarios.}
\item{exclude}{Data frame with row and col. Excludes all recruitment, including planting, for the next succession step only.}
}
\description{Apply explicit future-climate, effective species, cohort defoliation and establishment directives without consuming RNG. The native update validates all requests before committing. Pending directives are included in checkpoints.}
\details{Updates must be issued at completed succession boundaries. Climate changes recompute mean and daytime temperature; photoperiod and flags are unchanged. Changes to structural parameters are rejected. Species changes persist; manual defoliation, planting and exclusion directives are consumed in the next step. Historical planting, PlantOnly and persistent Harvest exclusions were qualified in v92. The direct \code{exclude} argument is temporary and must not be confused with persistent Harvest exclusions handled by the ordered adapter. Explicit reactivation is a tested LANDIS-R management interface, not a new historical Harvest input keyword. No automatic BDA defoliation model is assumed. Do not use this API inside a monthly Grow call.}
\value{The same live state, invisibly. Changes are in-place.}
\examples{
\dontrun{
s <- pnet_build(pnet_read("scenario_inputs", "defaults"))
z <- pnet_state(s)$cohorts[1, ]
pnet_update(s, defoliation=data.frame(row=z$row, col=z$col,
  species=z$species, age=z$age, fraction=.5))
pnet_step(s)
}}
