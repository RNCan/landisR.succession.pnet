\name{pnet_native_disturbance}
\alias{pnet_native_disturbance}
\title{Use explicit native disturbance requests in PnET succession}
\usage{
pnet_native_disturbance(extension, type = c("fire", "harvest", "bda", "custom"),
  loss = c(wood=0, root=0, foliage=0), dead_loss = c(woody=0, litter=0),
  loss_by_site = NULL, harvest_age_only = character(), keep_journal = TRUE,
  keep_receipts = FALSE)
}
\arguments{
\item{extension}{Candidate Fire, Harvest, BDA or explicitly registered custom ordered-journal disturbance extension.}
\item{type}{Producer type. Fire requires shared RNG; Harvest requires landis_compatible mode.}
\item{loss}{Named live-pool loss fractions.}
\item{dead_loss}{Named dead-pool loss fractions per allocation.}
\item{loss_by_site}{Optional callback of before, after, events, year, ids returning cell_id, wood, root, foliage, woody, litter.}
\item{harvest_age_only}{Names of treatment prescriptions that use the age-only species-cohort interface. Zero requests for those visits are omitted. Other prescriptions retain zero requests.}
\item{keep_journal}{Keep the allocation journal in nested PnET disturbance events.}
\item{keep_receipts}{Record ordered requests and actual CSR projection removals per commit. Defaults to FALSE for unchanged historical audits. These are not physiological pool transfers.}
}
\description{Native disturbance adapter. The candidate disturbance emits integer requests from its own cohort traversal. PnET orders partial allocations before full removals within each visit, verifies the shared RNG continuation and applies transfers and delayed regeneration.}
\details{The tested compatible versions are Fire 0.1.0.9029, Harvest 0.0.0.9040, BDA 0.0.0.9017 and Core 0.1.0.9017. Fire uses shared LANDIS v7 RNG and PnET-owned regeneration (disable Fire's own stochastic serotiny). Harvest uses landis_compatible allocation; identify age-only prescriptions with \code{harvest_age_only}. PlantOnly sends planting directives without fictitious biomass removals; its historical tested quota credits zero harvested area. The double counting of total biomass in the historical Biomass Harvest 4.4 age-only output is not reproduced; actual species-level removals are authoritative. Repeated site visits within a Harvest step remain rejected. Multi-agent BDA commits each agent before the next sees the updated forest. The automatic preparation hook is consumed once and survives year-zero restart. Provide actual live and dead loss fractions, not arbitrary values, for historical parity. Custom producers must provide simulation, state, events and cohort_requests, consistent with the proposed CSR. Custom removals do not trigger disturbance-specific regeneration. They are not an automatic substitute for Fire or Harvest. The exact ordered allocation journal is required; the aggregate adapter is not equivalent. v92 autonomous and restart qualification covers the documented historical scenarios, not every prescription or landscape.}
\value{A specification for \code{pnet_ordered_extension}.}
\examples{
\dontrun{
d <- pnet_native_disturbance(fire, "fire",
  loss=c(wood=.2,root=.1,foliage=.3),dead_loss=c(woody=.1,litter=.2))
run <- landisR::landis_sim(sim,steps=1,
  extensions=list(pnet=pnet_ordered_extension(state,list(fire=d))))
}}
