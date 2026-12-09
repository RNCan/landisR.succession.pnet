\name{pnet_disturbance_cells}
\alias{pnet_disturbance_cells}
\title{Affected cell extractors for external disturbances}
\usage{pnet_disturbance_cells(type = c("fire", "harvest", "bda"))}
\arguments{\item{type}{Extension event schema to interpret.}}
\description{Returns an affected-cell callback suitable for \code{pnet_disturbance}.}
\details{Fire uses burned cells, Harvest uses selected cells, and single-agent BDA uses damaged cells. Repeated visits are aggregated, and per-event severity-dependent losses are not inferred. This extractor is for the generic adapter only. It cannot reconstruct an exact allocation journal or event-level regeneration directives. For qualified native disturbance coupling, use \code{pnet_native_disturbance}.}
\value{A function with arguments before, after, events, year, returning unique active cell IDs.}
