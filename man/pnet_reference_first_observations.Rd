\name{pnet_reference_first_observations}
\alias{pnet_reference_first_observations}
\title{Extract first observed cohort diagnostics from PnET output}
\usage{pnet_reference_first_observations(oracle)}
\arguments{\item{oracle}{Monthly data.frame from pnet_reference_monthly_oracle()$monthly.}}
\description{Extracts the first observed month of each cohort.}
\details{The CSV observations are outputs, not necessarily pre-step initial physiological states.}
\value{A data.frame with one row per cohort and a month_index column.}
