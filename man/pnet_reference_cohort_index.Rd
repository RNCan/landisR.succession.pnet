\name{pnet_reference_cohort_index}
\alias{pnet_reference_cohort_index}
\title{Match imported cohorts to LANDIS-II v7 PnET 4.0.1 reference CSVs}
\usage{pnet_reference_cohort_index(model, inventory, reference, site_name = "Site1")}
\arguments{
\item{model}{A pnet_model_config produced by pnet_build().}
\item{inventory}{An initial inventory created by pnet_initial_inventory().}
\item{reference}{Directory of a reference LANDIS-II execution.}
\item{site_name}{Output site declared in PnEToutputsites.txt.}}
\value{A cohort index with stable IDs, ages, establishment years and paths to actual CSV files.}
\description{Matches reference cohort filenames to initial communities without calculating any physiological state. Rejects missing and unexpected files.}
