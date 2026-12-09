\name{pnet_reference_read_csv}
\alias{pnet_reference_read_csv}
\title{Read a historical PnET output CSV}
\usage{pnet_reference_read_csv(path)}
\arguments{\item{path}{Path to the CSV.}}
\value{A data.frame with original output column names.}
\description{Reads the original decimal-point values and discards only an empty trailing CSV field. No simulated values are created.}
