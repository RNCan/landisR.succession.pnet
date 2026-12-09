\name{pnet_reference_month_index}
\alias{pnet_reference_month_index}
\title{Create unambiguous monthly keys from PnET output dates}
\usage{pnet_reference_month_index(time)}
\arguments{\item{time}{Numeric Time as written in PnET 4.0.1 CSV files.}}
\description{Converts decimal year to 12 * year + zero-based month, rejecting invalid dates.}
\value{Numeric vector containing integer-valued monthly keys.}
\examples{stopifnot(identical(pnet_reference_month_index(c(2000, 2000.08, 2000.92)),
                             c(24000, 24001, 24011)))}
