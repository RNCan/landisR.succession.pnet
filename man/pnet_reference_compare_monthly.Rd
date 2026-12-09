\name{pnet_reference_compare_monthly}
\alias{pnet_reference_compare_monthly}
\title{Compare monthly diagnostics against an exact PnET reference}
\usage{
pnet_reference_compare_monthly(reference, candidate,
  variables = c("lai", "gross_psn", "fol_resp", "maint_resp", "net_psn",
                "fol", "root", "wood", "nsc", "nsc_frac", "fwater", "water"),
  atol = 0, rtol = 0, max_examples = 25L)
}
\arguments{
\item{reference}{Monthly reference data.frame from LANDIS-II v7.}
\item{candidate}{Monthly candidate output, with identical semantics and units.}
\item{variables}{Names of numeric variables to compare.}
\item{atol}{Absolute error tolerance; nonnegative.}
\item{rtol}{Relative error tolerance; nonnegative.}
\item{max_examples}{Maximum number of mismatch examples per variable.}
}
\description{Compares every monthly cohort identity without silently dropping unmatched dates.}
\details{This does not calculate or estimate physiology. Default tolerances are exactly zero. No automatic unit conversion or interpolation occurs.}
\value{List including status, per-variable mismatch statistics, extra and missing keys and discrepancy examples.}
\examples{
ref <- data.frame(cohort_id = c(1L, 1L), time = c(2000, 2000.08),
                  nsc = c(7, 6.5))
stopifnot(pnet_reference_compare_monthly(ref, ref, variables = "nsc")$status == "PASS")
}
