\name{pnet_checkpoint}
\alias{pnet_checkpoint}
\alias{pnet_restore}
\title{Save and restore a completed PnET succession boundary}
\description{Create a pointer-free checkpoint containing effective inputs, site and cohort states, shared AET, pools, phase history and the complete RNG state. Restore it without reading the original scenario or running spin-up again.}
\usage{
pnet_checkpoint(state, file = NULL)
pnet_restore(checkpoint, trace_file = NULL)
}
\arguments{
\item{state}{A live, valid PnET landscape after build or a completed step.}
\item{checkpoint}{Raw or file-backed object returned by \code{pnet_checkpoint()}.}
\item{file}{Optional new filename on local disk. The file must not exist. When omitted, retain the historical raw vector.}
\item{trace_file}{Optional new trace segment path; existing files are not appended to.}
}
\value{\code{pnet_checkpoint()} returns a versioned raw vector with class \code{pnet_checkpoint}, or a file reference of class \code{pnet_file_checkpoint}; \code{pnet_restore()} returns an independent live landscape.}
\details{Save the raw checkpoint with saveRDS, not the external pointer. A file checkpoint references an absolute path and checks size and modification time before restoring; retain that file unchanged. The native decoder verifies its checksum. A file reference is not a portable self-contained RDS. Restoring the same checkpoint creates independent sessions. The format includes an accidental-corruption checksum, not authentication; only restore trusted checkpoints. Supported at succession boundaries, not inside a Grow call. A restored trace contains subsequent events only, with a new header. Format CK2 stores grid dimensions and pending forcing directives. CK3 stores regeneration traits and flags. CK4 stores non-Ward seeding mode. Ward checkpoints retain the CK2/CK3 format. CK1 checkpoints are read with historical defaults; dimensions for a CK1 checkpoint are inferred from maximum active coordinates and may omit inactive borders. Save a new checkpoint after migration.}
\examples{
\dontrun{
state <- pnet_build(pnet_read("scenario_inputs", "defaults"))
pnet_step(state)
saveRDS(pnet_checkpoint(state), "state.rds")
state <- pnet_restore(readRDS("state.rds"))
pnet_step(state)
}}
