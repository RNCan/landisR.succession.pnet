\name{pnet_succession_save}
\alias{pnet_succession_save}
\alias{pnet_succession_load}
\title{Portable PnET configuration and coupled run storage}
\usage{
pnet_succession_save(x, path, extension = "pnet")
pnet_succession_load(path)
}
\arguments{
\item{x}{PnET succession configuration or completed coupled run.}
\item{path}{Directory containing the portable save; must not exist when saving.}
\item{extension}{Name of the PnET succession extension in the coupled run.}
}
\description{Save the complete R object and native checkpoints into one directory, without materializing disk-backed native checkpoints in R memory. Move the directory as a whole. Load restores paths and validates file sizes and MD5 digests.}
\details{Resume a loaded run using \code{landisR::landis_sim()}. A loaded run uses persistent native storage automatically. User-supplied closures and dependencies outside the run are not relocated; use compatible packages and supply their external dependencies on the destination computer. Do not delete the bundle while a loaded object refers to it. Ordinary RDS files remain tied to their local checkpoint paths. No automatic deletion of referenced checkpoints is attempted.}
\value{Save returns the directory invisibly. Load returns the configuration or coupled run.}
