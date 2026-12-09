\name{pnet_apply_callbacks}
\alias{pnet_apply_callbacks}
\title{Apply an explicit ordered PnET disturbance allocation journal}
\usage{pnet_apply_callbacks(state, callbacks, rng = NULL, regeneration = TRUE, observe = TRUE)}
\arguments{
\item{state}{A live PnET landscape before succession.}
\item{callbacks}{Data frame in actual allocation order. Required columns: callback_id, row, col, type, species, age, requested, above, wood, root, foliage, woody, litter. IDs are positive, increasing by callback; partial allocations (including zero) precede removals. Requested and above are integer aboveground biomass densities; requested at least above means death. Loss columns are fractions in [0,1]. Type is a disturbance: name, e.g. disturbance:fire.}
\item{rng}{Optional shared LANDIS RNG list with state and offset. Must continue the native RNG exactly; NULL leaves it unchanged.}
\item{regeneration}{Enable PnET-owned deferred historical regeneration. Requires species traits from scenario inputs.}
\item{observe}{Return allocation observations; FALSE avoids materializing observation payloads.}
}
\description{Applies ordered callbacks to authoritative floating-point cohorts and dead pools, then queues eligible regeneration for the next succession step. Existing aggregate adapters remain unchanged. The input journal must be produced by the disturbance algorithm, not estimated from aggregate CSR differences.}
\details{Call before \code{pnet_step}. Save checkpoints only at completed succession boundaries, not mid-transaction. Native producers are available through \code{pnet_native_disturbance}; explicit journals are intended for validation or advanced custom disturbances. Fire, Harvest and BDA were qualified both in conditional replays and in selected autonomous historical scenarios. Do not mix PnET-owned regeneration with Core deferred regeneration. The shared RNG continuation is checked, not merely its offset.}\value{A list of counts, external draws, pool losses, and optional allocation observations.}
