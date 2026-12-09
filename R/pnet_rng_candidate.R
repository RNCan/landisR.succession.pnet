# Candidate seeded MT19937 + lot 02O strict replay. Requires compiled Rcpp source.
# These draws have not been verified against LANDIS-II Core v7.
pnet_rng_candidate_trace <- function(seed, bins, precip_events, n_raw = NULL) {
  # Resolve experimental sourceCpp kernels from the caller environment.
  # They are not part of the installed package's registered native interface.
  mt_fun <- get0("pnet401_mt19937_candidate_cpp", envir = parent.frame(),
                 mode = "function", inherits = TRUE)
  trace_fun <- get0("pnet401_rng_order_trace_cpp", envir = parent.frame(),
                    mode = "function", inherits = TRUE)
  if (is.null(mt_fun)) mt_fun <- get0("pnet401_mt19937_candidate_cpp", envir = environment(pnet_rng_candidate_trace), inherits = FALSE)
  if (is.null(trace_fun)) trace_fun <- get0("pnet401_rng_order_trace_cpp", envir = environment(pnet_rng_candidate_trace), inherits = FALSE)
  if (is.null(mt_fun) || is.null(trace_fun))
    stop("Compiler le noyau Rcpp avec Rcpp::sourceCpp() avant cet appel")
  if (!is.list(bins) || !length(bins)) stop("bins doit etre une liste non vide")
  nc <- sum(lengths(bins))
  if (length(precip_events) != 1L || is.na(precip_events) ||
      precip_events != as.integer(precip_events) || precip_events < 1L)
    stop("precip_events doit etre un entier strictement positif")
  minimum <- 2L * (nc + as.integer(precip_events))
  if (is.null(n_raw)) n_raw <- minimum
  if (length(n_raw) != 1L || is.na(n_raw) || n_raw < minimum || n_raw != as.integer(n_raw))
    stop("n_raw insuffisant ou invalide")
  mt <- mt_fun(seed, as.integer(n_raw))
  tr <- trace_fun(bins, mt$candidate_uniforms, as.integer(precip_events))
  list(mt = mt, trace = tr, landis_ii_parity = FALSE)
}
