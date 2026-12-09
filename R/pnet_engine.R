# Experimental candidate; serialize checkpoints, not live pointers.
.pnet_ptr <- function(x, cls) {
  if (!inherits(x, cls) || typeof(x$handle) != "externalptr") stop("Invalid ", cls, call. = FALSE)
  x$handle
}
pnet_read_engine <- function(scenario_directory, defaults_directory) {
  a <- normalizePath(scenario_directory, winslash = "/", mustWork = TRUE)
  b <- normalizePath(defaults_directory, winslash = "/", mustWork = TRUE)
  stopifnot(dir.exists(a), dir.exists(b))
  x <- pnet79_read_native(a, b)
  structure(list(handle = x$handle, metadata = x$metadata,
                 scenario_directory = a, defaults_directory = b), class = "pnet_inputs")
}
pnet_build_engine <- function(inputs, trace_file = NULL) {
  ptr <- .pnet_ptr(inputs, "pnet_inputs")
  trace <- ""
  if (!is.null(trace_file)) {
    stopifnot(is.character(trace_file), length(trace_file) == 1L, !is.na(trace_file), nzchar(trace_file))
    dir.create(dirname(trace_file), recursive = TRUE, showWarnings = FALSE)
    trace <- file.path(normalizePath(dirname(trace_file), winslash = "/", mustWork = TRUE), basename(trace_file))
    if (file.exists(trace)) stop("Trace file already exists; choose a new path.", call. = FALSE)
  }
  h <- pnet79_build_native(ptr, trace)
  structure(list(handle = h, metadata = inputs$metadata, trace_file = trace), class = "pnet_landscape")
}
pnet_step <- function(state) pnet79_step_native(.pnet_ptr(state, "pnet_landscape"))
pnet_state <- function(state) pnet79_state_native(.pnet_ptr(state, "pnet_landscape"))
pnet_finish <- function(state) invisible(pnet79_finish_native(.pnet_ptr(state, "pnet_landscape")))
pnet_run <- function(inputs, trace_file = NULL, progress = interactive()) {
  s <- pnet_build(inputs, trace_file)
  for (i in seq_len(inputs$metadata$duration / inputs$metadata$timestep)) {
    ph <- pnet_step(s)
    if (isTRUE(progress)) message("PnET year ", ph$time, "; RNG ", ph$end, "; recruits ", ph$added)
  }
  pnet_finish(s)
  s
}

# Self-contained, pointer-free checkpoint at a completed succession boundary.
pnet_checkpoint <- function(state, file = NULL) {
  if (!is.null(file)) return(.pnet_file_save(state, file))
  structure(pnet80_checkpoint_native(.pnet_ptr(state, "pnet_landscape")), class = "pnet_checkpoint")
}
pnet_restore <- function(checkpoint, trace_file = NULL) {
  disk <- inherits(checkpoint, "pnet_file_checkpoint")
  if (!disk && (!inherits(checkpoint, "pnet_checkpoint") || typeof(checkpoint) != "raw")) stop("Invalid PnET checkpoint", call. = FALSE)
  trace <- ""
  if (!is.null(trace_file)) {
    stopifnot(is.character(trace_file), length(trace_file) == 1L, !is.na(trace_file), nzchar(trace_file))
    dir.create(dirname(trace_file), recursive = TRUE, showWarnings = FALSE)
    trace <- file.path(normalizePath(dirname(trace_file), winslash = "/", mustWork = TRUE), basename(trace_file))
    if (file.exists(trace)) stop("Trace file already exists; choose a new path.", call. = FALSE)
  }
  s <- if (disk) {
    .pnet_file_validate(checkpoint)
    pnet104_restore_file_native(checkpoint$path, trace)
  } else pnet80_restore_native(checkpoint, trace)
  structure(list(handle = s$handle, metadata = s$metadata, trace_file = trace), class = "pnet_landscape")
}
