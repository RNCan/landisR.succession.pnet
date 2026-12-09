# Automatic durable local storage. Do not delete referenced files on GC:
# older branches and RDS files can still refer to them.
.pnet108_directory <- function() {
  override <- getOption("landisR.pnet.internal_checkpoint_directory",NULL)
  if (!is.null(override)) return(override)
  root <- Sys.getenv("LOCALAPPDATA", unset="")
  if (.Platform$OS.type != "windows" || !nzchar(root)) root <- tools::R_user_dir("landisR.succession.pnet", "cache")
  file.path(root, "landisR_pnet", "boundaries")
}
# v107 experimental storage. Each committed boundary has an immutable file.
# The optional cache is consumed before mutation, never the authoritative state.
.pnet_file_save <- function(state, file) {
  if (!is.character(file) || length(file)!=1L || is.na(file) || !nzchar(file)) stop("Invalid checkpoint path.")
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  file <- file.path(normalizePath(dirname(file),winslash="/",mustWork=TRUE),basename(file))
  if (file.exists(file)) stop("Checkpoint already exists; use a new filename.")
  n <- pnet104_checkpoint_file_native(.pnet_ptr(state,"pnet_landscape"),enc2utf8(file))
  info <- file.info(file)
  if (is.na(info$size) || info$size!=n) stop("Checkpoint size differs after save.")
  structure(list(path=file,bytes=as.double(n),mtime=as.numeric(info$mtime)),class="pnet_file_checkpoint")
}
.pnet_file_validate <- function(x) {
  if (!inherits(x,"pnet_file_checkpoint") || !is.character(x$path) || length(x$path)!=1L || is.na(x$path)) stop("Invalid file checkpoint.")
  info <- file.info(x$path)
  if (is.na(info$size) || isTRUE(info$isdir) || !identical(as.double(info$size),x$bytes) || !identical(as.numeric(info$mtime),x$mtime))
    stop("Checkpoint missing or modified: ",x$path)
  invisible(TRUE)
}
.pnet_boundary_initial <- function(s,storage,directory) {
  if (storage=="raw") return(pnet_checkpoint(s))
  if (is.null(directory)) directory <- .pnet108_directory()
  if (!is.character(directory) || length(directory)!=1L || is.na(directory) || !nzchar(directory))
    stop("Invalid local checkpoint directory.")
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  directory <- normalizePath(directory,winslash="/",mustWork=TRUE)
  private <- tempfile("pnet_run_",tmpdir=directory)
  if (!dir.create(private)) stop("Cannot create private checkpoint directory.")
  ok <- FALSE
  on.exit(if(!ok) unlink(private,recursive=TRUE),add=TRUE)
  ck <- pnet_checkpoint(s,file=file.path(private,"initial.ck"))
  ok <- TRUE
  ck
}
.pnet_boundary_attach <- function(ck,s,storage) {
  if (storage!="persistent" || pnet107_time_native(.pnet_ptr(s,"pnet_landscape"))==s$metadata$duration) return(ck)
  e <- new.env(parent=emptyenv()); e$pid <- Sys.getpid(); e$session <- s
  ck$cache <- e
  ck
}
.pnet_boundary_take <- function(ck,storage) {
  if (storage=="raw") return(pnet_restore(ck))
  .pnet_file_validate(ck)
  if (storage=="persistent" && is.environment(ck$cache) && identical(ck$cache$pid,Sys.getpid())) {
    s <- ck$cache$session
    # Every alias of this boundary shares the cache environment. Invalidate it
    # before returning the session; a fork/retry restores the immutable file.
    ck$cache$session <- NULL
    if (inherits(s,"pnet_landscape") && isTRUE(pnet107_live_native(s$handle))) return(s)
  }
  pnet_restore(ck)
}
.pnet_boundary_commit <- function(s,previous,storage) {
  if (storage=="raw") return(pnet_checkpoint(s))
  ck <- if (isTRUE(previous$portable)) .pnet_boundary_initial(s,storage,NULL) else
    pnet_checkpoint(s,file=tempfile("boundary_",tmpdir=dirname(previous$path),fileext=".ck"))
  .pnet_boundary_attach(ck,s,storage)
}

# Diagnostic only. No gc() or Rprofmem in timed production runs.
.pnet107_profile <- function(phase, year, expr) {
  hook <- getOption("landisR.pnet.profile",NULL)
  if (is.null(hook)) return(force(expr))
  if (!is.function(hook)) stop("Invalid PnET profiling hook.")
  t <- proc.time()
  value <- force(expr)
  hook(phase,year,proc.time()-t)
  value
}
