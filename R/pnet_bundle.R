# A portable explicit save is a directory containing the RDS and immutable
# native checkpoint files. No native checkpoint is expanded into an R RawVector.
# Rebase only our own factory environment, never arbitrary user callbacks.
.pnet108_bundle_walk <- function(x, transform, extension) {
  if(inherits(x,"pnet_succession_config")) {
    x$checkpoint <- transform(x$checkpoint)
    return(x)
  }
  if(!inherits(x,"landisR_coupled_run")) stop("Expected a PnET configuration or coupled run.")
  e <- x$extensions[[extension]]; z <- x$extension_states[[extension]]
  if(is.null(e)||is.null(z)) stop("PnET extension not found: ",extension)
  env <- environment(e$initialize)
  if(!identical(env,environment(e$step)) || !identical(parent.env(env),asNamespace("landisR.succession.pnet")) ||
     !exists("initial",env,inherits=FALSE) || !exists("storage",env,inherits=FALSE))
    stop("Unsupported PnET extension factory for portable save/load.")
  # Copy the factory environment so saving never changes the original run.
  env2 <- list2env(as.list(env,all.names=TRUE),parent=parent.env(env))
  env2$initial <- transform(env$initial)
  environment(e$initialize) <- env2; environment(e$step) <- env2
  x$extensions[[extension]] <- e
  if(inherits(z,"pnet_file_checkpoint")||inherits(z,"pnet_checkpoint")||inherits(z,"pnet_bundle_reference")) z<-transform(z)
  else if(is.list(z)&&!is.null(z$checkpoint)) z$checkpoint<-transform(z$checkpoint)
  else stop("Unsupported PnET extension state.")
  x$extension_states[[extension]] <- z
  x
}
# Explicit export: path must not already exist. Keep original run untouched.
pnet_succession_save <- function(x, path, extension="pnet") {
  stopifnot(is.character(path),length(path)==1L,!is.na(path),nzchar(path))
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  path<-file.path(normalizePath(dirname(path),winslash="/",mustWork=TRUE),basename(path))
  if(file.exists(path)||dir.exists(path))stop("Save directory already exists.")
  tmp<-tempfile(".pnet_bundle_",tmpdir=dirname(path));stopifnot(dir.create(tmp))
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  seen<-new.env(parent=emptyenv()); entries<-list()
  transform<-function(ck) {
    disk<-inherits(ck,"pnet_file_checkpoint")
    if(disk){.pnet_file_validate(ck); key<-ck$path; if(exists(key,seen,inherits=FALSE)) return(get(key,seen,inherits=FALSE))}
    else if(!inherits(ck,"pnet_checkpoint")||!is.raw(ck))stop("Invalid PnET checkpoint.")
    name<-sprintf("checkpoint_%03d.ck",length(entries)+1L); dest<-file.path(tmp,name)
    if(disk){if(!file.copy(ck$path,dest,overwrite=FALSE))stop("Cannot copy native checkpoint.")
      if(!identical(unname(tools::md5sum(ck$path)),unname(tools::md5sum(dest))))stop("Checkpoint copy mismatch.")
    }else writeBin(unclass(ck),dest)
    md5<-unname(tools::md5sum(dest));bytes<-file.info(dest)$size
    if(is.na(md5)||is.na(bytes))stop("Cannot verify checkpoint copy.")
    entries[[length(entries)+1L]]<<-data.frame(name=name,md5=md5,bytes=bytes,stringsAsFactors=FALSE)
    ref<-structure(list(name=name),class="pnet_bundle_reference")
    if(disk)assign(key,ref,seen)
    ref
  }
  y<-.pnet108_bundle_walk(x,transform,extension)
  saveRDS(list(format="pnet-bundle-v1",extension=extension,object=y),file.path(tmp,"run.rds"))
  utils::write.csv(do.call(rbind,entries),file.path(tmp,"manifest.csv"),row.names=FALSE)
  if(file.exists(path)||dir.exists(path)||!file.rename(tmp,path))stop("Cannot commit portable save directory.")
  invisible(path)
}
pnet_succession_load <- function(path) {
  path<-normalizePath(path,winslash="/",mustWork=TRUE)
  m<-utils::read.csv(file.path(path,"manifest.csv"),stringsAsFactors=FALSE)
  if(!identical(names(m),c("name","md5","bytes"))||!nrow(m)||anyNA(m)||anyDuplicated(m$name)||!all(grepl("^checkpoint_[0-9]+\\.ck$",m$name)))stop("Invalid PnET bundle manifest.")
  files<-file.path(path,m$name)
  if(!identical(as.double(file.info(files)$size),as.double(m$bytes))||!identical(unname(tools::md5sum(files)),m$md5))stop("Missing or corrupt checkpoint in portable save.")
  y<-readRDS(file.path(path,"run.rds"));if(!identical(y$format,"pnet-bundle-v1"))stop("Unknown PnET bundle format.")
  transform<-function(ref){
    if(!inherits(ref,"pnet_bundle_reference")||length(ref$name)!=1L||!ref$name%in%m$name)stop("Invalid portable checkpoint reference.")
    f<-file.path(path,ref$name);info<-file.info(f)
    structure(list(path=f,bytes=as.double(info$size),mtime=as.numeric(info$mtime),portable=TRUE),class="pnet_file_checkpoint")
  }
  # A run originally created with raw storage expects raw state. On import,
  # switch only our factory's storage to persistent (disk refs stay authoritative).
  x<-.pnet108_bundle_walk(y$object,transform,y$extension)
  if(inherits(x,"landisR_coupled_run")) {env<-environment(x$extensions[[y$extension]]$step);env$storage<-"persistent"}
  x
}
