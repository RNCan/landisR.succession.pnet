# Opt-in native producer protocol; no dependency on PnET in other packages.
pnet_native_disturbance <- function(extension,type=c("fire","harvest","bda"),
    loss=c(wood=0,root=0,foliage=0),dead_loss=c(woody=0,litter=0),
    loss_by_site=NULL,harvest_age_only=character(),keep_journal=TRUE) {
  type <- match.arg(type)
  if(!is.character(harvest_age_only)||anyNA(harvest_age_only)||any(!nzchar(harvest_age_only))||
      anyDuplicated(harvest_age_only)|| (type!="harvest"&&length(harvest_age_only))) stop("Invalid age-only harvest prescriptions.")
  if(!is.logical(keep_journal)||length(keep_journal)!=1L||is.na(keep_journal))stop("Invalid keep_journal.")
  x <- pnet_disturbance(extension,loss=loss,dead_loss=dead_loss,loss_by_site=loss_by_site)
  x$native_type <- type;x$harvest_age_only <- harvest_age_only;x$keep_journal <- keep_journal
  x
}
.pnet_native_callbacks <- function(d,before,after,result,year) {
  q <- result$cohort_requests
  keys <- c("visit","cell_id","species","age","above","requested","prescription")
  if(!is.data.frame(q)||anyDuplicated(names(q))||!all(keys%in%names(q)))
    stop("Missing native cohort request journal; use the v88.1 candidate disturbance packages.")
  q <- q[keys]
  for(k in c("visit","cell_id","age","above","requested")) {
    x <- q[[k]];lo <- if(k=="requested")0 else 1
    if(!is.numeric(x)||any(!is.finite(x)|x!=trunc(x)|x<lo|x>.Machine$integer.max))stop("Invalid native request column: ",k)
    q[[k]] <- as.integer(x)
  }
  if(!is.character(q$species)||anyNA(q$species)||any(!nzchar(q$species))||
      !is.character(q$prescription)||anyNA(q$prescription)||!all(q$cell_id%in%before$ctx$ids))stop("Invalid native journal identities.")
  age_only <- if(d$native_type=="fire")rep(TRUE,nrow(q)) else if(d$native_type=="harvest")q$prescription%in%d$harvest_age_only else rep(FALSE,nrow(q))
  if(d$native_type=="fire"&&any(q$requested!=q$above))stop("Fire producer must report only deaths.")
  o <- pnet883_order_native(q,age_only)
  q <- q[o,,drop=FALSE]
  nr <- before$ctx$nrow;ids <- unique(q$cell_id)
  a <- data.frame(callback_id=q$visit,row=as.integer((q$cell_id-1L)%%nr+1L),col=as.integer((q$cell_id-1L)%/%nr+1L),
    type=rep(paste0("disturbance:",d$native_type),nrow(q)),species=q$species,age=q$age,requested=q$requested,above=q$above,
    wood=rep(unname(d$loss["wood"]),nrow(q)),root=rep(unname(d$loss["root"]),nrow(q)),foliage=rep(unname(d$loss["foliage"]),nrow(q)),
    woody=rep(unname(d$dead_loss["woody"]),nrow(q)),litter=rep(unname(d$dead_loss["litter"]),nrow(q)),prescription=q$prescription)
  if(!is.null(d$loss_by_site)) {
    l <- .pnet_validate_forcing_table(d$loss_by_site(before,after,result$events,year,ids),
      data.frame(cell_id=integer(),wood=double(),root=double(),foliage=double(),woody=double(),litter=double()))
    if(anyDuplicated(l$cell_id)||!setequal(l$cell_id,ids)||any(as.matrix(l[-1L])<0|as.matrix(l[-1L])>1))stop("Invalid site-specific losses.")
    for(k in names(l)[-1L])a[[k]] <- l[[k]][match(q$cell_id,l$cell_id)]
  }
  a
}
# Independently cross-check positive native requests against legacy CSR changes.
# This audit never supplies any missing callbacks or determines their order.
.pnet_native_audit_edits <- function(journal,edits,nr) {
  j <- journal[journal$requested>0L,,drop=FALSE]
  if(nrow(j)!=nrow(edits))stop("Native request and CSR reduction counts disagree.")
  if(!nrow(j))return(invisible(TRUE))
  key <- function(z)paste(z$row,z$col,z$species,z$age,sep="\r")
  k <- key(j); e <- key(edits)
  if(anyDuplicated(k)||anyDuplicated(e)||!setequal(k,e)||
    any(as.double(j$requested)!=as.double(edits$reduction[match(k,e)])))stop("Native requests and CSR reductions disagree.")
  invisible(TRUE)
}

# A single producer segment. Native edits are audited before physiological
# allocation. The projection is authoritative, not the aggregate CSR target.
.pnet_native_commit <- function(d, s, before, after, result, year) {
  if (!inherits(after,"landisR_simulation") || !identical(after$format,before$format) ||
      !identical(after$project,before$project) || !identical(after$ctx$ids,before$ctx$ids) ||
      !identical(after$ctx$nrow,before$ctx$nrow) || !identical(after$ctx$ncol,before$ctx$ncol))
    stop("Native disturbance changed project or grid.")
  .pnet_core_check(after,s,strict=FALSE)
  .pnet_check_external_directives(after)
  nr <- before$ctx$nrow
  edits <- .pnet_core_edits(after,s,TRUE)
  journal <- .pnet_native_callbacks(d,before,after,result,year)
  .pnet_native_audit_edits(journal,edits,nr)
  rng_before <- pnet88_rng_native(.pnet_ptr(s,"pnet_landscape"))$offset
  report <- pnet_apply_callbacks(s,journal,rng=after$landis_rng,regeneration=TRUE,observe=FALSE)
  ids <- unique(as.integer(journal$row+(journal$col-1L)*nr))
  # Outside the journal, no positive CSR change is possible after the audit.
  # Project only visited sites here; the strict global audit below is retained.
  projection <- .pnet_core_projection(s,nr,ids=ids)
  requested <- .pnet_core_normalize(if(length(ids)) landisR::landis_state(after,"cohorts",cells=ids) else projection$cohorts)
  projected <- .pnet_core_normalize(projection$cohorts)
  key <- function(z)paste(z$cell_id,z$species,z$age,sep="\r")
  if (!identical(key(requested),key(projected))) stop("Unexpected cohort identities after native disturbance.")
  delta <- projected$biomass-requested$biomass
  report$rounding_n <- sum(delta!=0); report$rounding_delta <- sum(delta)
  report$rng_before <- rng_before; report$rng_after <- after$landis_rng$offset
  report$requested_removed_density <- sum(edits$reduction)
  report$requested_removed_Mg <- report$requested_removed_density*before$project$canonical$cell_length^2/1e6
  updated <- .pnet_core_sync(after,s,projection=projection,ids=ids)
  .pnet_core_check(updated,s)
  list(simulation=updated,report=report,callbacks=journal)
}
# Segments execute in one outer succession step, never in a saved run.
# A failure discards the local PnET session; the original raw checkpoint remains.
.pnet_native_run <- function(d,s,before,extension_state,year) {
  if(!is.null(before$pnet_callback_journal)||!is.null(before$landis_disturbance_commit))
    stop("Reserved disturbance protocol field already present.")
  segments <- list()
  input <- before; input$pnet_callback_journal <- TRUE
  if (identical(d$native_type,"bda")) {
    input$landis_disturbance_commit <- function(a,b,events,requests,y) {
      if (!identical(as.integer(y),as.integer(year))) stop("Invalid commit calendar.")
      z <- .pnet_native_commit(d,s,a,b,list(events=events,cohort_requests=requests),y)
      segments[[length(segments)+1L]] <<- list(report=z$report,callbacks=z$callbacks)
      z$simulation
    }
  }
  result <- d$extension$step(input,extension_state,year)
  if (!is.list(result)||!all(c("simulation","state")%in%names(result))) stop("Invalid native disturbance result.")
  after <- result$simulation
  if (!inherits(after,"landisR_simulation") || !identical(after$format,before$format) ||
      !identical(after$project,before$project) || !identical(after$ctx$ids,before$ctx$ids) ||
      !identical(after$ctx$nrow,before$ctx$nrow) || !identical(after$ctx$ncol,before$ctx$ncol))
    stop("Native disturbance changed project or grid.")
  after$pnet_callback_journal <- NULL; after$landis_disturbance_commit <- NULL
  if (!length(segments)) {
    if (identical(d$native_type,"bda") && is.list(extension_state) && !is.null(extension_state$agents))
      stop("Multi-agent BDA requires the segmented producer (candidate 0.0.0.9016 or newer).")
    if (!is.null(result$disturbance_commits)) stop("Producer claims a commit that did not occur.")
    z <- .pnet_native_commit(d,s,before,after,result,year)
    report <- z$report; journal <- z$callbacks; after <- z$simulation
  } else {
    if (!identical(result$disturbance_commits,as.integer(length(segments)))) stop("Producer commit count mismatch.")
    .pnet_core_check(after,s); .pnet_check_external_directives(after)
    # Keep visit IDs unique across agents, including gaps caused by empty visits.
    last <- 0L
    journals <- lapply(segments,function(z){
      q <- z$callbacks
      if(nrow(q)){q$callback_id <- q$callback_id+last; last <<- max(q$callback_id)}
      q
    })
    journal <- do.call(rbind,journals); rownames(journal) <- NULL
    # Check the aggregated producer journal independently of the segment ledger.
    audit <- d; audit$loss_by_site <- NULL
    raw <- .pnet_native_callbacks(audit,before,after,result,year)
    cols <- c("callback_id","row","col","type","species","age","requested","above","prescription")
    if (!identical(unname(as.list(raw[cols])),unname(as.list(journal[cols]))))
      stop("Producer aggregate journal does not match committed segments.")
    report <- segments[[1L]]$report
    sums <- c("killed","partial","zero","external_draws","allocations","dead_woody_lost",
              "dead_litter_lost","rounding_n","rounding_delta","requested_removed_density","requested_removed_Mg")
    for(k in sums) report[[k]] <- sum(vapply(segments,function(z)as.double(z$report[[k]]),numeric(1L)))
    report$affected <- nrow(unique(journal[c("row","col")]))
    report$rng_after <- segments[[length(segments)]]$report$rng_after
    report$segments <- lapply(segments,`[[`,"report")
  }
  report$commit_count <- length(segments)
  after$pnet_callback_journal <- NULL; after$landis_disturbance_commit <- NULL
  event <- list(report=report,events=result$events)
  if(isTRUE(d$keep_journal)) event$callbacks <- journal
  list(simulation=after,state=result$state,event=event)
}
