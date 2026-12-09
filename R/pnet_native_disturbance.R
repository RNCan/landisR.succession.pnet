# Opt-in native producer protocol; no dependency on PnET in other packages.
pnet_native_disturbance <- function(extension,type=c("fire","harvest","bda","custom"),
    loss=c(wood=0,root=0,foliage=0),dead_loss=c(woody=0,litter=0),
    loss_by_site=NULL,harvest_age_only=character(),keep_journal=TRUE,keep_receipts=FALSE) {
  type <- match.arg(type)
  if(type=="custom" && !identical(attr(extension,"landis_disturbance_producer",exact=TRUE)$kind,"custom")) stop("Declare a custom ordered journal producer with landis_disturbance_producer().")
  if(!is.character(harvest_age_only)||anyNA(harvest_age_only)||any(!nzchar(harvest_age_only))||
      anyDuplicated(harvest_age_only)|| (type!="harvest"&&length(harvest_age_only))) stop("Invalid age-only harvest prescriptions.")
  if(!is.logical(keep_journal)||length(keep_journal)!=1L||is.na(keep_journal))stop("Invalid keep_journal.")
  if(!is.logical(keep_receipts)||length(keep_receipts)!=1L||is.na(keep_receipts))stop("Invalid keep_receipts.")
  x <- pnet_disturbance(extension,loss=loss,dead_loss=dead_loss,loss_by_site=loss_by_site)
  x$native_type <- type;x$harvest_age_only <- harvest_age_only;x$keep_journal <- keep_journal
  if(type=="custom") x$regeneration <- FALSE
  if(isTRUE(keep_receipts)) x$keep_receipts <- TRUE
  x
}
.pnet_native_callbacks <- function(d,before,after,result,year) {
  q <- landisR::landis_disturbance_requests(result$cohort_requests,before$ctx$ids)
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
.pnet_native_commit <- function(d, s, before, after, result, year, receipt_id=NULL) {
  if (!inherits(after,"landisR_simulation") || !identical(after$format,before$format) ||
      !identical(after$project,before$project) || !identical(after$ctx$ids,before$ctx$ids) ||
      !identical(after$ctx$nrow,before$ctx$nrow) || !identical(after$ctx$ncol,before$ctx$ncol))
    stop("Native disturbance changed project or grid.")
  .pnet_core_check(after,s,strict=FALSE)
  .pnet_check_external_directives(after)
  nr <- before$ctx$nrow
  edits <- .pnet107_profile(paste0(d$native_type,".audit_edits"),year,.pnet_core_edits(after,s,TRUE))
  journal <- .pnet107_profile(paste0(d$native_type,".journal"),year,{
    j <- .pnet_native_callbacks(d,before,after,result,year)
    .pnet_native_audit_edits(j,edits,nr); j
  })
  rng_before <- pnet88_rng_native(.pnet_ptr(s,"pnet_landscape"))$offset
  report <- .pnet107_profile(paste0(d$native_type,".physiology"),year,
    pnet_apply_callbacks(s,journal,rng=after$landis_rng,regeneration=if(identical(d$native_type,"custom")) FALSE else TRUE,observe=FALSE))
  ids <- unique(as.integer(journal$row+(journal$col-1L)*nr))
  # Outside the journal, no positive CSR change is possible after the audit.
  # Project only visited sites here; the strict global audit below is retained.
  .pnet107_profile(paste0(d$native_type,".projection_audit"),year,{
    projection <- .pnet_core_projection(s,nr,ids=ids)
    requested <- .pnet_core_normalize(if(length(ids)) landisR::landis_state(after,"cohorts",cells=ids) else projection$cohorts)
    projected <- .pnet_core_normalize(projection$cohorts)
    key <- function(z)paste(z$cell_id,z$species,z$age,sep="\r")
    projected_key <- key(projected)
    if (!identical(key(requested),projected_key)) stop("Unexpected cohort identities after native disturbance.")
  })
  delta <- projected$biomass-requested$biomass
  report$rounding_n <- sum(delta!=0); report$rounding_delta <- sum(delta)
  report$rng_before <- rng_before; report$rng_after <- after$landis_rng$offset
  report$requested_removed_density <- sum(edits$reduction)
  report$requested_removed_Mg <- report$requested_removed_density*before$project$canonical$cell_length^2/1e6
  updated <- .pnet107_profile(paste0(d$native_type,".sync_check"),year,{
    u <- .pnet_core_sync(after,s,projection=projection,ids=ids)
    .pnet_core_check(u,s); u
  })
  out <- list(simulation=updated,report=report,callbacks=journal)
  if (!is.null(receipt_id)) .pnet107_profile(paste0(d$native_type,".receipts"),year,{
    q <- data.frame(visit=journal$callback_id,
      cell_id=as.integer(journal$row+(journal$col-1L)*nr),species=journal$species,
      age=journal$age,above=journal$above,requested=journal$requested,prescription=journal$prescription)
    e <- landisR::landis_damage_event(receipt_id,year,d$native_type,ids)
    request <- landisR::landis_damage_request(e,q)
    k <- if(nrow(q)) key(q) else character(); p <- if(nrow(projected)) projected_key else character()
    if (anyDuplicated(k)||anyDuplicated(p)) stop("Ambiguous cohort identity for receipt.")
    if (nrow(q)) {
      # Identity matching is order-independent. Avoid sorting/copying this table.
      initial <- landisR::landis_state(before,"cohorts",cells=ids)
      ik <- key(initial); at <- match(k,ik)
      if(anyDuplicated(ik)||anyNA(at)||any(initial$biomass[at]!=q$above))
        stop("Native journal pre-event density differs from CSR.")
    }
    # The native journal supplies the pre-event density. The post-event
    # amount comes from the already computed authoritative projection.
    remaining <- projected$biomass[match(k,p)]; remaining[is.na(remaining)] <- 0
    out$receipt <- list(request=request,receipt=landisR::landis_damage_receipt(request,q$above-remaining,"pnet401"))
  })
  out
}
# Segments execute in one outer succession step, never in a saved run.
# A failure discards the local PnET session; the original raw checkpoint remains.
.pnet_native_run <- function(d,s,before,extension_state,year,id=d$native_type) {
  producer <- attr(d$extension,"landis_disturbance_producer",exact=TRUE)
  segmented <- if (is.null(producer)) identical(d$native_type,"bda") else isTRUE(producer$segmented)
  receipt_number <- 0L
  tx <- landisR::landis_disturbance_transaction(d$extension,before,extension_state,year,
    apply_segment=function(a,b,result,y) {
      receipt_id <- NULL
      if (isTRUE(d$keep_receipts)) {
        receipt_number <<- receipt_number+1L
        receipt_id <- paste(id,y,receipt_number,sep="/")
      }
      .pnet_native_commit(d,s,a,b,result,y,receipt_id)
    },
    segmented=segmented,
    require_segments=identical(d$native_type,"bda") && is.list(extension_state) && !is.null(extension_state$agents))
  result <- tx$result; after <- tx$simulation; segments <- tx$segments
  if (!length(segments)) {
    report <- tx$final$report; journal <- tx$final$callbacks
  } else {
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
  if(isTRUE(d$keep_receipts)) event$damage_receipts <- if(length(segments)) lapply(segments,`[[`,"receipt") else list(tx$final$receipt)
  list(simulation=after,state=result$state,event=event)
}
