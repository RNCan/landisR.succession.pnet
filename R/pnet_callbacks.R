# Explicit allocation journal; no inference from aggregated CSR differences.
pnet_apply_callbacks <- function(state, callbacks, rng=NULL, regeneration=TRUE, observe=TRUE) {
  h <- .pnet_ptr(state,"pnet_landscape")
  keys <- c("callback_id","row","col","type","species","age","requested","above","wood","root","foliage","woody","litter")
  if (!is.data.frame(callbacks)||anyDuplicated(names(callbacks))||!all(keys%in%names(callbacks))) stop("Invalid callback columns.")
  callbacks <- callbacks[keys]
  for(k in c("callback_id","row","col","age","requested","above")) {
    x <- callbacks[[k]]; lower <- if(k%in%c("requested","above"))0 else 1
    if(!is.numeric(x)||any(!is.finite(x)|x!=trunc(x)|x<lower|x>.Machine$integer.max)) stop("Invalid integer: ",k)
    callbacks[[k]] <- as.integer(x)
  }
  for(k in c("type","species")) {
    x <- callbacks[[k]]
    if(!is.character(x)||anyNA(x)||any(!nzchar(x))) stop("Invalid character column: ",k)
  }
  for(k in c("wood","root","foliage","woody","litter")) {
    x <- callbacks[[k]]
    if(!is.numeric(x)||any(!is.finite(x)|x<0|x>1)) stop("Invalid loss: ",k)
    callbacks[[k]] <- as.double(x)
  }
  for(x in list(regeneration,observe)) if(!is.logical(x)||length(x)!=1L||is.na(x)) stop("Invalid logical flag.")
  if(is.null(rng))rng <- pnet88_rng_native(h)
  if(!is.list(rng)||!is.character(rng$state)||length(rng$state)!=1L||is.na(rng$state)||!is.numeric(rng$offset)||length(rng$offset)!=1L||!is.finite(rng$offset)||rng$offset<0||rng$offset!=trunc(rng$offset)) stop("Invalid RNG.")
  pnet88_apply_native(h,callbacks,rng$state,rng$offset,regeneration,observe)
}
