# Read the bundled historical generic default table; never infer a calibration.
pnet_succession_defaults <- function(overrides = NULL) {
  path <- system.file("extdata", "pnet401", "PnETGenericDefaultParameters.txt",
                      package = "landisR.succession.pnet", mustWork = TRUE)
  out <- .pnet_key_values(path)
  # The two-column title is metadata, not a physiological parameter.
  out[["PnETGenericDefaultParameters"]] <- NULL
  if (!length(out) || anyDuplicated(tolower(names(out))))
    stop("Invalid bundled PnET generic defaults.", call. = FALSE)
  if (is.null(overrides) || (is.list(overrides) && !length(overrides))) return(out)
  if (!is.list(overrides) || is.null(names(overrides)) || anyNA(names(overrides)) ||
      any(!nzchar(names(overrides))) || anyDuplicated(tolower(names(overrides))) ||
      !all(lengths(overrides) == 1L))
    stop("overrides must be a uniquely named list of scalar values.", call. = FALSE)
  idx <- match(tolower(names(overrides)), tolower(names(out)))
  if (anyNA(idx)) stop("Unknown generic default: ",
                       paste(names(overrides)[is.na(idx)], collapse = ", "), call. = FALSE)
  for (i in seq_along(idx)) {
    x <- overrides[[i]]
    if (!is.atomic(x) || is.factor(x) || is.complex(x) || is.raw(x) ||
        !is.null(dim(x)) || anyNA(x))
      stop("Expected a numeric, logical or character scalar: ", names(overrides)[i], call. = FALSE)
    .pnet_tokens(x, names(overrides)[i])
    out[[idx[i]]] <- x
  }
  out
}
