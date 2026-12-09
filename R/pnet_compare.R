# Reference-only checks. No PnET physiology is inferred.

#' Convert legacy PnET decimal years to integer monthly keys
#' @param time PnET Time values (year, year + 0.08, ..., year + 0.92).
#' @return Numeric vector containing 12 * year + zero-based month.
#' @export
pnet_reference_month_index <- function(time) {
  if (!is.numeric(time) || anyNA(time) || any(!is.finite(time)))
    stop("Time doit etre numerique et fini.", call. = FALSE)
  yr <- floor(time + 1e-7)
  month0 <- round((time - yr) * 12)
  if (any(month0 < 0 | month0 > 11 |
          abs(time - (yr + month0 / 12)) > 0.0051))
    stop("Time n'est pas un mois PnET reconnaissable.", call. = FALSE)
  12 * yr + month0
}

#' Retrieve the earliest observed monthly record for each C# cohort
#' @param oracle Data frame from pnet_reference_monthly_oracle()$monthly.
#' @return One original diagnostic row per cohort, plus month_index.
#' @details The first C# CSV row is an output observation, not necessarily the
#'   physiological state BEFORE the first monthly time step.
#' @export
pnet_reference_first_observations <- function(oracle) {
  needed <- c("cohort_id", "time", "age", "fol", "root", "wood",
              "nsc", "maint_resp", "nsc_frac")
  if (!is.data.frame(oracle) || !all(needed %in% names(oracle)))
    stop("Oracle incomplet pour les premieres observations.", call. = FALSE)
  m <- pnet_reference_month_index(oracle$time)
  ids <- unique(oracle$cohort_id)
  if (anyNA(ids) || anyDuplicated(paste(oracle$cohort_id, m, sep = ":")))
    stop("Identifiants cohorte/mois absents ou dupliques.", call. = FALSE)
  first <- vapply(ids, function(id) {
    ii <- which(oracle$cohort_id == id)
    ii[which.min(m[ii])]
  }, integer(1))
  out <- oracle[first, , drop = FALSE]
  out$month_index <- m[first]
  rownames(out) <- NULL
  out
}

#' Numeric parity report by cohort and exact calendar month
#' @param reference Monthly LANDIS-II reference data frame.
#' @param candidate Monthly output of the candidate R/Rcpp model.
#' @param variables Variables with exactly the same units and interpretation.
#' @param atol Nonnegative absolute tolerance, default zero.
#' @param rtol Nonnegative relative tolerance, default zero.
#' @param max_examples Mismatch examples retained per variable.
#' @return List with status, variables, missing_keys, extra_keys, examples.
#' @details Never interpolates, invents, merges or silently omits missing months.
#' @export
pnet_reference_compare_monthly <- function(reference, candidate,
  variables = c("lai", "gross_psn", "fol_resp", "maint_resp", "net_psn",
                "fol", "root", "wood", "nsc", "nsc_frac", "fwater", "water"),
  atol = 0, rtol = 0, max_examples = 25L) {
  if (length(atol) != 1L || length(rtol) != 1L ||
      !is.numeric(atol) || !is.numeric(rtol) ||
      !is.finite(atol) || !is.finite(rtol) || atol < 0 || rtol < 0)
    stop("atol et rtol doivent etre des nombres >= 0.", call. = FALSE)
  if (!is.numeric(max_examples) || length(max_examples) != 1L ||
      !is.finite(max_examples) || max_examples < 0 ||
      max_examples != as.integer(max_examples))
    stop("max_examples doit etre un entier positif ou nul.", call. = FALSE)
  variables <- unique(as.character(variables))
  if (!length(variables) || anyNA(variables) || any(!nzchar(variables)) ||
      any(variables %in% c("cohort_id", "time")))
    stop("Liste de variables invalide.", call. = FALSE)
  for (nm in c("reference", "candidate")) {
    df <- get(nm)
    if (!is.data.frame(df) ||
        !all(c("cohort_id", "time", variables) %in% names(df)))
      stop("Table ", nm, " : colonnes obligatoires absentes.", call. = FALSE)
    if (anyNA(df$cohort_id) || anyDuplicated(names(df)) ||
        any(!vapply(df[c("time", variables)], is.numeric, logical(1L))))
      stop("Table ", nm, " : variables ou identifiants invalides.", call. = FALSE)
    if (any(!is.finite(as.matrix(df[, variables, drop = FALSE]))))
      stop("Table ", nm, " : diagnostics manquants/non finis.", call. = FALSE)
  }
  rkey <- paste(reference$cohort_id, pnet_reference_month_index(reference$time), sep = ":")
  ckey <- paste(candidate$cohort_id, pnet_reference_month_index(candidate$time), sep = ":")
  if (anyDuplicated(rkey) || anyDuplicated(ckey))
    stop("Plusieurs enregistrements pour la meme cohorte et le meme mois.", call. = FALSE)
  missing <- setdiff(rkey, ckey)
  extra <- setdiff(ckey, rkey)
  shared <- rkey[rkey %in% ckey]
  ir <- match(shared, rkey)
  ic <- match(shared, ckey)
  summaries <- vector("list", length(variables)); examples <- list()
  for (j in seq_along(variables)) {
    nm <- variables[[j]]
    x <- reference[[nm]][ir]; y <- candidate[[nm]][ic]
    delta <- abs(x - y); bound <- atol + rtol * abs(x)
    bad <- which(delta > bound)
    summaries[[j]] <- data.frame(variable = nm, compared = length(delta),
      mismatches = length(bad),
      max_abs_error = if(length(delta)) max(delta) else NA_real_,
      max_rel_error = if(length(delta)) max(delta / pmax(abs(x), .Machine$double.eps)) else NA_real_,
      stringsAsFactors = FALSE)
    sel <- utils::head(bad, as.integer(max_examples))
    if (length(sel)) examples[[nm]] <- data.frame(key = shared[sel],
      reference = x[sel], candidate = y[sel], abs_error = delta[sel],
      allowed = bound[sel], stringsAsFactors = FALSE)
  }
  summaries <- do.call(rbind, summaries)
  list(status = if(!length(missing) && !length(extra) &&
       all(summaries$mismatches == 0)) "PASS" else "FAIL",
       variables = summaries, missing_keys = missing, extra_keys = extra,
       examples = examples, atol = atol, rtol = rtol,
       compared_months = length(shared))
}
