# Reference read-only diagnostics for the PnET-Succession 4.0.1 oracle.
# No physiological model is implemented or inferred here.

#' Match initial LANDIS-R cohorts to LANDIS-II PnET reference CSV files
#'
#' @param model A pnet_model_config produced by pnet_build().
#' @param inventory A pnet_initial_inventory from pnet_initial_inventory().
#' @param reference Directory of the verified PnET 4.0.1 reference run.
#' @param site_name An output site name declared in PnEToutputsites.txt.
#' @return Data frame with immutable cell/cohort identifiers and original CSV paths.
#' @export
pnet_reference_cohort_index <- function(model, inventory, reference,
                                        site_name = "Site1") {
  if (!inherits(model, "pnet_model_config") ||
      !inherits(inventory, "pnet_initial_inventory"))
    stop("Model and inventory must be created by the PnET import functions.", call. = FALSE)
  if (!dir.exists(reference)) stop("Reference directory not found: ", reference, call. = FALSE)
  declared <- model$output_sites
  if (!is.data.frame(declared) ||
      !all(c("PNEToutputsites", "Row", "Column") %in% names(declared)))
    stop("Output sites must declare PNEToutputsites, Row and Column.", call. = FALSE)
  sites <- which(as.character(declared$PNEToutputsites) == site_name)
  if (length(sites) != 1L) stop("Unknown or duplicate output site: ", site_name, call. = FALSE)
  r <- as.integer(declared$Row[sites])
  c <- as.integer(declared$Column[sites])
  if (is.na(r) || is.na(c) || r < 1L || c < 1L ||
      r > inventory$nrow || c > inventory$ncol)
    stop("Output site coordinates are outside the landscape.", call. = FALSE)
  cid <- as.integer((r - 1L) * inventory$ncol + c)
  cell <- inventory$cells[inventory$cells$cell_id == cid, , drop = FALSE]
  if (nrow(cell) != 1L || !isTRUE(cell$active))
    stop("Output site is not an active LANDIS-R cell.", call. = FALSE)
  x <- inventory$cohorts[inventory$cohorts$cell_id == cid, , drop = FALSE]
  if (nrow(x) < 1L) stop("No cohorts at this output site.", call. = FALSE)
  if (is.null(model$config$StartYear) || length(model$config$StartYear) != 1L)
    stop("StartYear is required for cohort identity matching.", call. = FALSE)
  year <- as.integer(model$config$StartYear)
  if (is.na(year)) stop("StartYear must be numeric.", call. = FALSE)
  x$establishment_year <- as.integer(year - x$age + 1L)
  x$site_name <- site_name
  x$row <- r
  x$column <- c
  x$ecoregion_code <- cell$ecoregion_code
  x$community_code <- cell$community_code
  x$filename <- paste0("Cohort_", x$species, "_", x$establishment_year, ".csv")
  if (anyDuplicated(x$filename))
    stop("Ambiguous cohort filenames: duplicate species and establishment years.", call. = FALSE)
  out_dir <- file.path(reference, "output", "PNEToutputsites", site_name)
  if (!dir.exists(out_dir)) stop("Reference output site directory missing: ", out_dir, call. = FALSE)
  observed <- list.files(out_dir, pattern = "^Cohort_.*\\.csv$", full.names = FALSE)
  absent <- setdiff(x$filename, observed)
  extras <- setdiff(observed, x$filename)
  if (length(absent) || length(extras))
    stop("Cohort CSV mismatch. Missing: ", paste(absent, collapse = ", "),
         "; unexpected: ", paste(extras, collapse = ", "), call. = FALSE)
  x$csv_path <- file.path(out_dir, x$filename)
  x
}

#' Import a LANDIS-II PnET reference CSV while dropping an empty trailing field
#'
#' @param path A reference CSV path.
#' @return A data.frame with unmodified column names and numeric quantities.
#' @export
pnet_reference_read_csv <- function(path) {
  if (!file.exists(path)) stop("Reference CSV missing: ", path, call. = FALSE)
  lines <- readLines(path, warn = FALSE)
  if (length(lines) < 2L) stop("Reference CSV is empty: ", path, call. = FALSE)
  # Historical PnET 4.0.1 output has a final comma after every row.
  # Remove only that empty field, never invent physiological observations.
  cleaned <- sub(",[[:space:]]*$", "", lines)
  ans <- utils::read.csv(text = paste(cleaned, collapse = "\n"),
                         header = TRUE, check.names = FALSE,
                         stringsAsFactors = FALSE, na.strings = c("", "NA"), dec = ".")
  if (!"Time" %in% names(ans) || !is.numeric(ans[["Time"]]) || anyNA(ans[["Time"]]))
    stop("Invalid Time column in: ", path, call. = FALSE)
  ans
}

#' Build a monthly, cohort-resolved numeric oracle for one reference output site
#'
#' @param index Data frame created by pnet_reference_cohort_index().
#' @param through_year The end year of the simulation, for consistency checking.
#' @return A list with cohort-level coverage and a monthly diagnostic table.
#'   This does not generate any new physiological values.
#' @export
pnet_reference_monthly_oracle <- function(index, through_year = NULL) {
  needed <- c("cohort_id", "cell_id", "species", "age", "establishment_year", "csv_path")
  if (!is.data.frame(index) || !all(needed %in% names(index)))
    stop("Invalid reference cohort index.", call. = FALSE)
  required_vars <- c("Time", "Age(yr)", "LAI(m2)", "GrossPsn(gC_m2_mo)",
    "FolResp(gC_m2_mo)", "MaintenanceRespiration(gC_mo)",
    "NetPsn(gC_m2_mo)", "Fol(gDW)", "Root(gDW)", "Wood(gDW)",
    "NSC(gC)", "NSCfrac(-)", "fWater(-)", "water(mm/m)")
  obs <- vector("list", nrow(index))
  coverage <- vector("list", nrow(index))
  for (i in seq_len(nrow(index))) {
    data <- pnet_reference_read_csv(index$csv_path[[i]])
    missing <- setdiff(required_vars, names(data))
    if (length(missing))
      stop("Missing physiological diagnostics in ", index$filename[[i]],
           ": ", paste(missing, collapse = ", "), call. = FALSE)
    if (anyNA(data[required_vars]) || any(!vapply(data[required_vars],
         is.numeric, logical(1))))
      stop("Missing or nonnumeric diagnostic values in ", index$filename[[i]], call. = FALSE)
    years <- floor(data[["Time"]] + 1e-7)
    firstyear <- as.integer(index$establishment_year[[i]])
    lastyear <- max(years)
    if (min(years) != firstyear ||
        !identical(as.integer(sort(unique(years))), seq.int(firstyear, lastyear)) ||
        any(tabulate(match(years, seq.int(firstyear, lastyear)),
                     nbins = lastyear-firstyear+1L) != 12L))
      stop("Monthly chronology inconsistent for ", index$filename[[i]], call. = FALSE)
    if (data[["Age(yr)"]][[1L]] != 1)
      stop("First cohort age is not 1 in ", index$filename[[i]], call. = FALSE)
    if (!is.null(through_year) && lastyear > through_year)
      stop("Cohort output extends past the simulation end.", call. = FALSE)
    coverage[[i]] <- data.frame(cohort_id = index$cohort_id[[i]],
        species = index$species[[i]], establishment_year = firstyear,
        first_year = min(years), last_year = lastyear,
        monthly_records = nrow(data), survived_to_end = if (is.null(through_year))
          NA else lastyear == through_year,
        stringsAsFactors = FALSE)
    o <- data[, required_vars, drop = FALSE]
    names(o) <- c("time", "age", "lai", "gross_psn", "fol_resp", "maint_resp",
                  "net_psn", "fol", "root", "wood", "nsc", "nsc_frac", "fwater", "water")
    o$cohort_id <- index$cohort_id[[i]]
    o$cell_id <- index$cell_id[[i]]
    o$species <- index$species[[i]]
    o$establishment_year <- firstyear
    obs[[i]] <- o[, c("cohort_id", "cell_id", "species", "establishment_year",
                      "time", "age", "lai", "gross_psn", "fol_resp", "maint_resp",
                      "net_psn", "fol", "root", "wood", "nsc", "nsc_frac", "fwater", "water")]
  }
  list(coverage = do.call(rbind, coverage), monthly = do.call(rbind, obs))
}
