#' Planifier les naissances historiques des cohortes pendant le SpinUp PnET 4.0.1
#'
#' Extrait de SiteCohorts.SpinUp (tag v4.0.1) : la premiere annee d'une
#' cohorte d'age A a la date de debut S est S - (A - 1).
#' Ceci calcule UNIQUEMENT l'ordonnancement, jamais la croissance mensuelle.
#' @param inventory Objet pnet_initial_inventory issu de pnet_initial_inventory.
#' @param start_year Annee de debut de la simulation LANDIS-II.
#' @return Tableau de naissances par cellule, dans l'ordre decroissant des ages
#'   (ordre initial preserve pour les ex aequo). Le vrai CSR reste dans landisR.
#' @export
pnet_spinup_birth_schedule <- function(inventory, start_year) {
  if (!inherits(inventory, "pnet_initial_inventory"))
    stop("Un pnet_initial_inventory est requis.", call. = FALSE)
  if (length(start_year) != 1L || is.na(start_year) ||
      !is.finite(start_year) || start_year != floor(start_year))
    stop("start_year doit etre un entier.", call. = FALSE)
  cohorts <- inventory$cohorts
  if (anyNA(cohorts$age) || any(cohorts$age < 1L) || any(cohorts$age > 65535L))
    stop("Ages non compatibles avec ushort du code C#.", call. = FALSE)
  births <- data.frame(
    cell_id = cohorts$cell_id,
    cohort_id = cohorts$cohort_id,
    species = cohorts$species,
    input_age = cohorts$age,
    birth_year = as.integer(start_year - (cohorts$age - 1L)),
    stringsAsFactors = FALSE
  )
  # Stable ordering within each cell: .NET OrderByDescending is stable.
  birth_order <- order(births$cell_id, -births$input_age,
                       seq_len(nrow(births)), method = "radix")
  births[birth_order, , drop = FALSE]
}
