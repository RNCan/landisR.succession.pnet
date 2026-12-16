# Read the tested LANDIS-II v7 8-bit GIS binary input raster subset.
# The 20x20 example is HEAD74, 128-byte header, 1 byte per cell.
# This is an import-only adapter. It does not redefine landisR's CSR.

#' Read an 8-bit LANDIS-II v7 .gis input map
#'
#' Only the byte-valued HEAD74 representation confirmed in the reference
#' scenario is supported. More general LANDIS-II rasters must be handled
#' by a dedicated importer and are rejected explicitly.
#'
#' @param path Path of the binary input file.
#' @return An integer matrix with rows and columns matching the raster.
#' @export
pnet_read_gis <- function(path) {
  if (length(path) != 1L || !is.character(path) || !file.exists(path))
    stop("Fichier GIS introuvable : ", paste(path, collapse = ","), call. = FALSE)
  size <- file.info(path)$size
  if (is.na(size) || size < 129)
    stop("Fichier GIS trop court : ", path, call. = FALSE)
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  header <- readBin(con, what = "raw", n = 128L)
  if (length(header) != 128L || !identical(rawToChar(header[1:6]), "HEAD74"))
    stop("Format GIS non reconnu (HEAD74 attendu) : ", path, call. = FALSE)
  get_i32 <- function(offset) {
    readBin(header[seq.int(offset + 1L, offset + 4L)], what = integer(),
            n = 1L, size = 4L, endian = "little", signed = TRUE)
  }
  if (!isTRUE(get_i32(8L)==1L)) stop("GIS HEAD74 byte width required.",call.=FALSE)
  ncol <- get_i32(16L)
  nrow <- get_i32(20L)
  if (is.na(ncol) || is.na(nrow) || ncol < 1L || nrow < 1L || as.double(nrow) * ncol > .Machine$integer.max)
    stop("Dimensions GIS non valides : ", path, call. = FALSE)
  ncell <- as.integer(nrow * ncol)
  if (size != 128 + as.double(ncell)) {
    stop("GIS HEAD74 non pris en charge (attendu 1 octet/cellule, ",
         nrow, "x", ncol, ", obtenu ", size, " octets).", call. = FALSE)
  }
  values <- readBin(con, what = "raw", n = ncell)
  if (length(values) != ncell) stop("GIS tronque : ", path, call. = FALSE)
  matrix(as.integer(values), nrow = nrow, ncol = ncol, byrow = TRUE)
}

.pnet_map_matrix <- function(x, name) {
  if (is.matrix(x)) {
    if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) ||
        any(x != floor(x)) || any(x < 0 | x > .Machine$integer.max))
      stop(name, " : matrice de codes entiers >= 0 attendue.", call. = FALSE)
    return(matrix(as.integer(x), nrow = nrow(x), ncol = ncol(x),
                  dimnames = dimnames(x)))
  }
  if (is.character(x) && length(x) == 1L) return(pnet_read_gis(x))
  stop(name, " doit etre une matrice de codes ou un fichier .gis HEAD74.",
       call. = FALSE)
}
