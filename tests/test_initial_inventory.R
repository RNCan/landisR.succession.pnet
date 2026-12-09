library(landisR.succession.pnet)
folder <- system.file("extdata", "pnet401", package = "landisR.succession.pnet")
p <- pnet_read(folder)
m <- pnet_build(p)
x <- pnet_initial_inventory(m)
stopifnot(nrow(x$cells) == 400L,
          nrow(x$cohorts) == 5796L,
          sum(x$cells$ecoregion_code == 1L) == 380L,
          sum(x$cells$ecoregion_code == 2L) == 20L,
          length(x$offsets) == 401L,
          identical(tail(x$offsets, 1L), 5796L),
          x$cells$community_code[x$cells$row == 9L & x$cells$column == 9L] == 6L)
s <- pnet_state_template(x$cohorts$cohort_id, x$cells$cell_id[x$cells$active])
stopifnot(pnet_check_alignment(s, x$cohorts$cohort_id, x$cells$cell_id[x$cells$active]),
          !s$initialized, all(is.na(as.matrix(s$cohort))))
cat("PASS : import et inventaire de reference structuraux PNET401.\n")
