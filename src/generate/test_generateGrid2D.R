source(file.path("R", "generateGrid2D.R"))

g <- generateGrid2D(n_years = 2, n_days = 3, first_year = 2001)
stopifnot(
  nrow(g) == 6L,
  identical(g$year, c(2001L, 2001L, 2001L, 2002L, 2002L, 2002L)),
  identical(g$day, c(1L, 2L, 3L, 1L, 2L, 3L)),
  identical(g$absolute_day, 1:6),
  identical(class(g), c("synthetic_grid_2d", "data.frame"))
)

bad_inputs <- list(
  list(n_years = 0),
  list(n_years = 2.5),
  list(n_years = NA_real_),
  list(n_years = 2, n_days = 0)
)
for (args in bad_inputs) {
  failed <- try(do.call(generateGrid2D, args), silent = TRUE)
  stopifnot(inherits(failed, "try-error"))
}

message("generateGrid2D tests passed")
