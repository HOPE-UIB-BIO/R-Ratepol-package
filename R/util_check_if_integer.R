#' @keywords internal
#' @noRd
util_check_if_integer <- function(x) {
  var_name <- deparse(substitute(x))
  assertthat::assert_that(
    round(x) == x,
    msg = paste0("'", var_name, "' must be an integer")
  )
}
