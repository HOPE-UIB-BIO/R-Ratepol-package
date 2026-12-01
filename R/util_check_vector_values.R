#' @keywords internal
#' @noRd
util_check_vector_values <- function(x, var_list) {
  var_name <- deparse(substitute(x))
  assertthat::assert_that(
    any(var_list %in% x),
    msg = paste0(
      "'", var_name,
      "' must contains one of the following values: ",
      util_paste_as_vector(var_list)
    )
  )
}
