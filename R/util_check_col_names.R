#' @keywords internal
#' @noRd
util_check_col_names <- function(x, var_list) {
  var_name <- deparse(substitute(x))
  assertthat::assert_that(
    all(var_list %in% names(x)),
    msg = paste0(
      "'", var_name,
      "' must contains following columns: ",
      util_paste_as_vector(var_list)
    )
  )
}
