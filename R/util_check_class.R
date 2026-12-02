#' @keywords internal
#' @noRd
util_check_class <- function(x, sel_class) {
  var_name <- deparse(substitute(x))
  assertthat::assert_that(
    any(class(x) %in% sel_class),
    msg = paste0(
      "'", var_name, "' must be one of the following: ",
      util_paste_as_vector(sel_class)
    )
  )
}
