#' @keywords internal
#' @noRd
util_paste_as_vector <- function(var_list, sep = "'") {
  paste(
    paste0(sep, var_list, sep),
    collapse = ", "
  )
}
