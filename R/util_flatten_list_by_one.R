#' @title Flatten the list by one level
#' @param data_source A named list
#' @description
#' Returns a flat list whose names are the concatenation of the
#' parent and child names separated by `"-"`.
#' @keywords internal
#' @noRd
util_flatten_list_by_one <- function(data_source) {
  util_check_condition(
    condition = is.list(data_source),
    msg = "{.arg data_source} must be a list, not {.cls {class(data_source)}}."
  )

  names_high <- names(data_source)
  res <- vector("list", 0)
  for (i in seq_along(data_source)) {
    sel_item <- data_source[[i]]
    names(sel_item) <-
      paste(names_high[i], names(sel_item), sep = "-")
    res <- c(res, sel_item)
  }
  return(res)
}
