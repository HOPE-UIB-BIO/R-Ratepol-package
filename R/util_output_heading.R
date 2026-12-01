#' @keywords internal
#' @noRd
util_output_heading <- function(msg = "", size = c("h1", "h2", "h3")) {
  size <- match.arg(size)
  sep_line <-
    switch(
      size,
      h1 = "#----------------------------------------------------------#",
      h2 = "#--------------------------------------------------#",
      h3 = "#----------------------------------------#"
    )
  message(sep_line)
  message(msg)
  message(sep_line)
}
