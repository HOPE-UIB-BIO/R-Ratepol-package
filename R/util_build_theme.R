#' @title Build the ggplot2 theme of RRatepol figures
#' @description
#' Return the theme that the package figures use: [ggplot2::theme_classic()]
#' with text, axis lines, and ticks in the colours of the package palette
#' (see [util_select_colour()]). The font family stays the default of
#' ggplot2.
#' @return
#' A complete `ggplot2` theme (class `theme`): text, axis titles, axis
#' lines, and axis ticks in `"ink"`, axis labels in `"grey_dark"`.
#' @seealso [util_select_colour()], [plot_roc()]
#' @keywords internal
util_build_theme <- function() {
  sel_ink <-
    unname(
      util_select_colour(colour_name = "ink")
    )

  sel_grey_dark <-
    unname(
      util_select_colour(colour_name = "grey_dark")
    )

  res <-
    ggplot2::theme_classic() +
    ggplot2::theme(
      text = ggplot2::element_text(colour = sel_ink),
      axis.title = ggplot2::element_text(colour = sel_ink),
      axis.text = ggplot2::element_text(colour = sel_grey_dark),
      axis.line = ggplot2::element_line(colour = sel_ink),
      axis.ticks = ggplot2::element_line(colour = sel_ink)
    )

  return(res)
}
