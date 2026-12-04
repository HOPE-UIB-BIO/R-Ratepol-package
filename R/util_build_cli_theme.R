#' @title Build the cli theme of RRatepol console output
#' @description
#' Return the cli theme that [util_output_heading()] uses: the rule of a
#' level-1 heading and the text of level-2 and level-3 headings in the red
#' of the package palette (see [util_select_colour()]). Other output keeps
#' the cli defaults.
#' @return
#' A `list` with the elements `h1`, `h2`, and `h3`, for the `theme`
#' argument of [cli::cli_div()].
#' @details
#' Colours are ANSI styles, which cli prints only where the console
#' supports them; elsewhere, and when the environment variable `NO_COLOR`
#' is set, the output is plain text.
#' @seealso [util_output_heading()], [util_select_colour()]
#' @keywords internal
util_build_cli_theme <- function() {
  sel_red <-
    unname(
      util_select_colour(colour_name = "red")
    )

  # A style given to cli_div() replaces the built-in style of the same
  #    element, so the built-in margins and formats are carried over
  list_builtin <-
    cli::builtin_theme()

  res <-
    list(
      h1 = utils::modifyList(
        x = purrr::chuck(list_builtin, "h1"),
        val = list(
          fmt = function(x) {
            cli::rule(
              left = x,
              line_col = sel_red
            )
          }
        )
      ),
      h2 = utils::modifyList(
        x = purrr::chuck(list_builtin, "h2"),
        val = list(color = sel_red)
      ),
      h3 = utils::modifyList(
        x = purrr::chuck(list_builtin, "h3"),
        val = list(color = sel_red)
      )
    )

  return(res)
}
