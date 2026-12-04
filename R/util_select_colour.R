#' @title Select colours of the RRatepol palette
#' @description
#' Return colours of the package palette, which is sampled from the
#' RRatepol logo and also defined in `_brand.yml` for the website. Figures
#' of the package take their colours from here.
#' @param colour_name
#' `character` vector of colour names, or `NULL` (default) for the whole
#' palette. The names are `"ink"`, `"grey_dark"`, `"grey"`, `"grey_mid"`,
#' `"grey_light"`, `"grey_lighter"`, `"paper"`, `"red"`, `"red_dark"`,
#' `"red_soft"`, `"pink"`, and `"blue"`; they match the names in
#' `_brand.yml`, with `_` in place of `-`.
#' @return
#' A named `character` vector of hexadecimal colour codes, in the order of
#' `colour_name`.
#' @details
#' `"blue"` is not in the logo. Figures use it for lines that must stay
#' distinct from the red peak points for readers with colour-vision
#' deficiency. `"grey"` is darkened from the logo grey so that the RoC line
#' stays readable on white.
#'
#' The function stops with an error when `colour_name` is neither
#' `character` nor `NULL`, is an empty vector, or contains a name that is
#' not in the palette (including `NA`).
#' @seealso [util_build_theme()]
#' @keywords internal
util_select_colour <- function(
  colour_name = NULL
) {
  util_check_class(colour_name, c("character", "NULL"))

  # Keep in step with the palette in _brand.yml
  vec_palette <-
    c(
      ink = "#030202",
      grey_dark = "#656565",
      grey = "#838383",
      grey_mid = "#B4B2B2",
      grey_light = "#D7D6D7",
      grey_lighter = "#EBEBEB",
      paper = "#FFFFFF",
      red = "#CC203F",
      red_dark = "#890E24",
      red_soft = "#DC5C52",
      pink = "#DF8F8C",
      blue = "#2C6E9B"
    )

  if (
    is.null(colour_name)
  ) {
    vec_names_selected <-
      names(vec_palette)
  } else {
    util_check_condition(
      condition = length(colour_name) > 0,
      msg = "{.arg colour_name} must contain at least one colour name."
    )

    vec_unknown <-
      setdiff(
        x = colour_name,
        y = names(vec_palette)
      )

    util_check_condition(
      condition = length(vec_unknown) == 0,
      msg = c(
        paste(
          "{.arg colour_name} must contain only names of the RRatepol",
          "palette."
        ),
        "x" = "Unknown: {.val {vec_unknown}}."
      )
    )

    vec_names_selected <- colour_name
  }

  res <-
    vec_palette[vec_names_selected]

  return(res)
}
