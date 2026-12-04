# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_select_colour() errors when colour_name is not character",
  {
    purrr::walk(
      .x = base::list(1, TRUE, base::list("red")),
      .f = ~ testthat::expect_error(
        util_select_colour(colour_name = .x),
        "^`colour_name` must be of class <character> or <NULL>, not <.+>[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_select_colour() errors on an unknown colour name",
  {
    testthat::expect_error(
      util_select_colour(
        colour_name = base::c("red", "green", "purple")
      ),
      base::paste0(
        "^`colour_name` must contain only names of the RRatepol palette[.]\n",
        "x Unknown: \"green\" and \"purple\"[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_select_colour() errors on NA and empty colour_name",
  {
    purrr::walk(
      .x = base::list(NA_character_, base::character(0)),
      .f = ~ testthat::expect_error(
        util_select_colour(colour_name = .x),
        "^`colour_name` must"
      )
    )
  }
)

# ================================================================ #
# 2. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_select_colour() returns the whole palette by default",
  {
    res <-
      util_select_colour()

    testthat::expect_type(res, "character")

    testthat::expect_equal(
      res,
      base::c(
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
    )
  }
)

testthat::test_that(
  "util_select_colour() returns the colours in the requested order",
  {
    res <-
      util_select_colour(
        colour_name = base::c("blue", "red", "blue")
      )

    testthat::expect_equal(
      res,
      base::c(
        blue = "#2C6E9B",
        red = "#CC203F",
        blue = "#2C6E9B"
      )
    )
  }
)

testthat::test_that(
  "util_select_colour() returns valid colours",
  {
    res <-
      util_select_colour()

    testthat::expect_length(res, 12)

    testthat::expect_true(
      base::all(
        base::grepl("^#[0-9A-F]{6}$", res)
      )
    )

    testthat::expect_no_error(
      grDevices::col2rgb(res)
    )

    testthat::expect_false(
      base::anyDuplicated(res) > 0
    )
  }
)

# ================================================================ #
# 3. Agreement with _brand.yml                                     #
# ================================================================ #

# _brand.yml is excluded from the package build, so this test runs only
#    from the source tree (devtools::test()), not in R CMD check
testthat::test_that(
  "util_select_colour() matches the palette in _brand.yml",
  {
    path_brand <-
      testthat::test_path("..", "..", "_brand.yml")

    testthat::skip_if_not(
      base::file.exists(path_brand),
      message = "_brand.yml is not available"
    )

    vec_lines <-
      base::readLines(
        con = path_brand,
        warn = FALSE
      )

    # The palette block runs from "  palette:" to the next key indented
    #    by two spaces
    index_start <-
      base::grep(
        pattern = "^  palette:",
        x = vec_lines
      )

    vec_keys_after <-
      base::grep(
        pattern = "^  [a-z]",
        x = vec_lines
      )

    index_end <-
      base::min(vec_keys_after[vec_keys_after > index_start]) - 1

    vec_palette_block <-
      vec_lines[(index_start + 1):index_end]

    pattern_colour <- "^    ([a-z-]+): \"(#[0-9A-Fa-f]{6})\"$"

    vec_palette_lines <-
      base::grep(
        pattern = pattern_colour,
        x = vec_palette_block,
        value = TRUE
      )

    vec_brand_names <-
      base::gsub(
        pattern = "-",
        replacement = "_",
        x = base::sub(
          pattern = pattern_colour,
          replacement = "\\1",
          x = vec_palette_lines
        )
      )

    vec_brand <-
      base::toupper(
        base::sub(
          pattern = pattern_colour,
          replacement = "\\2",
          x = vec_palette_lines
        )
      ) %>%
      rlang::set_names(vec_brand_names)

    testthat::expect_equal(
      base::sort(base::names(util_select_colour())),
      base::sort(base::names(vec_brand))
    )

    testthat::expect_equal(
      util_select_colour()[base::names(vec_brand)],
      vec_brand
    )
  }
)
