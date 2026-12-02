# ================================================================ #
# 1. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_build_cli_theme() returns a theme for the three heading levels",
  {
    res <-
      util_build_cli_theme()

    testthat::expect_type(res, "list")

    testthat::expect_named(
      res,
      base::c("h1", "h2", "h3")
    )
  }
)

testthat::test_that(
  "util_build_cli_theme() colours headings in the palette red",
  {
    res <-
      util_build_cli_theme()

    sel_red <-
      base::unname(
        util_select_colour(colour_name = "red")
      )

    testthat::expect_equal(
      purrr::chuck(res, "h2", "color"),
      sel_red
    )

    testthat::expect_equal(
      purrr::chuck(res, "h3", "color"),
      sel_red
    )

    testthat::expect_type(
      purrr::chuck(res, "h1", "fmt"),
      "closure"
    )
  }
)

# ================================================================ #
# 2. Use in cli output                                             #
# ================================================================ #

testthat::test_that(
  "util_build_cli_theme() draws the h1 rule in red with ANSI colours",
  {
    testthat::local_reproducible_output(crayon = TRUE)

    vec_messages <-
      testthat::capture_messages({
        cli::cli_div(theme = util_build_cli_theme())
        cli::cli_h1("Estimation")
      })

    text_output <-
      base::paste(
        vec_messages,
        collapse = ""
      )

    # With 8 ANSI colours, the palette red is printed as red (31), and
    #    the cyan (36) of the default cli theme is gone
    testthat::expect_match(text_output, "\033[31m", fixed = TRUE)

    testthat::expect_no_match(text_output, "\033[36m", fixed = TRUE)
  }
)

testthat::test_that(
  "util_build_cli_theme() gives plain text without ANSI colours",
  {
    testthat::local_reproducible_output(crayon = FALSE)

    vec_messages <-
      testthat::capture_messages({
        cli::cli_div(theme = util_build_cli_theme())
        cli::cli_h1("Estimation")
        cli::cli_h2("Settings")
      })

    text_output <-
      base::paste(
        vec_messages,
        collapse = ""
      )

    testthat::expect_no_match(text_output, "\033[", fixed = TRUE)

    testthat::expect_match(text_output, "-- Estimation -")

    testthat::expect_match(text_output, "-- Settings --")
  }
)

testthat::test_that(
  "util_build_cli_theme() keeps the built-in heading formats",
  {
    testthat::local_reproducible_output(crayon = FALSE)

    list_builtin <-
      cli::builtin_theme()

    res <-
      util_build_cli_theme()

    purrr::walk(
      .x = base::c("h1", "h2", "h3"),
      .f = ~ testthat::expect_equal(
        purrr::chuck(res, .x, "margin-top"),
        purrr::chuck(list_builtin, .x, "margin-top")
      )
    )

    testthat::expect_equal(
      purrr::chuck(res, "h3", "fmt")("Detail"),
      purrr::chuck(list_builtin, "h3", "fmt")("Detail")
    )
  }
)
