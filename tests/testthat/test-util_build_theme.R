# ================================================================ #
# 1. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_build_theme() returns a complete ggplot2 theme",
  {
    res <-
      util_build_theme()

    testthat::expect_s3_class(res, "theme")

    testthat::expect_true(
      base::isTRUE(
        base::attr(res, "complete")
      )
    )
  }
)

testthat::test_that(
  "util_build_theme() colours text, lines, and ticks from the palette",
  {
    res <-
      util_build_theme()

    sel_ink <-
      util_select_colour(colour_name = "ink")

    sel_grey_dark <-
      util_select_colour(colour_name = "grey_dark")

    testthat::expect_equal(
      purrr::chuck(res, "text", "colour"),
      base::unname(sel_ink)
    )

    testthat::expect_equal(
      purrr::chuck(res, "axis.line", "colour"),
      base::unname(sel_ink)
    )

    testthat::expect_equal(
      purrr::chuck(res, "axis.ticks", "colour"),
      base::unname(sel_ink)
    )

    testthat::expect_equal(
      purrr::chuck(res, "axis.text", "colour"),
      base::unname(sel_grey_dark)
    )
  }
)

testthat::test_that(
  "util_build_theme() keeps the classic layout and default font",
  {
    res <-
      util_build_theme()

    theme_reference <-
      ggplot2::theme_classic()

    testthat::expect_s3_class(
      purrr::chuck(res, "panel.grid"),
      "element_blank"
    )

    testthat::expect_s3_class(
      purrr::chuck(res, "panel.background"),
      "element_rect"
    )

    testthat::expect_equal(
      purrr::chuck(res, "text", "family"),
      purrr::chuck(theme_reference, "text", "family")
    )

    testthat::expect_equal(
      purrr::chuck(res, "text", "size"),
      purrr::chuck(theme_reference, "text", "size")
    )
  }
)

testthat::test_that(
  "util_build_theme() applies to a ggplot without error",
  {
    p <-
      ggplot2::ggplot(
        data = base::data.frame(
          x = 1:3,
          y = 1:3
        ),
        mapping = ggplot2::aes(
          x = x,
          y = y
        )
      ) +
      ggplot2::geom_point() +
      util_build_theme()

    testthat::expect_no_error(
      ggplot2::ggplot_build(p)
    )

    testthat::expect_equal(
      purrr::chuck(p, "theme", "text", "colour"),
      base::unname(
        util_select_colour(colour_name = "ink")
      )
    )
  }
)
