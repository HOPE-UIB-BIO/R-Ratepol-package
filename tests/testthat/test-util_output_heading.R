# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_output_heading() errors when msg is not a single text",
  {
    purrr::walk(
      .x = base::list(NULL, 1, base::c("a", "b")),
      .f = ~ testthat::expect_error(
        util_output_heading(msg = .x),
        "^`msg` must be a single character value[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_output_heading() errors on an unknown size",
  {
    testthat::expect_error(
      util_output_heading(
        msg = "Text",
        size = "h4"
      ),
      "should be one of"
    )
  }
)

testthat::test_that(
  "util_output_heading() errors when env is not an environment",
  {
    testthat::expect_error(
      util_output_heading(
        msg = "Text",
        env = "global"
      ),
      "^`env` must be an environment[.]$"
    )
  }
)

# ================================================================ #
# 2. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_output_heading() prints the text in a rule for each size",
  {
    purrr::walk(
      .x = base::c("h1", "h2", "h3"),
      .f = ~ {
        vec_messages <-
          testthat::capture_messages(
            util_output_heading(
              msg = "Estimation",
              size = .x
            )
          )

        testthat::expect_match(
          base::paste(
            vec_messages,
            collapse = ""
          ),
          "-- Estimation"
        )
      }
    )
  }
)

testthat::test_that(
  "util_output_heading() draws h1 as a rule across the console width",
  {
    vec_lines <-
      testthat::capture_messages(
        util_output_heading(
          msg = "Estimation",
          size = "h1"
        )
      ) %>%
      base::paste(collapse = "") %>%
      base::strsplit(split = "\n") %>%
      purrr::chuck(1)

    vec_rule <-
      vec_lines[
        base::grepl(
          pattern = "Estimation",
          x = vec_lines
        )
      ]

    testthat::expect_equal(
      base::nchar(vec_rule),
      cli::console_width()
    )
  }
)

testthat::test_that(
  "util_output_heading() evaluates markup in the calling environment",
  {
    time_start <- "2026-01-01 10:00:00"

    testthat::expect_message(
      util_output_heading(msg = "RRatepol started {time_start}"),
      "RRatepol started 2026-01-01 10:00:00"
    )
  }
)

testthat::test_that(
  "util_output_heading() returns NULL invisibly",
  {
    testthat::expect_invisible(
      base::suppressMessages(
        util_output_heading(msg = "Text")
      )
    )

    res <-
      base::suppressMessages(
        util_output_heading(msg = "Text")
      )

    testthat::expect_null(res)
  }
)

testthat::test_that(
  "util_output_heading() uses the package cli theme",
  {
    testthat::local_reproducible_output(crayon = TRUE)

    text_output <-
      base::paste(
        testthat::capture_messages(
          util_output_heading(msg = "Estimation")
        ),
        collapse = ""
      )

    # The rule is red (31), not the cyan (36) of the default cli theme
    testthat::expect_match(text_output, "\033[31m", fixed = TRUE)

    testthat::expect_no_match(text_output, "\033[36m", fixed = TRUE)
  }
)

testthat::test_that(
  "util_output_heading() leaves the cli theme of the caller unchanged",
  {
    testthat::local_reproducible_output(crayon = TRUE)

    text_output <-
      base::paste(
        testthat::capture_messages({
          base::suppressMessages(
            util_output_heading(msg = "Estimation")
          )
          cli::cli_h1("Later")
        }),
        collapse = ""
      )

    testthat::expect_match(text_output, "\033[36m", fixed = TRUE)
  }
)
