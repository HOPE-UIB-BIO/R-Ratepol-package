# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_output_warning() errors when msg is not text",
  {
    purrr::walk(
      .x = base::list(NULL, 1, base::character(0)),
      .f = function(bad_input) {
        testthat::expect_error(
          util_output_warning(msg = bad_input),
          "'msg' must be a character vector with at least one value"
        )
      }
    )
  }
)

testthat::test_that(
  "util_output_warning() errors when env is not an environment",
  {
    testthat::expect_error(
      util_output_warning(msg = "Text", env = "global"),
      "'env' must be an environment"
    )
  }
)

# ================================================================ #
# 2. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_output_warning() signals a warning without the call",
  {
    cnd_warning <-
      testthat::capture_warning(
        util_output_warning(msg = "Something to check")
      )

    testthat::expect_s3_class(cnd_warning, "warning")

    testthat::expect_null(
      base::conditionCall(cnd_warning)
    )

    testthat::expect_match(
      base::conditionMessage(cnd_warning),
      "^Something to check$"
    )
  }
)

testthat::test_that(
  "util_output_warning() evaluates markup in the calling environment",
  {
    n_values <- 2

    testthat::expect_warning(
      util_output_warning(msg = "{n_values} value{?s} of zero"),
      "2 values of zero"
    )
  }
)

testthat::test_that(
  "util_output_warning() shows named elements as bullets",
  {
    cnd_warning <-
      testthat::capture_warning(
        util_output_warning(
          msg = base::c(
            "Main text",
            "i" = "Additional information"
          )
        )
      )

    testthat::expect_match(
      base::conditionMessage(cnd_warning),
      "^Main text\ni Additional information$"
    )
  }
)

testthat::test_that(
  "util_output_warning() returns NULL invisibly",
  {
    testthat::expect_invisible(
      base::suppressWarnings(
        util_output_warning(msg = "Text")
      )
    )

    res <-
      base::suppressWarnings(
        util_output_warning(msg = "Text")
      )

    testthat::expect_null(res)
  }
)
