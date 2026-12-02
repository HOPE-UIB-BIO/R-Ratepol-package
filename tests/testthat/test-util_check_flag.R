# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_flag() returns TRUE invisibly for TRUE and FALSE",
  {
    purrr::walk(
      .x = base::c(TRUE, FALSE),
      .f = ~ {
        testthat::expect_invisible(
          util_check_flag(x = .x)
        )

        testthat::expect_true(
          util_check_flag(x = .x)
        )
      }
    )
  }
)

# ================================================================ #
# 2. Errors                                                        #
# ================================================================ #

testthat::test_that(
  "util_check_flag() names the argument and shows a single value",
  {
    my_switch <- NA

    testthat::expect_error(
      util_check_flag(x = my_switch),
      "^`my_switch` must be `TRUE` or `FALSE`, not NA[.]$",
      class = "rlang_error"
    )

    my_switch_text <- "no"

    testthat::expect_error(
      util_check_flag(x = my_switch_text),
      "^`my_switch_text` must be `TRUE` or `FALSE`, not \"no\"[.]$"
    )

    my_switch_number <- 1

    testthat::expect_error(
      util_check_flag(x = my_switch_number),
      "^`my_switch_number` must be `TRUE` or `FALSE`, not 1[.]$"
    )
  }
)

testthat::test_that(
  "util_check_flag() shows no value for a value of length other than one",
  {
    my_switch <-
      base::c(TRUE, FALSE)

    testthat::expect_error(
      util_check_flag(x = my_switch),
      "^`my_switch` must be a single `TRUE` or `FALSE`[.]$"
    )

    my_switch_null <- NULL

    testthat::expect_error(
      util_check_flag(x = my_switch_null),
      "^`my_switch_null` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "util_check_flag() names the calling function in the error",
  {
    check_switch <- function(silent) {
      util_check_flag(x = silent)
    }

    cnd_error <-
      rlang::catch_cnd(
        check_switch(silent = "yes")
      )

    testthat::expect_identical(
      base::deparse(purrr::chuck(cnd_error, "call")),
      "check_switch(silent = \"yes\")"
    )
  }
)
