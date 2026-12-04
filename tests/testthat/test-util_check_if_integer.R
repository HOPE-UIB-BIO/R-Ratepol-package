# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_if_integer() returns TRUE for whole numbers",
  {
    purrr::walk(
      .x = base::list(5, 5L, 0, -3),
      .f = ~ testthat::expect_true(
        util_check_if_integer(x = .x)
      )
    )
  }
)

# ================================================================ #
# 2. Invalid input                                                 #
# ================================================================ #

testthat::test_that(
  "util_check_if_integer() names the object of a fractional number",
  {
    n_points <- 2.5

    testthat::expect_error(
      util_check_if_integer(x = n_points),
      "^`n_points` must be a whole number, not 2[.]5[.]$",
      class = "rlang_error"
    )
  }
)

testthat::test_that(
  "util_check_if_integer() stops for NA and for several values",
  {
    n_points <- NA_real_

    testthat::expect_error(
      util_check_if_integer(x = n_points),
      "^`n_points` must be a whole number, not NA[.]$"
    )

    vec_points <-
      base::c(1, 2)

    testthat::expect_error(
      util_check_if_integer(x = vec_points),
      "^`vec_points` must be a single whole number[.]$"
    )
  }
)

testthat::test_that(
  "util_check_if_integer() names the calling function in the error",
  {
    check_whole <- function(value) {
      util_check_if_integer(x = value)
    }

    cnd_error <-
      rlang::catch_cnd(
        check_whole(value = 0.5)
      )

    testthat::expect_identical(
      base::deparse(purrr::chuck(cnd_error, "call")),
      "check_whole(value = 0.5)"
    )
  }
)
