# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_if_integer() returns TRUE for whole numbers",
  {
    purrr::walk(
      .x = base::list(5, 5L, 0, -3),
      .f = function(n_value) {
        testthat::expect_true(
          util_check_if_integer(n_value)
        )
      }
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
      util_check_if_integer(n_points),
      "'n_points' must be an integer"
    )
  }
)
