# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_vector_values() returns TRUE for an allowed value",
  {
    sel_method <- "bins"

    testthat::expect_true(
      util_check_vector_values(
        sel_method,
        base::c("levels", "bins", "MW")
      )
    )
  }
)

# ================================================================ #
# 2. Invalid input                                                 #
# ================================================================ #

testthat::test_that(
  "util_check_vector_values() names the object and the allowed values",
  {
    sel_method <- "binning"

    testthat::expect_error(
      util_check_vector_values(
        sel_method,
        base::c("levels", "bins", "MW")
      ),
      base::paste0(
        "'sel_method' must contains one of the following values: ",
        "'levels', 'bins', 'MW'"
      )
    )
  }
)
