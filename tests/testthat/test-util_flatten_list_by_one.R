# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_flatten_list_by_one() errors when data_source is not a list",
  {
    testthat::expect_error(
      util_flatten_list_by_one(
        data_source = base::c(a = 1, b = 2)
      ),
      "^`data_source` must be a list, not <numeric>[.]$"
    )
  }
)

# ================================================================ #
# 2. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_flatten_list_by_one() joins parent and child names with -",
  {
    list_nested <-
      base::list(
        a = base::list(x = 1, y = 2),
        b = base::list(z = 3)
      )

    testthat::expect_identical(
      util_flatten_list_by_one(data_source = list_nested),
      base::list(`a-x` = 1, `a-y` = 2, `b-z` = 3)
    )
  }
)

testthat::test_that(
  "util_flatten_list_by_one() returns an empty list for an empty list",
  {
    testthat::expect_identical(
      util_flatten_list_by_one(data_source = base::list()),
      base::list()
    )
  }
)
