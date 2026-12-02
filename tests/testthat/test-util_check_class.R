# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_class() returns TRUE when the class is allowed",
  {
    my_value <- 1

    testthat::expect_true(
      util_check_class(
        x = my_value,
        sel_class = base::c("NULL", "numeric")
      )
    )
  }
)

testthat::test_that(
  "util_check_class() accepts any of several classes of the object",
  {
    data_example <-
      tibble::tibble(ROC = 0.1)

    testthat::expect_true(
      util_check_class(
        x = data_example,
        sel_class = "data.frame"
      )
    )
  }
)

# ================================================================ #
# 2. Invalid input                                                 #
# ================================================================ #

testthat::test_that(
  "util_check_class() names the object and the allowed classes",
  {
    my_value <- "a"

    testthat::expect_error(
      util_check_class(
        x = my_value,
        sel_class = base::c("NULL", "numeric")
      ),
      "'my_value' must be one of the following: 'NULL', 'numeric'"
    )
  }
)
