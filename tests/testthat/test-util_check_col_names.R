# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_col_names() returns TRUE when all columns are present",
  {
    data_example <-
      base::data.frame(
        Age = 100,
        ROC = 0.1,
        Peak = TRUE
      )

    testthat::expect_true(
      util_check_col_names(
        x = data_example,
        var_list = base::c("Age", "ROC")
      )
    )
  }
)

# ================================================================ #
# 2. Invalid input                                                 #
# ================================================================ #

testthat::test_that(
  "util_check_col_names() names the object and the required columns",
  {
    data_example <-
      base::data.frame(Age = 100)

    testthat::expect_error(
      util_check_col_names(
        x = data_example,
        var_list = base::c("Age", "ROC")
      ),
      "'data_example' must contains following columns: 'Age', 'ROC'"
    )
  }
)
