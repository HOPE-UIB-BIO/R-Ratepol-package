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
      base::paste0(
        "^`data_example` must contain the columns Age and ROC[.]\n",
        "x ROC is missing[.]$"
      ),
      class = "rlang_error"
    )
  }
)

testthat::test_that(
  "util_check_col_names() lists every missing column",
  {
    data_example <-
      base::data.frame(Age = 100)

    testthat::expect_error(
      util_check_col_names(
        x = data_example,
        var_list = base::c("ROC", "Peak")
      ),
      "\nx ROC and Peak are missing[.]$"
    )
  }
)

testthat::test_that(
  "util_check_col_names() names the calling function in the error",
  {
    check_roc <- function(data_source) {
      util_check_col_names(
        x = data_source,
        var_list = "ROC"
      )
    }

    cnd_error <-
      rlang::catch_cnd(
        check_roc(data_source = base::data.frame(Age = 1))
      )

    testthat::expect_identical(
      base::deparse(purrr::chuck(cnd_error, "call"))[1],
      "check_roc(data_source = base::data.frame(Age = 1))"
    )
  }
)
