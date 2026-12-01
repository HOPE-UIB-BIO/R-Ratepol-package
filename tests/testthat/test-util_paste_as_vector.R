# ================================================================ #
# 1. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_paste_as_vector() quotes and separates values",
  {
    testthat::expect_identical(
      util_paste_as_vector(
        var_list = base::c("levels", "bins", "MW")
      ),
      "'levels', 'bins', 'MW'"
    )
  }
)

testthat::test_that(
  "util_paste_as_vector() uses the given quoting character",
  {
    testthat::expect_identical(
      util_paste_as_vector(
        var_list = base::c(1, 2),
        sep = ""
      ),
      "1, 2"
    )
  }
)

testthat::test_that(
  "util_paste_as_vector() returns a single value for a single input",
  {
    testthat::expect_identical(
      util_paste_as_vector(var_list = "ROC"),
      "'ROC'"
    )
  }
)
