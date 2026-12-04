# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_replace_zero_roc() errors on invalid data_source type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123, list()),
      .f = function(bad_input) {
        testthat::expect_error(
          util_replace_zero_roc(
            data_source = bad_input
          ),
          "^`data_source` must be of class <data.frame>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "util_replace_zero_roc() errors when data_source lacks ROC",
  {
    testthat::expect_error(
      util_replace_zero_roc(
        data_source = base::data.frame(Age = c(100, 200))
      ),
      "^`data_source` must contain the column ROC[.]\nx ROC is missing[.]$"
    )
  }
)

testthat::test_that(
  "util_replace_zero_roc() errors when ROC has no value above zero",
  {
    testthat::expect_error(
      util_replace_zero_roc(
        data_source = base::data.frame(ROC = c(0, 0), Age = c(100, 200))
      ),
      base::paste0(
        "^`data_source` must contain at least one value of ROC above zero[.]\n",
        "i Without such a value, a trend cannot be fitted[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_replace_zero_roc() errors on invalid silent",
  {
    purrr::walk(
      .x = list(NA, "yes", 1, c(TRUE, FALSE)),
      .f = function(bad_input) {
        testthat::expect_error(
          util_replace_zero_roc(
            data_source = base::data.frame(ROC = c(0.2, 0.4)),
            silent = bad_input
          ),
          "^`silent` must be (a single )?`TRUE` or `FALSE`(, not .+)?[.]$"
        )
      }
    )
  }
)

# ================================================================ #
# 2. Replacement of zeros                                          #
# ================================================================ #

testthat::test_that(
  "util_replace_zero_roc() returns data without zeros unchanged",
  {
    data_source <-
      base::data.frame(
        ROC = c(0.2, 0.4, 0.1),
        Age = c(100, 200, 300)
      )

    testthat::expect_no_warning(
      res <-
        util_replace_zero_roc(
          data_source = data_source
        )
    )

    testthat::expect_identical(res, data_source)
  }
)

testthat::test_that(
  "util_replace_zero_roc() replaces zeros by half the smallest RoC",
  {
    data_source <-
      base::data.frame(
        ROC = c(0, 0.2, 0.4, 0),
        Age = c(100, 200, 300, 400)
      )

    res <-
      util_replace_zero_roc(
        data_source = data_source,
        silent = TRUE
      )

    testthat::expect_equal(
      dplyr::pull(res, "ROC"),
      c(0.1, 0.2, 0.4, 0.1),
      tolerance = 1e-8
    )

    testthat::expect_identical(
      dplyr::pull(res, "Age"),
      dplyr::pull(data_source, "Age")
    )
  }
)

testthat::test_that(
  "util_replace_zero_roc() keeps the class and columns of data_source",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    res <-
      util_replace_zero_roc(
        data_source = data_source,
        silent = TRUE
      )

    testthat::expect_s3_class(res, "tbl_df")

    testthat::expect_named(res, base::names(data_source))

    testthat::expect_equal(
      dplyr::select(res, -"ROC"),
      dplyr::select(data_source, -"ROC")
    )
  }
)

# ================================================================ #
# 3. Messages                                                      #
# ================================================================ #

testthat::test_that(
  "util_replace_zero_roc() warns with the number of replaced values",
  {
    data_source <-
      base::data.frame(
        ROC = c(0, 0.2, 0.4, 0),
        Age = c(100, 200, 300, 400)
      )

    testthat::expect_warning(
      util_replace_zero_roc(
        data_source = data_source
      ),
      "^x ROC contains 2 values of zero.*0\\.1"
    )
  }
)

testthat::test_that(
  "util_replace_zero_roc() with silent = TRUE does not warn",
  {
    data_source <-
      base::data.frame(
        ROC = c(0, 0.2, 0.4, 0),
        Age = c(100, 200, 300, 400)
      )

    testthat::expect_no_warning(
      util_replace_zero_roc(
        data_source = data_source,
        silent = TRUE
      )
    )
  }
)
