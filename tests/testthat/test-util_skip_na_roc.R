# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_skip_na_roc() errors on invalid data_source type",
  {
    purrr::walk(
      .x = base::list(NULL, "my_data", 123, base::list()),
      .f = function(bad_input) {
        testthat::expect_error(
          util_skip_na_roc(
            data_source = bad_input
          ),
          "^`data_source` must be of class <data.frame>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "util_skip_na_roc() errors when data_source lacks ROC",
  {
    testthat::expect_error(
      util_skip_na_roc(
        data_source = base::data.frame(Age = base::c(100, 200))
      ),
      "^`data_source` must contain the column ROC[.]\nx ROC is missing[.]$"
    )
  }
)

testthat::test_that(
  "util_skip_na_roc() errors when ROC has only NA",
  {
    testthat::expect_error(
      util_skip_na_roc(
        data_source = base::data.frame(
          ROC = base::c(NA_real_, NA_real_),
          Age = base::c(100, 200)
        )
      ),
      base::paste0(
        "^`data_source` must contain at least one value of ROC that is not ",
        "`NA`[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_skip_na_roc() errors on invalid silent",
  {
    purrr::walk(
      .x = base::list(NA, "yes", 1, base::c(TRUE, FALSE)),
      .f = function(bad_input) {
        testthat::expect_error(
          util_skip_na_roc(
            data_source = base::data.frame(ROC = base::c(0.2, 0.4)),
            silent = bad_input
          ),
          "^`silent` must be (a single )?`TRUE` or `FALSE`(, not .+)?[.]$"
        )
      }
    )
  }
)

# ================================================================ #
# 2. Skipping rows                                                 #
# ================================================================ #

testthat::test_that(
  "util_skip_na_roc() returns data without NA unchanged",
  {
    data_source <-
      base::data.frame(
        ROC = base::c(0.2, 0.4, 0.1),
        Age = base::c(100, 200, 300)
      )

    testthat::expect_no_warning(
      res <-
        util_skip_na_roc(
          data_source = data_source
        )
    )

    testthat::expect_identical(res, data_source)
  }
)

testthat::test_that(
  "util_skip_na_roc() removes rows with NA and keeps their order",
  {
    data_source <-
      base::data.frame(
        ROC = base::c(NA, 0.2, 0.4, NA, 0.1),
        Age = base::c(100, 200, 300, 400, 500)
      )

    res <-
      util_skip_na_roc(
        data_source = data_source,
        silent = TRUE
      )

    testthat::expect_equal(
      dplyr::pull(res, "ROC"),
      base::c(0.2, 0.4, 0.1)
    )

    testthat::expect_equal(
      dplyr::pull(res, "Age"),
      base::c(200, 300, 500)
    )
  }
)

testthat::test_that(
  "util_skip_na_roc() keeps the class and columns of data_source",
  {
    data_source <-
      build_roc_with_na_fixture()

    res <-
      util_skip_na_roc(
        data_source = data_source,
        silent = TRUE
      )

    testthat::expect_s3_class(res, "tbl_df")

    testthat::expect_named(res, base::names(data_source))

    testthat::expect_equal(
      base::nrow(res),
      base::nrow(data_source) - 1L
    )

    testthat::expect_equal(
      res,
      dplyr::slice(data_source, -10L)
    )
  }
)

# ================================================================ #
# 3. Messages                                                      #
# ================================================================ #

testthat::test_that(
  "util_skip_na_roc() warns with the number of skipped rows",
  {
    data_source <-
      base::data.frame(
        ROC = base::c(NA, 0.2, 0.4, NA),
        Age = base::c(100, 200, 300, 400)
      )

    testthat::expect_warning(
      util_skip_na_roc(
        data_source = data_source
      ),
      "ROC contains 2 values of `NA`"
    )
  }
)

testthat::test_that(
  "util_skip_na_roc() with silent = TRUE does not warn",
  {
    data_source <-
      base::data.frame(
        ROC = base::c(NA, 0.2, 0.4, NA),
        Age = base::c(100, 200, 300, 400)
      )

    testthat::expect_no_warning(
      util_skip_na_roc(
        data_source = data_source,
        silent = TRUE
      )
    )
  }
)
