# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "make_trend() errors on invalid data_source type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123, list()),
      .f = function(bad_input) {
        testthat::expect_error(
          make_trend(
            data_source = bad_input
          ),
          "^`data_source` must be of class <data.frame>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "make_trend() errors on invalid silent",
  {
    data_source <-
      make_roc_data()

    purrr::walk(
      .x = list(NA, "yes", 1, c(TRUE, FALSE)),
      .f = function(bad_input) {
        testthat::expect_error(
          make_trend(
            data_source = data_source,
            sel_method = "linear",
            silent = bad_input
          ),
          "^`silent` must be (a single )?`TRUE` or `FALSE`(, not .+)?[.]$"
        )
      }
    )
  }
)

# The fitted values must match the rows of data_source, so rows with RoC
#    of NA are removed by the callers before the fit
testthat::test_that(
  "make_trend() errors when ROC contains NA",
  {
    data_source <-
      build_roc_with_na_fixture()

    purrr::walk(
      .x = base::c("linear", "non_linear"),
      .f = function(sel_method) {
        testthat::expect_error(
          make_trend(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          ),
          base::paste0(
            "^`data_source` must not contain `NA` in ROC[.]\n",
            "x ROC has 1 value of `NA`[.]\n",
            "i Remove those rows first[.]$"
          )
        )
      }
    )
  }
)

# ================================================================ #
# 2. Valid output: both trend methods                              #
# ================================================================ #

testthat::test_that(
  "make_trend() returns numeric vector for both methods",
  {
    data_source <-
      make_roc_data()

    purrr::walk(
      .x = c("linear", "non_linear"),
      .f = function(method) {
        result <-
          make_trend(
            data_source = data_source,
            sel_method = method
          )

        testthat::expect_type(result, "double")
        testthat::expect_equal(
          base::length(result),
          base::nrow(data_source)
        )
      }
    )
  }
)

testthat::test_that(
  "make_trend() errors when sel_method has length > 1",
  {
    data_source <-
      make_roc_data()

    testthat::expect_error(
      make_trend(
        data_source = data_source,
        sel_method = c("linear", "non_linear")
      ),
      base::paste0(
        "^`sel_method` must be a single value[.]\n",
        "x It has length 2[.]$"
      )
    )
  }
)

testthat::test_that(
  "make_trend() returns numeric (not array) for non_linear",
  {
    data_source <-
      make_roc_data()

    result <-
      make_trend(
        data_source = data_source,
        sel_method = "non_linear"
      )

    testthat::expect_type(result, "double")
    testthat::expect_false(
      base::inherits(result, "array")
    )
  }
)

# ================================================================ #
# 3. RoC values of zero                                          #
# ================================================================ #

testthat::test_that(
  "make_trend() fits both trends when ROC contains zeros",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    testthat::expect_gt(
      base::sum(dplyr::pull(data_source, "ROC") == 0),
      0
    )

    purrr::walk(
      .x = c("linear", "non_linear"),
      .f = function(method) {
        testthat::expect_warning(
          result <-
            make_trend(
              data_source = data_source,
              sel_method = method
            ),
          "ROC contains [0-9]+ values? of zero"
        )

        testthat::expect_equal(
          base::length(result),
          base::nrow(data_source)
        )

        testthat::expect_true(base::all(base::is.finite(result)))

        testthat::expect_true(base::all(result > 0))
      }
    )
  }
)

# The trend of data with zeros is the trend of the same data with each
#    zero replaced by half of the smallest RoC above zero
testthat::test_that(
  "make_trend() fits zeros as half of the smallest RoC above zero",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    vec_roc <-
      dplyr::pull(data_source, "ROC")

    value_replacement <-
      base::min(vec_roc[vec_roc > 0]) / 2

    data_replaced <-
      dplyr::mutate(
        data_source,
        ROC = base::ifelse(vec_roc == 0, value_replacement, vec_roc)
      )

    purrr::walk(
      .x = c("linear", "non_linear"),
      .f = function(method) {
        testthat::expect_equal(
          make_trend(
            data_source = data_source,
            sel_method = method,
            silent = TRUE
          ),
          make_trend(
            data_source = data_replaced,
            sel_method = method
          ),
          tolerance = 1e-8
        )
      }
    )
  }
)

testthat::test_that(
  "make_trend() with silent = TRUE does not warn about zeros",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    purrr::walk(
      .x = c("linear", "non_linear"),
      .f = function(method) {
        testthat::expect_no_warning(
          make_trend(
            data_source = data_source,
            sel_method = method,
            silent = TRUE
          )
        )
      }
    )
  }
)
