# ================================================================ #
# 1. data_source: input validation                                 #
# ================================================================ #

testthat::test_that(
  "detect_peak_points() errors on missing data_source",
  {
    testthat::expect_error(
      detect_peak_points(
        data_source = ,
        sel_method = "trend_linear",
        sd_threshold = 2
      ),
      'argument "data_source" is missing, with no default'
    )
  }
)

testthat::test_that(
  "detect_peak_points() errors on invalid data_source type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123, NA, list()),
      .f = function(bad_input) {
        testthat::expect_error(
          detect_peak_points(
            data_source = bad_input,
            sel_method = "trend_linear",
            sd_threshold = 2
          ),
          "^`data_source` must be of class <data.frame>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() errors when data_source lacks required columns",
  {
    testthat::expect_error(
      detect_peak_points(
        data_source = data.frame(),
        sel_method = "trend_linear",
        sd_threshold = 2
      ),
      "^`data_source` must contain the column ROC[.]\nx ROC is missing[.]$"
    )
  }
)

# ================================================================ #
# 2. sel_method: input validation                                  #
# ================================================================ #

testthat::test_that(
  "detect_peak_points() errors on invalid sel_method type",
  {
    data_source <-
      make_roc_data()

    purrr::walk(
      .x = list(NULL, 123, 0, NA),
      .f = function(bad_method) {
        testthat::expect_error(
          detect_peak_points(
            data_source = data_source,
            sel_method = bad_method,
            sd_threshold = 2
          ),
          "^`sel_method` must be of class <character>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() errors on unknown sel_method value",
  {
    data_source <-
      make_roc_data()

    testthat::expect_error(
      detect_peak_points(
        data_source = data_source,
        sel_method = "my_method",
        sd_threshold = 2
      ),
      base::paste0(
        "^`sel_method` must be one of \"trend_linear\", ",
        "\"trend_non_linear\", \"threshold\", \"GAM_deriv\", or \"SNI\", ",
        "not \"my_method\"[.]$"
      )
    )
  }
)

testthat::test_that(
  "detect_peak_points() errors on multiple sel_method values",
  {
    data_source <-
      make_roc_data()

    testthat::expect_error(
      detect_peak_points(
        data_source = data_source,
        sel_method = c("SNI", "threshold"),
        sd_threshold = 2
      ),
      "'arg' must be of length 1"
    )
  }
)

# ================================================================ #
# 3. sd_threshold: input validation                                #
# ================================================================ #

testthat::test_that(
  "detect_peak_points() errors on invalid sd_threshold",
  {
    data_source <-
      make_roc_data()

    purrr::walk(
      .x = list(NULL, "2", NA, list()),
      .f = function(bad_val) {
        testthat::expect_error(
          detect_peak_points(
            data_source = data_source,
            sel_method = "trend_linear",
            sd_threshold = bad_val
          ),
          "^`sd_threshold` must be of class <numeric>, not <.+>[.]$"
        )
      }
    )

    purrr::walk(
      .x = base::list(0, -1, NA_real_),
      .f = function(bad_val) {
        testthat::expect_error(
          detect_peak_points(
            data_source = data_source,
            sel_method = "trend_linear",
            sd_threshold = bad_val
          ),
          "^`sd_threshold` must be above zero, not (0|-1|NA)[.]$"
        )
      }
    )

    testthat::expect_error(
      detect_peak_points(
        data_source = data_source,
        sel_method = "trend_linear",
        sd_threshold = base::c(1, 2)
      ),
      "^`sd_threshold` must be a single number above zero[.]$"
    )
  }
)

# ================================================================ #
# 4. Valid inputs: all sel_methods return correct structure        #
# ================================================================ #

testthat::test_that(
  "detect_peak_points() returns data.frame with Peak column for all methods",
  {
    data_source <-
      make_roc_data()

    vec_methods <-
      c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      )

    purrr::walk(
      .x = vec_methods,
      .f = function(sel_method) {
        result <-
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            sd_threshold = 2
          )

        testthat::expect_s3_class(result, "data.frame")
        testthat::expect_true("Peak" %in% base::names(result))
        testthat::expect_equal(
          base::nrow(data_source),
          base::nrow(result)
        )
      }
    )
  }
)

# The output of estimate_roc() has the Monte Carlo error columns, which
#    check_rand() needs; detect_peak_points() must not drop them
testthat::test_that(
  "detect_peak_points() keeps all input columns and adds Peak",
  {
    data_source <-
      make_roc_data()

    vec_methods <-
      c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      )

    purrr::walk(
      .x = vec_methods,
      .f = function(sel_method) {
        result <-
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            sd_threshold = 2
          )

        testthat::expect_named(
          result,
          c(base::names(data_source), "Peak")
        )

        testthat::expect_equal(
          dplyr::select(result, -"Peak"),
          data_source
        )

        testthat::expect_type(purrr::chuck(result, "Peak"), "logical")
      }
    )
  }
)

# ================================================================ #
# 5. RoC values of zero                                            #
# ================================================================ #

# Zeros occur between Working Units with identical composition; the
#    trend methods fit a Gamma model, which needs RoC above zero
testthat::test_that(
  "detect_peak_points() handles RoC values of zero with all methods",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    testthat::expect_gt(
      base::sum(dplyr::pull(data_source, "ROC") == 0),
      0
    )

    purrr::walk(
      .x = c("trend_linear", "trend_non_linear", "GAM_deriv", "SNI"),
      .f = function(sel_method) {
        vec_warnings <-
          testthat::capture_warnings(
            result <-
              detect_peak_points(
                data_source = data_source,
                sel_method = sel_method,
                sd_threshold = 2
              )
          )

        testthat::expect_length(vec_warnings, 1)

        testthat::expect_match(
          vec_warnings,
          "ROC contains [0-9]+ values? of zero"
        )

        testthat::expect_equal(
          dplyr::select(result, -"Peak"),
          data_source
        )

        testthat::expect_type(purrr::chuck(result, "Peak"), "logical")

        testthat::expect_false(
          base::anyNA(purrr::chuck(result, "Peak"))
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() threshold does not warn about RoC values of zero",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    testthat::expect_no_warning(
      detect_peak_points(
        data_source = data_source,
        sel_method = "threshold"
      )
    )
  }
)

# Only the trend is fitted to the replaced values; the residuals that
#    define peaks are those of the original RoC values
testthat::test_that(
  "detect_peak_points() compares the trend with the original RoC",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    vec_roc <-
      dplyr::pull(data_source, "ROC")

    list_trend_methods <-
      list(
        trend_linear = "linear",
        trend_non_linear = "non_linear"
      )

    purrr::iwalk(
      .x = list_trend_methods,
      .f = function(sel_trend, sel_method) {
        vec_residuals <-
          vec_roc -
          make_trend(
            data_source = data_source,
            sel_method = sel_trend,
            silent = TRUE
          )

        result <-
          base::suppressWarnings(
            detect_peak_points(
              data_source = data_source,
              sel_method = sel_method,
              sd_threshold = 2
            )
          )

        testthat::expect_identical(
          purrr::chuck(result, "Peak"),
          vec_residuals > (2 * stats::sd(vec_residuals))
        )
      }
    )
  }
)

# Peaks of GAM_deriv come from the derivative of the GAM alone, so they
#    must equal those of the same data with the zeros replaced by hand
testthat::test_that(
  "detect_peak_points() fits the GAM_deriv model to the replaced RoC",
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
        ROC = base::replace(
          x = vec_roc,
          list = vec_roc == 0,
          values = value_replacement
        )
      )

    result <-
      base::suppressWarnings(
        detect_peak_points(
          data_source = data_source,
          sel_method = "GAM_deriv"
        )
      )

    result_replaced <-
      detect_peak_points(
        data_source = data_replaced,
        sel_method = "GAM_deriv"
      )

    testthat::expect_identical(
      purrr::chuck(result, "Peak"),
      purrr::chuck(result_replaced, "Peak")
    )
  }
)

# ================================================================ #
# 6. silent                                                        #
# ================================================================ #

testthat::test_that(
  "detect_peak_points() errors on invalid silent",
  {
    data_source <-
      make_roc_data()

    purrr::walk(
      .x = list(NA, "yes", 1, c(TRUE, FALSE)),
      .f = function(bad_input) {
        testthat::expect_error(
          detect_peak_points(
            data_source = data_source,
            sel_method = "trend_linear",
            silent = bad_input
          ),
          "^`silent` must be (a single )?`TRUE` or `FALSE`(, not .+)?[.]$"
        )
      }
    )

    testthat::expect_error(
      detect_peak_points(
        data_source = data_source,
        sel_method = "trend_linear",
        silent = NA
      ),
      "^`silent` must be `TRUE` or `FALSE`, not NA[.]$"
    )

    testthat::expect_error(
      detect_peak_points(
        data_source = data_source,
        sel_method = "trend_linear",
        silent = "no"
      ),
      "^`silent` must be `TRUE` or `FALSE`, not \"no\"[.]$"
    )
  }
)

testthat::test_that(
  "detect_peak_points() with silent = TRUE does not warn about zeros",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    purrr::walk(
      .x = c("trend_linear", "trend_non_linear", "GAM_deriv", "SNI"),
      .f = function(sel_method) {
        testthat::expect_no_warning(
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          )
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() gives the same peaks for both values of silent",
  {
    data_source <-
      build_roc_with_zeros_fixture()

    purrr::walk(
      .x = c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      ),
      .f = function(sel_method) {
        result_loud <-
          base::suppressWarnings(
            detect_peak_points(
              data_source = data_source,
              sel_method = sel_method,
              silent = FALSE
            )
          )

        result_silent <-
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          )

        testthat::expect_identical(result_silent, result_loud)
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() with silent = TRUE still errors",
  {
    data_source <-
      make_roc_data()

    testthat::expect_error(
      detect_peak_points(
        data_source = data_source,
        sel_method = "trend_linear",
        sd_threshold = -1,
        silent = TRUE
      ),
      "^`sd_threshold` must be above zero, not -1[.]$"
    )

    data_zero <-
      dplyr::mutate(data_source, ROC = 0)

    testthat::expect_error(
      detect_peak_points(
        data_source = data_zero,
        sel_method = "trend_linear",
        silent = TRUE
      ),
      base::paste0(
        "^`data_source` must contain at least one value of ROC above zero[.]\n",
        "i Without such a value, a trend cannot be fitted[.]$"
      )
    )
  }
)

# ================================================================ #
# 7. RoC values of NA                                              #
# ================================================================ #

# Rows with RoC of NA are skipped: all methods detect peaks from the
#    remaining rows and return Peak = NA for the skipped rows
testthat::test_that(
  "detect_peak_points() skips RoC values of NA with all methods",
  {
    data_source <-
      build_roc_with_na_fixture()

    index_na <-
      base::which(
        base::is.na(
          dplyr::pull(data_source, "ROC")
        )
      )

    purrr::walk(
      .x = base::c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      ),
      .f = function(sel_method) {
        vec_warnings <-
          testthat::capture_warnings(
            result <-
              detect_peak_points(
                data_source = data_source,
                sel_method = sel_method
              )
          )

        testthat::expect_length(vec_warnings, 1)

        testthat::expect_match(
          vec_warnings,
          "ROC contains 1 value of `NA`"
        )

        testthat::expect_equal(
          dplyr::select(result, -"Peak"),
          data_source
        )

        vec_peak <-
          dplyr::pull(result, "Peak")

        testthat::expect_type(vec_peak, "logical")

        testthat::expect_identical(
          base::which(base::is.na(vec_peak)),
          index_na
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() finds peaks from the rows without NA",
  {
    data_source <-
      build_roc_with_na_fixture()

    data_without_na <-
      dplyr::slice(data_source, -10L)

    purrr::walk(
      .x = base::c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      ),
      .f = function(sel_method) {
        result_with_na <-
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          )

        result_without_na <-
          detect_peak_points(
            data_source = data_without_na,
            sel_method = sel_method,
            silent = TRUE
          )

        testthat::expect_identical(
          dplyr::slice(result_with_na, -10L),
          result_without_na
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() skips NA in the first and the last row",
  {
    data_roc <-
      make_roc_data()

    n_rows <-
      base::nrow(data_roc)

    data_source <-
      dplyr::mutate(
        data_roc,
        ROC = base::replace(
          x = ROC,
          list = base::c(1L, n_rows),
          values = NA_real_
        )
      )

    purrr::walk(
      .x = base::c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      ),
      .f = function(sel_method) {
        result <-
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          )

        testthat::expect_identical(
          base::which(
            base::is.na(
              dplyr::pull(result, "Peak")
            )
          ),
          base::c(1L, n_rows)
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() with silent = TRUE does not warn about NA",
  {
    data_source <-
      build_roc_with_na_fixture()

    purrr::walk(
      .x = base::c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      ),
      .f = function(sel_method) {
        testthat::expect_no_warning(
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          )
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() warns once each about NA and zeros",
  {
    data_source <-
      dplyr::mutate(
        build_roc_with_zeros_fixture(),
        ROC = base::replace(
          x = ROC,
          list = 10L,
          values = NA_real_
        )
      )

    testthat::expect_gt(
      base::sum(dplyr::pull(data_source, "ROC") == 0, na.rm = TRUE),
      0
    )

    purrr::walk(
      .x = base::c("trend_linear", "trend_non_linear", "GAM_deriv", "SNI"),
      .f = function(sel_method) {
        vec_warnings <-
          testthat::capture_warnings(
            detect_peak_points(
              data_source = data_source,
              sel_method = sel_method
            )
          )

        testthat::expect_length(vec_warnings, 2)

        testthat::expect_match(
          vec_warnings,
          "ROC contains 1 value of `NA`",
          all = FALSE
        )

        testthat::expect_match(
          vec_warnings,
          "ROC contains [0-9]+ values? of zero",
          all = FALSE
        )
      }
    )
  }
)

testthat::test_that(
  "detect_peak_points() errors when all RoC values are NA",
  {
    data_source <-
      dplyr::mutate(
        make_roc_data(),
        ROC = NA_real_
      )

    purrr::walk(
      .x = base::c(
        "threshold",
        "trend_linear",
        "trend_non_linear",
        "GAM_deriv",
        "SNI"
      ),
      .f = function(sel_method) {
        testthat::expect_error(
          detect_peak_points(
            data_source = data_source,
            sel_method = sel_method,
            silent = TRUE
          ),
          base::paste0(
          "^`data_source` must contain at least one value of ROC that is ",
          "not `NA`[.]$"
        )
        )
      }
    )
  }
)

# ================================================================ #
# 8. Threshold criterion                                           #
# ================================================================ #

# The median of ROC is 3. In rows 2 and 3, ROC_dw lies below the median
#    and ROC_up above it, so only a criterion on ROC_dw leaves them out.
#    In row 5, ROC_dw equals the median.
testthat::test_that(
  "detect_peak_points() threshold compares ROC_dw with the median",
  {
    data_source <-
      tibble::tibble(
        Working_Unit = base::paste0("WU_", 1:5),
        Age = base::c(100, 200, 300, 400, 500),
        ROC = base::c(1, 2, 3, 4, 5),
        ROC_up = base::c(1.5, 4, 5, 4.5, 6),
        ROC_dw = base::c(0.5, 1, 2, 3.5, 3)
      )

    result <-
      detect_peak_points(
        data_source = data_source,
        sel_method = "threshold"
      )

    testthat::expect_identical(
      dplyr::pull(result, "Peak"),
      base::c(FALSE, FALSE, FALSE, TRUE, FALSE)
    )
  }
)
