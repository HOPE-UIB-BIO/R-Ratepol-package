# Six working units: a, b, and c are assessed and need 400, 25, and 900
#    runs at tolerance 0.10; d has values from fewer than half of the
#    runs, e lacks an error, and f has an interval width of 0. The 90th
#    percentile of the runs needed is 800.
data_mc_error_test <-
  tibble::tibble(
    Working_Unit = c("a", "b", "c", "d", "e", "f"),
    Age = c(100, 200, 300, 400, 500, 600),
    ROC = c(0.5, 1.5, 0.5, 0.5, 0.5, 0.2),
    ROC_up = c(1, 2.5, 1, 1, 1, 0.2),
    ROC_dw = c(0, 0.5, 0, 0, 0, 0.2),
    n_runs = c(100L, 100L, 100L, 40L, 100L, 100L),
    ROC_mc_error = c(0.05, 0.1, 0.1, 0.1, 0.1, 0),
    ROC_up_mc_error = c(0.2, 0.1, 0.3, 0.5, 0.1, 0),
    ROC_dw_mc_error = c(0.1, 0.1, 0.1, 0.1, NA, 0)
  )

# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "check_rand() errors on invalid data_source",
  {
    testthat::expect_error(
      check_rand(data_source = "a"),
      "^`data_source` must be of class <data.frame>, not <character>[.]$"
    )

    # Output of estimate_roc() before the Monte Carlo error columns
    testthat::expect_error(
      check_rand(
        data_source = dplyr::select(
          data_mc_error_test,
          "Working_Unit",
          "Age",
          "ROC",
          "ROC_up",
          "ROC_dw"
        )
      ),
      base::paste0(
        "^`data_source` must contain the columns .*ROC_dw_mc_error[.]",
        "\nx .*ROC_mc_error.* are[[:space:]]+missing[.]$"
      )
    )
  }
)

testthat::test_that(
  "check_rand() errors on invalid tolerance and silent",
  {
    purrr::walk2(
      .x = base::list(0, -0.1, NA_real_),
      .y = base::c("0", "-0.1", "NA"),
      .f = ~ testthat::expect_error(
        check_rand(
          data_source = data_mc_error_test,
          tolerance = .x
        ),
        base::paste0("^`tolerance` must be above 0, not ", .y, "[.]$")
      )
    )

    testthat::expect_error(
      check_rand(
        data_source = data_mc_error_test,
        tolerance = base::c(0.1, 0.2)
      ),
      "^`tolerance` must be a single number[.]\nx It has length 2[.]$"
    )

    testthat::expect_error(
      check_rand(
        data_source = data_mc_error_test,
        tolerance = "a"
      ),
      "^`tolerance` must be of class <numeric> or <integer>, not <character>"
    )

    purrr::walk2(
      .x = base::list("yes", NA, 1),
      .y = base::c("\"yes\"", "NA", "1"),
      .f = ~ testthat::expect_error(
        check_rand(
          data_source = data_mc_error_test,
          silent = .x
        ),
        base::paste0("^`silent` must be `TRUE` or `FALSE`, not ", .y, "[.]$")
      )
    )

    testthat::expect_error(
      check_rand(
        data_source = data_mc_error_test,
        silent = base::c(TRUE, FALSE)
      ),
      "^`silent` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

# ================================================================ #
# 2. Output                                                        #
# ================================================================ #

testthat::test_that(
  "check_rand() returns the recommendation and the table",
  {
    res <-
      check_rand(
        data_source = data_mc_error_test,
        silent = TRUE
      )

    testthat::expect_named(res, c("rand_recommended", "data_mc_error"))

    testthat::expect_identical(
      purrr::chuck(res, "rand_recommended"),
      800
    )

    # The unrounded 90th percentile is internal and not returned
    testthat::expect_identical(
      res,
      util_recommend_rand(
        data_source = data_mc_error_test,
        tolerance = 0.10
      )[c("rand_recommended", "data_mc_error")]
    )
  }
)

testthat::test_that(
  "check_rand() passes the tolerance on",
  {
    testthat::expect_identical(
      check_rand(
        data_source = data_mc_error_test,
        tolerance = 0.2,
        silent = TRUE
      ) %>%
        purrr::chuck("rand_recommended"),
      200
    )

    testthat::expect_identical(
      check_rand(
        data_source = data_mc_error_test,
        tolerance = 1L,
        silent = TRUE
      ) %>%
        purrr::chuck("rand_recommended"),
      100
    )
  }
)

# ================================================================ #
# 3. Messages                                                      #
# ================================================================ #

testthat::test_that(
  "check_rand() prints a summary unless silent",
  {
    # 3 of 6 assessed; at 100 runs, a and c exceed the tolerance
    text_messages <-
      testthat::capture_messages(
        check_rand(data_source = data_mc_error_test)
      ) %>%
      squish_condition_text()

    testthat::expect_match(
      text_messages,
      "assessed in 3 of 6 Working Units",
      fixed = TRUE
    )

    testthat::expect_match(
      text_messages,
      "exceeds 10 % of the 95 % interval width in 2 of them",
      fixed = TRUE
    )

    testthat::expect_match(
      text_messages,
      "Recommended number of randomisation runs (`rand`): 800",
      fixed = TRUE
    )

    testthat::expect_silent(
      check_rand(
        data_source = data_mc_error_test,
        silent = TRUE
      )
    )
  }
)

# An error far above the interval width gives 100 * (12500 / 0.25 /
#    0.5)^2 = 1e12 runs (all values exact in floating point); the summary
#    prints the number in full, not as 1e+12
testthat::test_that(
  "check_rand() prints large recommendations in full",
  {
    data_huge_error <-
      tibble::tibble(
        Working_Unit = "a",
        ROC_up = 1.5,
        ROC_dw = 1.25,
        n_runs = 100L,
        ROC_mc_error = 12500,
        ROC_up_mc_error = 12500,
        ROC_dw_mc_error = 12500
      )

    testthat::expect_match(
      testthat::capture_messages(
        check_rand(
          data_source = data_huge_error,
          tolerance = 0.5
        )
      ) %>%
        squish_condition_text(),
      "Recommended number of randomisation runs (`rand`): 1000000000000.",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "check_rand() says when the error cannot be estimated",
  {
    testthat::expect_message(
      check_rand(
        data_source = dplyr::filter(
          data_mc_error_test,
          Working_Unit %in% c("e", "f")
        )
      ),
      "could not be estimated",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "check_rand() warns about estimates from fewer than 100 runs",
  {
    data_few_runs <-
      dplyr::mutate(data_mc_error_test, n_runs = n_runs %/% 2L)

    testthat::expect_message(
      check_rand(data_source = data_few_runs),
      "fewer than 100 runs",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "check_rand() prints the summary and the case without an estimate",
  {
    testthat::expect_snapshot(
      base::invisible(
        check_rand(data_source = data_mc_error_test)
      )
    )

    testthat::expect_snapshot(
      base::invisible(
        check_rand(
          data_source = dplyr::filter(
            data_mc_error_test,
            Working_Unit %in% base::c("e", "f")
          )
        )
      )
    )
  }
)

# ================================================================ #
# 4. Output of estimate_roc()                                      #
# ================================================================ #

testthat::test_that(
  "check_rand() works on the output of estimate_roc()",
  {
    base::set.seed(900723)

    data_roc <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        working_units = "levels",
        standardise = TRUE,
        rand = 100,
        silent = TRUE
      )

    res <-
      check_rand(
        data_source = data_roc,
        silent = TRUE
      )

    rand_recommended <-
      purrr::chuck(res, "rand_recommended")

    # With 100 runs the error can be estimated, so the recommendation is
    #    a whole number of at least 100, not NA
    testthat::expect_type(rand_recommended, "double")

    testthat::expect_false(base::is.na(rand_recommended))

    testthat::expect_gte(rand_recommended, 100)

    testthat::expect_equal(
      base::nrow(purrr::chuck(res, "data_mc_error")),
      base::nrow(data_roc)
    )

    # detect_peak_points() keeps the columns, so its output gives the same
    #    recommendation
    testthat::expect_identical(
      check_rand(
        data_source = detect_peak_points(
          data_source = data_roc,
          sel_method = "threshold"
        ),
        silent = TRUE
      ),
      res
    )
  }
)

# Nine of ten working units have values from 60 of 100 runs and an error
#    of 12.5 % of the interval width. Each needs 100 * 1.25^2 = 156.25
#    runs, so the summary must not say that 100 runs suffice.
testthat::test_that(
  "check_rand() recommends more runs when the error is too large",
  {
    data_partial_runs <-
      tibble::tibble(
        Working_Unit = base::as.character(1:10),
        ROC_up = 1,
        ROC_dw = 0,
        n_runs = c(100L, base::rep(60L, 9)),
        ROC_mc_error = 0.05,
        ROC_up_mc_error = c(0.05, base::rep(0.125, 9)),
        ROC_dw_mc_error = 0.05
      )

    testthat::expect_match(
      testthat::capture_messages(
        check_rand(data_source = data_partial_runs)
      ) %>%
        squish_condition_text(),
      "in 9 of them. Recommended number of randomisation runs (`rand`): 200",
      fixed = TRUE
    )
  }
)
