# Seven working units from 100 runs: a, b, c, and g are assessed and need
#    400, 25, 900, and 400 runs at tolerance 0.10 (for example a:
#    100 * (0.2 / 0.1)^2 = 400). g has values from only 60 of the 100
#    runs, so its error belongs to 60 values, but the runs needed count
#    runs: 100 * (0.2 / 0.1)^2 = 400, not 60 * 4 = 240. d has values from
#    fewer than half of the runs, e lacks an error, and f has an interval
#    width of 0.
data_mc_error_test <-
  tibble::tibble(
    Working_Unit = c("a", "b", "c", "d", "e", "f", "g"),
    ROC_up = c(1, 2.5, 1, 1, 1, 0.2, 1),
    ROC_dw = c(0, 0.5, 0, 0, 0, 0.2, 0),
    n_runs = c(100L, 100L, 100L, 40L, 100L, 100L, 60L),
    ROC_mc_error = c(0.05, 0.1, 0.1, 0.1, 0.1, 0, 0.1),
    ROC_up_mc_error = c(0.2, 0.1, 0.3, 0.5, 0.1, 0, 0.2),
    ROC_dw_mc_error = c(0.1, 0.1, 0.1, 0.1, NA, 0, 0.1)
  )

# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_recommend_rand() errors on invalid data_source",
  {
    testthat::expect_error(
      util_recommend_rand(data_source = "a"),
      "'data_source' must be one of the following: 'data.frame'",
      fixed = TRUE
    )

    testthat::expect_error(
      util_recommend_rand(
        data_source = dplyr::select(data_mc_error_test, -"n_runs")
      ),
      "'data_source' must contains following columns",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "util_recommend_rand() errors on invalid tolerance",
  {
    testthat::expect_error(
      util_recommend_rand(
        data_source = data_mc_error_test,
        tolerance = "a"
      ),
      "'tolerance' must be one of the following: 'numeric'",
      fixed = TRUE
    )

    purrr::walk(
      .x = list(0, -0.1, NA_real_, c(0.1, 0.2)),
      .f = ~ testthat::expect_error(
        util_recommend_rand(
          data_source = data_mc_error_test,
          tolerance = .x
        ),
        "'tolerance' must be a single number above 0",
        fixed = TRUE
      )
    )
  }
)

# ================================================================ #
# 2. Output structure                                              #
# ================================================================ #

testthat::test_that(
  "util_recommend_rand() returns the recommendation and a table",
  {
    res <-
      util_recommend_rand(data_source = data_mc_error_test)

    testthat::expect_type(res, "list")

    testthat::expect_named(res, c("rand_recommended", "data_mc_error"))

    testthat::expect_type(purrr::chuck(res, "rand_recommended"), "integer")

    testthat::expect_s3_class(
      purrr::chuck(res, "data_mc_error"),
      "tbl_df"
    )

    testthat::expect_named(
      purrr::chuck(res, "data_mc_error"),
      c(
        "Working_Unit",
        "n_runs",
        "mc_error_relative",
        "runs_needed",
        "is_assessed"
      )
    )

    testthat::expect_equal(
      base::nrow(purrr::chuck(res, "data_mc_error")),
      7L
    )
  }
)

# ================================================================ #
# 3. Correctness                                                   #
# ================================================================ #

testthat::test_that(
  "util_recommend_rand() computes the runs needed per working unit",
  {
    data_res <-
      util_recommend_rand(data_source = data_mc_error_test) %>%
      purrr::chuck("data_mc_error")

    testthat::expect_equal(
      dplyr::pull(data_res, "mc_error_relative"),
      c(0.2, 0.05, 0.3, 0.5, NA, NA, 0.2),
      tolerance = 1e-8
    )

    testthat::expect_equal(
      dplyr::pull(data_res, "runs_needed"),
      c(400, 25, 900, 2500, NA, NA, 400),
      tolerance = 1e-8
    )

    testthat::expect_identical(
      dplyr::pull(data_res, "is_assessed"),
      c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE)
    )
  }
)

# The 90th percentile of 25, 400, 400, and 900 (stats::quantile()
#    default) is 400 + 0.7 * (900 - 400) = 750, rounded up to 800. With
#    tolerance 0.2, the runs needed are four times fewer: 187.5 -> 200.
testthat::test_that(
  "util_recommend_rand() recommends the 90th percentile of runs needed",
  {
    testthat::expect_identical(
      util_recommend_rand(data_source = data_mc_error_test) %>%
        purrr::chuck("rand_recommended"),
      800L
    )

    testthat::expect_identical(
      util_recommend_rand(
        data_source = data_mc_error_test,
        tolerance = 0.2
      ) %>%
        purrr::chuck("rand_recommended"),
      200L
    )
  }
)

testthat::test_that(
  "util_recommend_rand() rounds up to the next 100, at least 100",
  {
    # Assessed working units b and c need 4 and 144 runs at tolerance 0.25;
    #    the 90th percentile is 4 + 0.9 * 140 = 130, rounded up to 200
    data_mc_error_low <-
      dplyr::filter(data_mc_error_test, Working_Unit %in% c("b", "c"))

    testthat::expect_identical(
      util_recommend_rand(
        data_source = data_mc_error_low,
        tolerance = 0.25
      ) %>%
        purrr::chuck("rand_recommended"),
      200L
    )

    testthat::expect_identical(
      util_recommend_rand(
        data_source = dplyr::filter(
          data_mc_error_test,
          Working_Unit == "b"
        )
      ) %>%
        purrr::chuck("rand_recommended"),
      100L
    )
  }
)

testthat::test_that(
  "util_recommend_rand() gives NA without assessed working units",
  {
    purrr::walk(
      .x = list(
        dplyr::filter(
          data_mc_error_test,
          Working_Unit %in% c("e", "f")
        ),
        data_mc_error_test[0, ]
      ),
      .f = ~ testthat::expect_identical(
        util_recommend_rand(data_source = .x) %>%
          purrr::chuck("rand_recommended"),
        NA_integer_
      )
    )
  }
)
