# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "reduce_data_simple() errors on invalid data_source_reduce type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123),
      .f = function(bad_input) {
        testthat::expect_error(
          reduce_data_simple(
            data_source_reduce = bad_input
          ),
          base::paste0(
            "^`data_source_reduce` must be of class <data.frame>, not ",
            "<[A-Za-z.]+>[.]$"
          )
        )
      }
    )
  }
)

# ================================================================ #
# 2. Valid output                                                  #
# ================================================================ #

testthat::test_that(
  "reduce_data_simple() returns data.frame with community columns",
  {
    data_run <-
      make_run_data()

    data_subset <-
      subset_samples(
        data_source_subset = purrr::chuck(data_run, "data"),
        data_source_bins = purrr::chuck(data_run, "bins"),
        bin_selection = "first"
      )

    result <-
      reduce_data_simple(
        data_source_reduce = data_subset
      )

    testthat::expect_s3_class(result, "data.frame")
    testthat::expect_true(base::nrow(result) > 0)
  }
)

testthat::test_that(
  "reduce_data_simple() errors on empty data.frame",
  {
    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data.frame()
      ),
      "^`data_source_reduce` must have at least one row[.]$"
    )
  }
)

testthat::test_that(
  "reduce_data_simple() errors when check_taxa is not logical",
  {
    data_run <-
      make_run_data()

    data_subset <-
      subset_samples(
        data_source_subset = purrr::chuck(data_run, "data"),
        data_source_bins = purrr::chuck(data_run, "bins"),
        bin_selection = "first"
      )

    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data_subset,
        check_taxa = 1
      ),
      "^`check_taxa` must be `TRUE` or `FALSE`, not 1[.]$"
    )
  }
)

testthat::test_that(
  "reduce_data_simple() errors when check_taxa is not a single value",
  {
    data_run <-
      make_run_data()

    data_subset <-
      subset_samples(
        data_source_subset = purrr::chuck(data_run, "data"),
        data_source_bins = purrr::chuck(data_run, "bins"),
        bin_selection = "first"
      )

    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data_subset,
        check_taxa = base::c(TRUE, FALSE)
      ),
      "^`check_taxa` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "reduce_data_simple() errors when check_levels is not logical",
  {
    data_run <-
      make_run_data()

    data_subset <-
      subset_samples(
        data_source_subset = purrr::chuck(data_run, "data"),
        data_source_bins = purrr::chuck(data_run, "bins"),
        bin_selection = "first"
      )

    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data_subset,
        check_levels = 1
      ),
      "^`check_levels` must be `TRUE` or `FALSE`, not 1[.]$"
    )
  }
)

testthat::test_that(
  "reduce_data_simple() errors when check_levels is not a single value",
  {
    data_run <-
      make_run_data()

    data_subset <-
      subset_samples(
        data_source_subset = purrr::chuck(data_run, "data"),
        data_source_bins = purrr::chuck(data_run, "bins"),
        bin_selection = "first"
      )

    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data_subset,
        check_levels = base::c(TRUE, FALSE)
      ),
      "^`check_levels` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "reduce_data_simple() rejects NA in check_taxa and check_levels",
  {
    data_run <-
      make_run_data()

    data_subset <-
      subset_samples(
        data_source_subset = purrr::chuck(data_run, "data"),
        data_source_bins = purrr::chuck(data_run, "bins"),
        bin_selection = "first"
      )

    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data_subset,
        check_taxa = NA
      ),
      "^`check_taxa` must be `TRUE` or `FALSE`, not NA[.]$"
    )

    testthat::expect_error(
      reduce_data_simple(
        data_source_reduce = data_subset,
        check_levels = NA
      ),
      "^`check_levels` must be `TRUE` or `FALSE`, not NA[.]$"
    )
  }
)
