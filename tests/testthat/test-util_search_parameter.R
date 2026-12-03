# Windows are computed by hand. Ages are evenly spaced, so the age range
#    binds only where a test says so. Each test starts from the window of
#    smooth_n_points = 5 samples around a focal sample (A = i - 2,
#    B = i + 2), as smooth_community_data() does.
build_search_fixture <- function(n_samples, age_step) {
  res <-
    list(
      dat_age = base::data.frame(
        age = base::seq(
          from = 0,
          by = age_step,
          length.out = n_samples
        )
      ),
      dat_community = base::data.frame(
        taxon_a = base::seq_len(n_samples)
      )
    )

  return(res)
}

# ================================================================ #
# 1. Window growth                                                 #
# ================================================================ #

# 20 samples, 10 years apart, focal sample 10: the window grows by one
#    sample on each side per step, from 8-12 to 6-14 (9 samples)
testthat::test_that(
  "util_search_parameter() widens the window on both sides",
  {
    data_fixture <-
      build_search_fixture(n_samples = 20, age_step = 10)

    res <-
      util_search_parameter(
        A = 8,
        B = 12,
        smooth_age_range = 500,
        smooth_n_max = 9,
        smooth_n_points = 5,
        dat_age = purrr::chuck(data_fixture, "dat_age"),
        dat_community = purrr::chuck(data_fixture, "dat_community")
      )

    testthat::expect_equal(res, base::c(6, 14))
  }
)

# 20 samples, 100 years apart: samples 8-12 span 400 years, and adding
#    sample 7 or 13 makes the span 500 years, which is not below
#    smooth_age_range = 500
testthat::test_that(
  "util_search_parameter() keeps the window within smooth_age_range",
  {
    data_fixture <-
      build_search_fixture(n_samples = 20, age_step = 100)

    res <-
      util_search_parameter(
        A = 8,
        B = 12,
        smooth_age_range = 500,
        smooth_n_max = 9,
        smooth_n_points = 5,
        dat_age = purrr::chuck(data_fixture, "dat_age"),
        dat_community = purrr::chuck(data_fixture, "dat_community")
      )

    testthat::expect_equal(res, base::c(8, 12))
  }
)

# ================================================================ #
# 2. Window at the end of the sequence                             #
# ================================================================ #

# 10 samples, focal sample 7, window 5-9: the first step adds samples 4
#    and 10, the next two add samples 3 and 2, and the fourth would make
#    10 samples. Expected window 2-10 (9 samples), which includes the
#    last sample.
testthat::test_that(
  "util_search_parameter() can widen the window to the last sample",
  {
    data_fixture <-
      build_search_fixture(n_samples = 10, age_step = 10)

    res <-
      util_search_parameter(
        A = 5,
        B = 9,
        smooth_age_range = 500,
        smooth_n_max = 9,
        smooth_n_points = 5,
        dat_age = purrr::chuck(data_fixture, "dat_age"),
        dat_community = purrr::chuck(data_fixture, "dat_community")
      )

    testthat::expect_equal(res, base::c(2, 10))
  }
)

# ================================================================ #
# 3. Maximum window size                                           #
# ================================================================ #

# 20 samples, focal sample 10, smooth_n_max = 10: the first two steps
#    give 7-13 and 6-14 (9 samples); the third adds sample 5 (10 samples)
#    and must then stop. Expected window 5-14.
testthat::test_that(
  "util_search_parameter() keeps the window within an even smooth_n_max",
  {
    data_fixture <-
      build_search_fixture(n_samples = 20, age_step = 10)

    res <-
      util_search_parameter(
        A = 8,
        B = 12,
        smooth_age_range = 500,
        smooth_n_max = 10,
        smooth_n_points = 5,
        dat_age = purrr::chuck(data_fixture, "dat_age"),
        dat_community = purrr::chuck(data_fixture, "dat_community")
      )

    testthat::expect_equal(res, base::c(5, 14))
  }
)

testthat::test_that(
  "util_search_parameter() never exceeds smooth_n_max samples",
  {
    data_fixture <-
      build_search_fixture(n_samples = 30, age_step = 10)

    purrr::walk(
      .x = 5:12,
      .f = function(n_max) {
        res <-
          util_search_parameter(
            A = 13,
            B = 17,
            smooth_age_range = 500,
            smooth_n_max = n_max,
            smooth_n_points = 5,
            dat_age = purrr::chuck(data_fixture, "dat_age"),
            dat_community = purrr::chuck(data_fixture, "dat_community")
          )

        testthat::expect_lte(res[2] - res[1] + 1, n_max)
      }
    )
  }
)
