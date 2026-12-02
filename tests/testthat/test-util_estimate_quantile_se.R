# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_estimate_quantile_se() errors on invalid vec_values",
  {
    purrr::walk2(
      .x = list(NULL, "a", base::list(1, 2)),
      .y = base::c("NULL", "character", "list"),
      .f = ~ testthat::expect_error(
        util_estimate_quantile_se(
          vec_values = .x,
          prob = 0.5
        ),
        base::paste0(
          "^`vec_values` must be of class <numeric> or <integer>, ",
          "not <", .y, ">[.]$"
        )
      )
    )
  }
)

testthat::test_that(
  "util_estimate_quantile_se() errors on invalid prob",
  {
    testthat::expect_error(
      util_estimate_quantile_se(
        vec_values = 1:10,
        prob = "a"
      ),
      "^`prob` must be of class <numeric>, not <character>[.]$"
    )

    purrr::walk2(
      .x = base::list(0, 1, -0.5, 1.5, NA_real_),
      .y = base::c("0", "1", "-0.5", "1.5", "NA"),
      .f = ~ testthat::expect_error(
        util_estimate_quantile_se(
          vec_values = 1:10,
          prob = .x
        ),
        base::paste0(
          "^`prob` must be above 0 and below 1, not ", .y, "[.]$"
        )
      )
    )

    testthat::expect_error(
      util_estimate_quantile_se(
        vec_values = 1:10,
        prob = base::c(0.2, 0.5)
      ),
      "^`prob` must be a single number[.]\nx It has length 2[.]$"
    )
  }
)

# ================================================================ #
# 2. Output structure                                              #
# ================================================================ #

testthat::test_that(
  "util_estimate_quantile_se() returns a single number",
  {
    res <-
      util_estimate_quantile_se(
        vec_values = stats::qnorm(stats::ppoints(100)),
        prob = 0.5
      )

    testthat::expect_type(res, "double")

    testthat::expect_length(res, 1)
  }
)

# ================================================================ #
# 3. Correctness                                                   #
# ================================================================ #

# For n = 5 and prob = 0.5, m = 3 and the weights come from the
#    Beta(3, 3) distribution function 10 * x^3 - 15 * x^4 + 6 * x^5 at
#    0, 0.2, ..., 1: 0.05792, 0.25952, 0.36512, 0.25952, 0.05792. These
#    are the probabilities that the median of a bootstrap resample equals
#    each value. For the values 1 to 5, C1 = 3 and C2 = 9.9824, so the
#    standard error is sqrt(9.9824 - 3^2).
testthat::test_that(
  "util_estimate_quantile_se() matches a hand-computed value",
  {
    res <-
      util_estimate_quantile_se(
        vec_values = c(3, 1, 5, 2, 4),
        prob = 0.5
      )

    testthat::expect_equal(res, base::sqrt(0.9824), tolerance = 1e-8)
  }
)

testthat::test_that(
  "util_estimate_quantile_se() removes NA values",
  {
    testthat::expect_equal(
      util_estimate_quantile_se(
        vec_values = c(3, NA, 1, 5, 2, 4),
        prob = 0.5
      ),
      util_estimate_quantile_se(
        vec_values = c(3, 1, 5, 2, 4),
        prob = 0.5
      ),
      tolerance = 1e-8
    )
  }
)

testthat::test_that(
  "util_estimate_quantile_se() gives NA for too few values",
  {
    # n = 2, prob = 0.5: m = 1, the smallest value
    testthat::expect_true(
      base::is.na(
        util_estimate_quantile_se(vec_values = c(1, 2), prob = 0.5)
      )
    )

    # n = 10, prob = 0.975: m = 10, the largest value
    testthat::expect_true(
      base::is.na(
        util_estimate_quantile_se(vec_values = 1:10, prob = 0.975)
      )
    )

    testthat::expect_true(
      base::is.na(
        util_estimate_quantile_se(vec_values = NA_real_, prob = 0.5)
      )
    )
  }
)

testthat::test_that(
  "util_estimate_quantile_se() gives zero for constant values",
  {
    testthat::expect_equal(
      util_estimate_quantile_se(
        vec_values = base::rep(0.3, 100),
        prob = 0.975
      ),
      0,
      tolerance = 1e-8
    )
  }
)

# For a normal sample of size n, the standard error of the p quantile is
#    approximately sqrt(p * (1 - p) / n) / dnorm(qnorm(p)). Evenly spaced
#    normal quantiles stand in for a sample.
testthat::test_that(
  "util_estimate_quantile_se() agrees with the normal approximation",
  {
    n_values <- 1000

    vec_values <-
      stats::qnorm(stats::ppoints(n_values))

    purrr::walk(
      .x = c(0.025, 0.5, 0.975),
      .f = ~ testthat::expect_equal(
        util_estimate_quantile_se(
          vec_values = vec_values,
          prob = .x
        ),
        base::sqrt(.x * (1 - .x) / n_values) /
          stats::dnorm(stats::qnorm(.x)),
        tolerance = 0.05
      )
    )
  }
)

testthat::test_that(
  "util_estimate_quantile_se() halves with four times more values",
  {
    vec_se <-
      purrr::map_dbl(
        .x = c(400, 1600),
        .f = ~ util_estimate_quantile_se(
          vec_values = stats::qnorm(stats::ppoints(.x)),
          prob = 0.975
        )
      )

    testthat::expect_equal(
      purrr::chuck(vec_se, 1) / purrr::chuck(vec_se, 2),
      2,
      tolerance = 0.05
    )
  }
)
