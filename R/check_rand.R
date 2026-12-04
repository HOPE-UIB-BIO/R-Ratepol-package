#' @title Check whether the number of randomisation runs is sufficient
#' @description
#' Assess the Monte Carlo error of the RoC estimates from
#' [estimate_roc()] and recommend the number of randomisation runs
#' (`rand`) that keeps it below a tolerance. Run [estimate_roc()] with a
#' moderate `rand` (for example 100) first, check the result, and repeat
#' the estimation with the recommended `rand` if it is larger.
#' @param data_source
#' `data.frame`. Output of [estimate_roc()], with the columns
#' `Working_Unit`, `ROC_up`, `ROC_dw`, `n_runs`, `ROC_mc_error`,
#' `ROC_up_mc_error`, and `ROC_dw_mc_error`. Rows may be filtered, for
#' example by age, if at least one WU pair with values from all runs
#' remains (see Details). The output of [detect_peak_points()] can be used
#' too.
#' @param tolerance
#' `numeric`. Single value above 0. Largest accepted Monte Carlo error of
#' `ROC`, `ROC_up`, and `ROC_dw`, as a proportion of the width of the
#' 95 % interval (`ROC_up - ROC_dw`) of each Working Unit (WU) pair.
#' Default `0.10`, as used by the warning of [estimate_roc()].
#' @param silent
#' `logical`. If `TRUE`, suppress the summary printed to the console.
#' @return
#' A `list` with two elements:
#' \itemize{
#' \item `rand_recommended` - single `numeric` whole number. Number of
#' runs at which the Monte Carlo error is below `tolerance` in 90 % of the
#' assessed WU pairs, rounded up to the next 100 and at least 100. `NA`
#' when the error could not be estimated (too few runs or no
#' randomisation).
#' \item `data_mc_error` - `tibble` with one row per WU pair and columns
#' `Working_Unit`, `n_runs`, `mc_error_relative` (largest Monte Carlo
#' error of the three estimates divided by the interval width),
#' `runs_needed` (runs needed for this WU pair), and `is_assessed`.
#' }
#' @details
#' The Monte Carlo error falls with the square root of the number of
#' runs, so a WU pair needs `n_runs_max * (mc_error_relative /
#' tolerance)^2` runs, where `n_runs_max`, the largest `n_runs`, is taken
#' as the number of runs used. The summary prints this number ("With ...
#' runs"). If filtered rows keep only WU pairs with values from some of
#' the runs, it is smaller than the runs used and the recommendation is
#' too low.
#'
#' WU pairs with values from fewer than half of the runs (mostly at the
#' ends of the record, where a bin is filled only in some runs), with a
#' missing error, or with an interval width of 0 are not assessed. The
#' error of `ROC_dw` is missing for WU pairs with fewer than 60 values,
#' so with 100 runs, WU pairs with values from 50 to 59 runs are not
#' assessed either. The recommendation uses the 90th percentile across WU
#' pairs rather than the largest value, because the largest of many noisy
#' estimates overstates the runs needed.
#'
#' The errors are the exact bootstrap standard errors of the order
#' statistics nearest to the median and to the 2.5 % and 97.5 % quantiles
#' across runs (Maritz and Jarrett, 1978); `estimate_roc()` reports
#' interpolated quantiles, so the errors refer to the nearest order
#' statistic rather than to the reported value. Estimates from fewer than
#' 100 runs are unreliable, especially for `ROC_up` and `ROC_dw`.
#' @references
#' Maritz, J. S., Jarrett, R. G., 1978. A note on estimating the variance
#' of the sample median. Journal of the American Statistical Association
#' 73, 194-196. \doi{10.1080/01621459.1978.10480027}
#' @seealso [estimate_roc()]
#' @export
#' @examples
#' \donttest{
#' data("example_data", package = "RRatepol")
#'
#' data_pollen <-
#'   purrr::chuck(example_data, "pollen_data", 1)
#'
#' data_age <-
#'   purrr::chuck(example_data, "sample_age", 1)
#'
#' mat_age_uncertainty <-
#'   purrr::chuck(example_data, "age_uncertainty", 1)
#'
#' # 1. Pilot run with a moderate number of runs
#' data_roc_pilot <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     age_uncertainty = mat_age_uncertainty,
#'     smooth_method = "shep",
#'     dissimilarity_coefficient = "chisq",
#'     rand = 100,
#'     seed = 900723,
#'     silent = TRUE
#'   )
#'
#' # 2. Recommended number of runs for a Monte Carlo error of at most 10 %
#' #    of the width of the 95 % interval (the default `tolerance`)
#' list_rand <-
#'   check_rand(data_source = data_roc_pilot)
#'
#' n_rand_recommended <-
#'   purrr::chuck(list_rand, "rand_recommended")
#'
#' n_rand_recommended
#'
#' # The Monte Carlo error and the runs needed for each WU pair
#' purrr::chuck(list_rand, "data_mc_error")
#'
#' # A stricter tolerance of 5 % needs about four times as many runs
#' list_rand_strict <-
#'   check_rand(
#'     data_source = data_roc_pilot,
#'     tolerance = 0.05
#'   )
#'
#' # The output of detect_peak_points() can be checked too
#' list_rand_peaks <-
#'   data_roc_pilot %>%
#'   detect_peak_points(sel_method = "trend_non_linear") %>%
#'   check_rand()
#'
#' # 3. Final run with the recommended number of runs, on all available
#' #    cores. Not run here: on one core, it takes about a minute for this
#' #    sequence.
#' # data_roc_final <-
#' #   estimate_roc(
#' #     data_source_community = data_pollen,
#' #     data_source_age = data_age,
#' #     age_uncertainty = mat_age_uncertainty,
#' #     smooth_method = "shep",
#' #     dissimilarity_coefficient = "chisq",
#' #     rand = n_rand_recommended,
#' #     use_parallel = TRUE,
#' #     seed = 900723
#' #   )
#' }
check_rand <- function(
  data_source,
  tolerance = 0.10,
  silent = FALSE
) {
  util_check_class(
    x = data_source,
    sel_class = "data.frame"
  )

  util_check_col_names(
    x = data_source,
    var_list = c(
      "Working_Unit",
      "ROC_up",
      "ROC_dw",
      "n_runs",
      "ROC_mc_error",
      "ROC_up_mc_error",
      "ROC_dw_mc_error"
    )
  )

  util_check_flag(x = silent)

  # The unrounded 90th percentile is used only by the warning of
  #   estimate_roc()
  res <-
    util_recommend_rand(
      data_source = data_source,
      tolerance = tolerance
    )[c("rand_recommended", "data_mc_error")]

  if (
    isTRUE(silent)
  ) {
    return(res)
  }

  rand_recommended <-
    purrr::chuck(res, "rand_recommended")

  if (
    is.na(rand_recommended)
  ) {
    util_output_comment(
      msg = paste(
        "The Monte Carlo error could not be estimated:",
        "too few runs or no randomisation.",
        "Run {.fn estimate_roc} with at least 100 runs ({.arg rand})."
      )
    )

    return(res)
  }

  data_mc_error <-
    purrr::chuck(res, "data_mc_error")

  vec_is_assessed <-
    dplyr::pull(data_mc_error, "is_assessed")

  n_runs_used <-
    base::max(dplyr::pull(data_mc_error, "n_runs"))

  n_exceeding <-
    data_mc_error %>%
    dplyr::filter(
      .data$is_assessed,
      .data$mc_error_relative > tolerance
    ) %>%
    base::nrow()

  n_assessed <-
    base::sum(vec_is_assessed)

  n_units <-
    base::length(vec_is_assessed)

  tolerance_percent <-
    tolerance * 100

  # Written out in full: cli would show 1e+12 for a large recommendation
  rand_recommended_text <-
    base::format(
      x = rand_recommended,
      scientific = FALSE
    )

  util_output_comment(
    msg = paste(
      "Monte Carlo error assessed in {.val {n_assessed}} of",
      "{.val {n_units}} Working Unit{?s}. With {.val {n_runs_used}} run{?s},",
      "it exceeds {.val {tolerance_percent}} % of the 95 % interval width in",
      "{.val {n_exceeding}} of them. Recommended number of randomisation runs",
      "({.arg rand}): {.strong {rand_recommended_text}}."
    )
  )

  if (
    n_runs_used < 100
  ) {
    util_output_comment(
      msg = paste(
        "The estimate is based on fewer than 100 runs and is unreliable;",
        "use at least 100 runs ({.arg rand})."
      )
    )
  }

  return(res)
}
