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
#' roc_pilot <-
#'   estimate_roc(
#'     data_source_community = example_data$pollen_data[[1]],
#'     data_source_age = example_data$sample_age[[1]],
#'     standardise = TRUE,
#'     rand = 100,
#'     seed = 900723,
#'     silent = TRUE
#'   )
#'
#' list_rand <-
#'   check_rand(roc_pilot)
#'
#' purrr::chuck(list_rand, "rand_recommended")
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

  util_check_class(
    x = silent,
    sel_class = "logical"
  )

  assertthat::assert_that(
    base::length(silent) == 1 && !base::is.na(silent),
    msg = "'silent' must be a single TRUE or FALSE"
  )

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
