#' @title Recommend the number of randomisation runs
#' @description
#' From the Monte Carlo errors of `ROC`, `ROC_up`, and `ROC_dw` in each
#' working unit, estimate the number of randomisation runs (`rand`) that
#' brings the error below a tolerance in 90 % of the working units.
#' @param data_source
#' `data.frame` with one row per working unit and columns
#' `Working_Unit`, `ROC_up`, `ROC_dw`, `n_runs` (number of runs with a
#' value for the working unit), `ROC_mc_error`, `ROC_up_mc_error`, and
#' `ROC_dw_mc_error` (Monte Carlo standard errors). At least one working
#' unit must have values from all runs (see Details).
#' @param tolerance
#' `numeric`. Single value above 0. Largest accepted Monte Carlo error,
#' as a proportion of the width of the 95 % interval
#' (`ROC_up - ROC_dw`) of each working unit. Default `0.10`.
#' @return
#' A `list` with three elements:
#' \itemize{
#' \item `rand_recommended` - single `numeric` whole number: the 90th
#' percentile of `runs_needed` across the assessed working units, rounded
#' up to the next 100 and at least 100. `NA` when no working unit is
#' assessed.
#' \item `runs_needed_p90` - single `numeric`: the same 90th percentile
#' before rounding. When it exceeds the number of runs used, the error is
#' above `tolerance` in at least 10 % of the assessed working units.
#' \item `data_mc_error` - `tibble` with one row per working unit and
#' columns `Working_Unit`, `n_runs`, `mc_error_relative` (largest of the
#' three errors divided by the interval width), `runs_needed`, and
#' `is_assessed`. `mc_error_relative` and `runs_needed` are `NA` when an
#' error is missing or the interval width is 0.
#' }
#' @details
#' The error falls with the square root of the number of values. A
#' working unit has a value in a fixed share of the runs, so it needs
#' `n_runs_max * (mc_error_relative / tolerance)^2` runs, where
#' `n_runs_max` is the largest `n_runs` across working units, taken as the
#' number of runs used. If the rows passed in all come from working units
#' with values from only some of the runs, `n_runs_max` is too small and
#' so is the recommendation. A working unit is assessed when it has values
#' from at least half of the runs (`n_runs` at least half of
#' `n_runs_max`), all three errors are available, and its interval width
#' is above 0. Working units with values from fewer runs lie mostly at the
#' ends of the record; they are reported but do not drive the
#' recommendation. Working units with fewer than 60 values have no error
#' for `ROC_dw` (see [util_estimate_quantile_se()]) and are therefore not
#' assessed either.
#' @seealso [util_estimate_quantile_se()], [check_rand()]
#' @keywords internal
util_recommend_rand <- function(
  data_source,
  tolerance = 0.10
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
    x = tolerance,
    sel_class = c("numeric", "integer")
  )

  util_check_condition(
    condition = base::length(tolerance) == 1,
    msg = c(
      "{.arg tolerance} must be a single number.",
      "x" = "It has length {.val {length(tolerance)}}."
    )
  )

  util_check_condition(
    condition = !base::is.na(tolerance) && tolerance > 0,
    msg = "{.arg tolerance} must be above 0, not {.val {tolerance}}."
  )

  n_runs_max <-
    base::max(c(0, dplyr::pull(data_source, "n_runs")))

  data_mc_error <-
    data_source %>%
    dplyr::mutate(
      width = .data$ROC_up - .data$ROC_dw,
      mc_error_max = base::pmax(
        .data$ROC_mc_error,
        .data$ROC_up_mc_error,
        .data$ROC_dw_mc_error
      ),
      mc_error_relative = dplyr::if_else(
        .data$width > 0,
        .data$mc_error_max / .data$width,
        NA_real_
      ),
      runs_needed = n_runs_max * (.data$mc_error_relative / tolerance)^2,
      is_assessed = !base::is.na(.data$runs_needed) &
        .data$n_runs >= 0.5 * n_runs_max
    ) %>%
    dplyr::select(
      "Working_Unit",
      "n_runs",
      "mc_error_relative",
      "runs_needed",
      "is_assessed"
    ) %>%
    tibble::as_tibble()

  vec_runs_needed <-
    data_mc_error %>%
    dplyr::filter(.data$is_assessed) %>%
    dplyr::pull("runs_needed")

  if (
    base::length(vec_runs_needed) == 0
  ) {
    runs_needed_p90 <- NA_real_

    rand_recommended <- NA_real_
  } else {
    runs_needed_p90 <-
      base::unname(stats::quantile(vec_runs_needed, 0.9))

    # A double, not an integer: near-zero interval widths can give more
    #   runs than the integer range holds
    rand_recommended <-
      base::max(100, base::ceiling(runs_needed_p90 / 100) * 100)
  }

  res <-
    list(
      rand_recommended = rand_recommended,
      runs_needed_p90 = runs_needed_p90,
      data_mc_error = data_mc_error
    )

  return(res)
}
