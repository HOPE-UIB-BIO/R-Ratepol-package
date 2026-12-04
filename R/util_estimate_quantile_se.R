#' @title Estimate the standard error of a sample quantile
#' @description
#' Estimate the Monte Carlo standard error of a quantile of the RoC values
#' across randomisation runs as the exact bootstrap standard error of the
#' order statistic nearest to the quantile (Maritz and Jarrett, 1978). It
#' is computed without resampling, so it draws no random numbers.
#' [estimate_roc()] reports interpolated quantiles ([stats::quantile()],
#' type 7), so the estimate refers to the nearest order statistic rather
#' than to the reported value.
#' @param vec_values
#' `numeric` vector of values, one per randomisation run. `NA` values are
#' removed.
#' @param prob
#' `numeric`. Single probability of the quantile, between 0 and 1
#' (exclusive), for example `0.5` for the median.
#' @return
#' A single `numeric` value. `NA` when there are too few values for the
#' estimate: the order statistic `m = floor(prob * n + 0.5)` must lie
#' between 2 and `n - 1`, where `n` is the number of values, because the
#' bootstrap is unreliable for the smallest and largest value.
#' @details
#' The estimator weights the sorted values `x_(i)` with
#' `W_i = pbeta(i / n, m, n - m + 1) - pbeta((i - 1) / n, m, n - m + 1)`,
#' the probability that the `m`-th smallest value of a bootstrap resample
#' equals `x_(i)`, and returns `sqrt(C2 - C1^2)`, where
#' `Ck = sum(W_i * x_(i)^k)`.
#' @references
#' Maritz, J. S., Jarrett, R. G., 1978. A note on estimating the variance
#' of the sample median. Journal of the American Statistical Association
#' 73, 194-196. \doi{10.1080/01621459.1978.10480027}
#' @seealso [util_recommend_rand()], [check_rand()]
#' @keywords internal
util_estimate_quantile_se <- function(
  vec_values,
  prob
) {
  util_check_class(
    x = vec_values,
    sel_class = c("numeric", "integer")
  )

  util_check_class(
    x = prob,
    sel_class = "numeric"
  )

  util_check_condition(
    condition = base::length(prob) == 1,
    msg = c(
      "{.arg prob} must be a single number.",
      "x" = "It has length {.val {length(prob)}}."
    )
  )

  util_check_condition(
    condition = !base::is.na(prob) && prob > 0 && prob < 1,
    msg = "{.arg prob} must be above 0 and below 1, not {.val {prob}}."
  )

  vec_sorted <-
    base::sort(vec_values)

  n_values <-
    base::length(vec_sorted)

  index_quantile <-
    base::floor(prob * n_values + 0.5)

  # The bootstrap is unreliable for the smallest and largest value
  if (
    index_quantile < 2 || index_quantile > n_values - 1
  ) {
    return(NA_real_)
  }

  vec_index <-
    base::seq_len(n_values)

  # Probability that the m-th smallest value of a bootstrap resample is
  #   the i-th smallest value
  vec_weights <-
    stats::pbeta(
      q = vec_index / n_values,
      shape1 = index_quantile,
      shape2 = n_values - index_quantile + 1
    ) -
    stats::pbeta(
      q = (vec_index - 1) / n_values,
      shape1 = index_quantile,
      shape2 = n_values - index_quantile + 1
    )

  moment_first <-
    base::sum(vec_weights * vec_sorted)

  moment_second <-
    base::sum(vec_weights * vec_sorted^2)

  # Rounding can make the difference slightly negative for constant values
  res <-
    base::sqrt(base::max(moment_second - moment_first^2, 0))

  return(res)
}
