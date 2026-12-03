#' @title Widen the window of Grimm's smoothing
#' @description
#' Widen the smoothing window of one sample for `smooth_method = "grim"`
#' in [smooth_community_data()]. In each step, the window is widened by
#' one sample at the lower end and then by one sample at the upper end,
#' each only while the window stays within the sequence, spans less than
#' `smooth_age_range` years, and has at most `smooth_n_max` samples.
#' @param A
#' `numeric`. Index of the first sample of the starting window.
#' @param B
#' `numeric`. Index of the last sample of the starting window.
#' @param smooth_age_range
#' `numeric`. The age span of the window (difference between the ages of
#' its first and last sample) must stay below this value.
#' @param smooth_n_max
#' `numeric`. Maximum number of samples in the window.
#' @param smooth_n_points
#' `numeric`. Number of samples of the starting window; the window is
#' widened in `smooth_n_max - smooth_n_points` steps.
#' @details
#' The arguments are not checked here: the only caller,
#' [smooth_community_data()], checks them before it calls this helper for
#' each sample.
#' @param dat_age
#' `data.frame` with a column `age`, one row per sample.
#' @param dat_community
#' `data.frame` with one row per sample; only its number of rows is used.
#' @return
#' A `numeric` vector of length 2 with the indices of the first and the
#' last sample of the window.
#' @seealso [smooth_community_data()]
#' @keywords internal
util_search_parameter <- function(
  A,
  B,
  smooth_age_range,
  smooth_n_max,
  smooth_n_points,
  dat_age,
  dat_community
) {
  n_samples <-
    nrow(dat_community)

  vec_age <-
    dplyr::pull(dat_age, "age")

  for (k in 1:(smooth_n_max - smooth_n_points)) {
    # Widen the lower end by one sample
    A_test <- A - 1
    if (
      A_test > 0 && B - A_test + 1 <= smooth_n_max
    ) {
      if (
        abs(vec_age[A_test] - vec_age[B]) < smooth_age_range
      ) {
        A <- A_test
      }
    }

    # Widen the upper end by one sample, checking the size of the window
    #    after the lower end has (or has not) been widened
    B_test <- B + 1
    if (
      B_test <= n_samples && B_test - A + 1 <= smooth_n_max
    ) {
      if (
        abs(vec_age[A] - vec_age[B_test]) < smooth_age_range
      ) {
        B <- B_test
      }
    }
  }

  res <-
    c(A, B)

  return(res)
}
