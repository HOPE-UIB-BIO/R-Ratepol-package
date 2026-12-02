#' @title Replace RoC values of zero before fitting a trend
#' @description
#' Replace RoC values of zero by half of the smallest RoC value above zero,
#' so that a trend with a Gamma distribution (Tweedie with power 2), which
#' is defined only for values above zero, can be fitted. RoC is zero
#' between two Working Units with identical composition, for example after
#' smoothing.
#' @param data_source
#' `data.frame` with a `numeric` column `ROC`, such as the output of
#' [estimate_roc()].
#' @param silent
#' `logical`. If `TRUE`, do not warn about replaced values
#' (default = `FALSE`).
#' @return
#' `data_source` with each value of zero in `ROC` replaced by half of the
#' smallest value of `ROC` above zero. All other values and columns are
#' unchanged. With `silent = FALSE`, a warning gives the number of
#' replaced values and the value that replaced them.
#' @details
#' Use the result only to fit the trend; compare peaks with the original
#' `ROC` values. The function stops with an error when `ROC` has no value
#' above zero, because no trend can then be fitted.
#' @seealso [make_trend()], [detect_peak_points()]
#' @keywords internal
util_replace_zero_roc <- function(
  data_source,
  silent = FALSE
) {
  util_check_class(data_source, "data.frame")

  util_check_col_names(data_source, "ROC")

  util_check_flag(silent)

  vec_roc <-
    dplyr::pull(data_source, "ROC")

  index_positive <-
    base::which(vec_roc > 0)

  util_check_condition(
    condition = base::length(index_positive) > 0,
    msg = c(
      paste(
        "{.arg data_source} must contain at least one value of {.field ROC}",
        "above zero."
      ),
      "i" = "Without such a value, a trend cannot be fitted."
    )
  )

  index_zero <-
    base::which(vec_roc == 0)

  if (
    base::length(index_zero) == 0
  ) {
    return(data_source)
  }

  # Half of the smallest value keeps the replaced values below all
  #    observed RoC without making them extreme on the log scale
  value_replacement <-
    base::min(vec_roc[index_positive]) / 2

  vec_roc_replaced <- vec_roc

  vec_roc_replaced[index_zero] <- value_replacement

  res <- data_source

  res[["ROC"]] <- vec_roc_replaced

  if (
    isFALSE(silent)
  ) {
    n_zero <-
      base::length(index_zero)

    value_replacement_rounded <-
      base::signif(
        x = value_replacement,
        digits = 3
      )

    # A red cross: the trend is fitted to values that differ from the input
    util_output_warning(
      msg = base::c(
        paste(
          "{.field ROC} contains {.val {n_zero}} value{?s} of zero, which a",
          "Gamma trend cannot fit."
        ),
        "i" = paste(
          "For the trend only, {cli::qty(n_zero)}{?it was/they were}",
          "replaced by {.val {value_replacement_rounded}}, half of the",
          "smallest value above zero."
        )
      ),
      type = "danger"
    )
  }

  return(res)
}
