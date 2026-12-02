#' @title Skip RoC values of NA before detecting peaks
#' @description
#' Keep only the rows of `data_source` whose RoC is not `NA`, so that
#' peaks can be detected and trends fitted from the remaining rows.
#' @param data_source
#' `data.frame` with a `numeric` column `ROC`, such as the output of
#' [estimate_roc()].
#' @param silent
#' `logical`. If `TRUE`, do not warn about skipped rows
#' (default = `FALSE`).
#' @return
#' `data_source` without the rows whose `ROC` is `NA`, with all columns and
#' the order of the remaining rows unchanged. Without `NA` in `ROC`,
#' `data_source` is returned unchanged. With `silent = FALSE`, a warning
#' gives the number of skipped rows.
#' @details
#' The function stops with an error when `ROC` has no value other than
#' `NA`, because no peak can then be detected.
#' @seealso [detect_peak_points()], [plot_roc()]
#' @keywords internal
util_skip_na_roc <- function(
  data_source,
  silent = FALSE
) {
  util_check_class(data_source, "data.frame")

  util_check_col_names(data_source, "ROC")

  assertthat::assert_that(
    isTRUE(silent) || isFALSE(silent),
    msg = "'silent' must be a single TRUE or FALSE"
  )

  vec_is_roc_na <-
    base::is.na(
      dplyr::pull(data_source, "ROC")
    )

  assertthat::assert_that(
    base::any(!vec_is_roc_na),
    msg = "'ROC' must contain at least one value that is not NA"
  )

  if (
    isFALSE(base::any(vec_is_roc_na))
  ) {
    return(data_source)
  }

  res <-
    dplyr::filter(
      data_source,
      !base::is.na(.data[["ROC"]])
    )

  if (
    isFALSE(silent)
  ) {
    n_roc_na <-
      base::sum(vec_is_roc_na)

    util_output_warning(
      msg = base::c(
        "{.field ROC} contains {.val {n_roc_na}} value{?s} of {.code NA}.",
        "i" = paste(
          "{cli::qty(n_roc_na)}{?This row was/These rows were} skipped for",
          "detecting peaks and fitting trends."
        )
      )
    )
  }

  return(res)
}
