#' @title Plot the Rate-of-Change sequence
#' @description
#' Plot RoC scores through time with an upper uncertainty envelope and,
#' optionally, a superimposed trend curve and peak-point markers.
#' @param data_source
#' `tibble`. Output of [estimate_roc()] or [detect_peak_points()].
#' @param age_threshold
#' `numeric`. Optional. Upper (oldest) age cut-off; samples older than
#' this value are excluded from the plot.
#' @param roc_threshold
#' `numeric`. Optional. Upper RoC cut-off; values above this are clipped.
#' @param peaks
#' `logical`. If `TRUE` and a `Peak` column is present in `data_source`,
#' peak points are highlighted on the plot (default = `FALSE`).
#' @param trend
#' `character` or `NULL`. When `peaks = TRUE`, optionally overlay the
#' trend curve used during peak detection. One of `"threshold"`,
#' `"trend_linear"`, or `"trend_non_linear"`. `NULL` (default) shows no
#' trend line.
#' @param silent
#' `logical`. If `TRUE`, suppress all console output (default = `FALSE`).
#' @return
#' A `ggplot2` object.
#' @details
#' If `ROC` contains `NA` in the plotted rows, those not older than
#' `age_threshold`, the function warns unless `silent = TRUE`. The trend
#' lines and the median line of `trend = "threshold"` are computed from
#' the rows whose RoC is not `NA`, as in [detect_peak_points()]. The trend
#' lines of `"trend_linear"` and `"trend_non_linear"` are fitted to all
#' rows, also those older than `age_threshold`. If `NA` occurs only in
#' those older rows, the function warns about them when it draws such a
#' trend line, unless `silent = TRUE`.
#' @seealso [estimate_roc()], [detect_peak_points()]
#' @export
#' @examples
#' \dontrun{
#' data("example_data", package = "RRatepol")
#'
#' sequence_01 <-
#'   estimate_roc(
#'     data_source_community = example_data$pollen_data[[1]],
#'     data_source_age = example_data$sample_age[[1]],
#'     smooth_method = "shep",
#'     working_units = "MW",
#'     rand = 1e3,
#'     use_parallel = TRUE,
#'     seed = 900723,
#'     dissimilarity_coefficient = "chisq"
#'   )
#'
#' plot_roc(
#'   sequence_01,
#'   age_threshold = 8e3,
#'   roc_threshold = 1
#' )
#' }
plot_roc <- function(
  data_source,
  age_threshold = NULL,
  roc_threshold = NULL,
  peaks = FALSE,
  trend = NULL,
  silent = FALSE
) {
  # age_threshold
  util_check_class(data_source, "data.frame")

  util_check_col_names(
    data_source,
    c("Age", "ROC", "ROC_up", "ROC_dw")
  )

  util_check_class(age_threshold, c("NULL", "numeric"))

  if (isTRUE(is.null(age_threshold))) {
    age_threshold <- max(data_source$Age)
  }

  data_source_filter <-
    data_source %>%
    dplyr::filter(.data$Age <= age_threshold)

  n_roc_na_plotted <-
    base::sum(
      base::is.na(
        dplyr::pull(data_source_filter, "ROC")
      )
    )

  if (
    isFALSE(silent) && n_roc_na_plotted > 0
  ) {
    util_output_warning(
      msg = paste(
        "{.field ROC} contains {.val {n_roc_na_plotted}} value{?s} of",
        "{.code NA}, which {?is/are} left out of the plotted lines."
      )
    )
  }

  # roc_threshold
  util_check_class(roc_threshold, c("NULL", "numeric"))

  if (isTRUE(is.null(roc_threshold))) {
    roc_threshold <- max(data_source$ROC_up)
  }

  util_check_class(peaks, "logical")

  assertthat::assert_that(
    base::length(peaks) == 1,
    msg = "'peaks' must be a single value"
  )

  assertthat::assert_that(
    !base::is.na(peaks),
    msg = "'peaks' must not be NA"
  )

  util_check_class(trend, c("NULL", "character"))

  p_res <-
    ggplot2::ggplot(
      data_source_filter,
      mapping = ggplot2::aes(
        y = .data$ROC,
        x = .data$Age
      )
    ) +
    ggplot2::theme_classic() +
    ggplot2::scale_x_continuous(trans = "reverse") +
    ggplot2::geom_vline(
      xintercept = seq(0, age_threshold, 2e3),
      colour = "gray90",
      linewidth = 0.1
    ) +
    ggplot2::coord_flip(
      xlim = c(age_threshold, 0),
      ylim = c(0, roc_threshold)
    ) +
    ggplot2::geom_ribbon(
      mapping = ggplot2::aes(
        ymin = .data$ROC_up,
        ymax = .data$ROC_dw
      ),
      fill = "gray90"
    ) +
    ggplot2::geom_line(
      alpha = 1,
      linewidth = 1,
      color = "gray30"
    ) +
    ggplot2::geom_hline(
      yintercept = 0,
      color = "gray30",
      lty = 3
    ) +
    ggplot2::labs(
      x = "Age (cal yr BP)",
      y = "Rate of change score"
    )

  if (isFALSE(is.null(trend))) {
    util_check_vector_values(
      trend,
      c("threshold", "trend_linear", "trend_non_linear")
    )

    if (isFALSE(peaks)) {
      if (isFALSE(silent)) {
        util_output_comment(
          msg = paste(
            "{.arg trend} is set, so the peak points are plotted too",
            "({.code peaks = TRUE})."
          )
        )
      }
      # set peaks
      peaks <- TRUE
    }

    if (trend == "threshold") {
      p_res <-
        p_res +
        ggplot2::geom_hline(
          yintercept = stats::median(
            dplyr::pull(data_source_filter, "ROC"),
            na.rm = TRUE
          ),
          color = "blue",
          linewidth = 1
        )
    }

    if (trend == "trend_linear") {
      # The trend is fitted to all rows whose RoC is not NA, also those
      #    beyond age_threshold. The warning above covers only the plotted
      #    rows, so the helper warns when NA lies beyond age_threshold only
      data_roc_complete <-
        util_skip_na_roc(
          data_source = data_source,
          silent = isTRUE(silent) ||
            base::anyNA(dplyr::pull(data_source_filter, "ROC"))
        )

      p_res <-
        p_res +
        ggplot2::geom_line(
          data = data.frame(
            ROC = make_trend(
              data_source = data_roc_complete,
              sel_method = "linear",
              silent = silent
            ),
            Age = dplyr::pull(data_roc_complete, "Age")
          ),
          color = "blue",
          linewidth = 1
        )
    }

    if (trend == "trend_non_linear") {
      # The trend is fitted to all rows whose RoC is not NA, also those
      #    beyond age_threshold. The warning above covers only the plotted
      #    rows, so the helper warns when NA lies beyond age_threshold only
      data_roc_complete <-
        util_skip_na_roc(
          data_source = data_source,
          silent = isTRUE(silent) ||
            base::anyNA(dplyr::pull(data_source_filter, "ROC"))
        )

      p_res <-
        p_res +
        ggplot2::geom_line(
          data = data.frame(
            ROC = make_trend(
              data_source = data_roc_complete,
              sel_method = "non_linear",
              silent = silent
            ),
            Age = dplyr::pull(data_roc_complete, "Age")
          ),
          color = "blue",
          linewidth = 1
        )
    }
  }

  if (isTRUE(peaks)) {
    util_check_col_names(data_source, "Peak")

    p_res <-
      p_res +
      ggplot2::geom_point(
        data = data_source_filter %>%
          dplyr::filter(.data$Peak == TRUE),
        color = "green",
        alpha = 1,
        size = 3
      )
  }

  return(p_res)
}
