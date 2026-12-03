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
#' @param theme_default
#' `logical`. If `FALSE` (default), the figure uses the RRatepol theme and
#' the colours of the RRatepol logo. If `TRUE`, the figure has no package
#' styling: it uses the ggplot2 theme of the session (the ggplot2 default,
#' or the theme set with [ggplot2::theme_set()]), the default colours of
#' the ggplot2 layers with a see-through uncertainty envelope
#' (`alpha = 0.3`), and no age grid lines.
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
#'
#' By default, the colours come from the RRatepol logo: the RoC line is
#' grey on a light-grey uncertainty envelope, peak points are red with a
#' white outline, and the trend or threshold line is blue, which stays
#' distinct from the red points for readers with colour-vision deficiency.
#' With `theme_default = TRUE`, all layers take the default colours of
#' ggplot2, so peak points and trend lines are no longer told apart by
#' colour.
#' @seealso [estimate_roc()], [detect_peak_points()]
#' @export
#' @examples
#' \donttest{
#' data("example_data", package = "RRatepol")
#'
#' # RoC of the first sequence with 100 runs of age uncertainty
#' data_roc <-
#'   estimate_roc(
#'     data_source_community = purrr::chuck(example_data, "pollen_data", 1),
#'     data_source_age = purrr::chuck(example_data, "sample_age", 1),
#'     age_uncertainty = purrr::chuck(example_data, "age_uncertainty", 1),
#'     smooth_method = "shep",
#'     dissimilarity_coefficient = "chisq",
#'     rand = 100,
#'     seed = 900723,
#'     silent = TRUE
#'   )
#'
#' # RoC with its 95 % interval across runs
#' plot_roc(data_source = data_roc)
#'
#' # Only levels younger than 6000 cal yr BP, RoC clipped at 5
#' plot_roc(
#'   data_source = data_roc,
#'   age_threshold = 6000,
#'   roc_threshold = 5
#' )
#'
#' # Peak points with the trend used to detect them. `trend` takes
#' #    "threshold" (median RoC), "trend_linear", or "trend_non_linear".
#' data_peaks <-
#'   detect_peak_points(
#'     data_source = data_roc,
#'     sel_method = "trend_non_linear"
#'   )
#'
#' plot_roc(
#'   data_source = data_peaks,
#'   peaks = TRUE,
#'   trend = "trend_non_linear"
#' )
#'
#' # The same figure for each trend, with peaks detected by that method
#' list_plots <-
#'   c("threshold", "trend_linear", "trend_non_linear") %>%
#'   purrr::set_names() %>%
#'   purrr::map(
#'     .f = ~ data_roc %>%
#'       detect_peak_points(sel_method = .x) %>%
#'       plot_roc(
#'         peaks = TRUE,
#'         trend = .x
#'       )
#'   )
#'
#' purrr::chuck(list_plots, "trend_linear")
#'
#' # The result is a ggplot2 object that can be modified further
#' plot_roc(
#'   data_source = data_peaks,
#'   peaks = TRUE
#' ) +
#'   ggplot2::labs(
#'     title = "Rate of change",
#'     y = "RoC score (chi-squared per 500 years)"
#'   ) +
#'   ggplot2::theme(
#'     plot.title = ggplot2::element_text(face = "bold")
#'   )
#'
#' # Without the RRatepol styling: the ggplot2 theme of the session
#' plot_roc(
#'   data_source = data_peaks,
#'   peaks = TRUE,
#'   theme_default = TRUE
#' )
#' }
plot_roc <- function(
  data_source,
  age_threshold = NULL,
  roc_threshold = NULL,
  peaks = FALSE,
  trend = NULL,
  silent = FALSE,
  theme_default = FALSE
) {
  # age_threshold
  util_check_class(data_source, "data.frame")

  util_check_col_names(
    data_source,
    c("Age", "ROC", "ROC_up", "ROC_dw")
  )

  util_check_flag(silent)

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

  util_check_flag(peaks)

  util_check_class(trend, c("NULL", "character"))

  util_check_flag(theme_default)

  # Colour arguments of each layer; with theme_default = TRUE, the layers
  #    get none, so ggplot2 uses its defaults
  if (
    isFALSE(theme_default)
  ) {
    vec_colours <-
      util_select_colour(
        colour_name = c(
          "grey_lighter",
          "grey_light",
          "grey",
          "grey_dark",
          "blue",
          "red",
          "paper"
        )
      )

    list_style <-
      list(
        ribbon = list(
          fill = purrr::chuck(vec_colours, "grey_light")
        ),
        roc_line = list(
          colour = purrr::chuck(vec_colours, "grey")
        ),
        zero_line = list(
          colour = purrr::chuck(vec_colours, "grey_dark")
        ),
        trend = list(
          colour = purrr::chuck(vec_colours, "blue")
        ),
        # A white outline keeps the red points visible on the grey line
        #    for readers with colour-vision deficiency
        peaks = list(
          shape = 21,
          fill = purrr::chuck(vec_colours, "red"),
          colour = purrr::chuck(vec_colours, "paper"),
          stroke = 0.6,
          size = 3.4
        )
      )
  } else {
    # The default ribbon fill of ggplot2 is dark and opaque and would hide
    #    the lines and points drawn on it
    list_style <-
      list(
        ribbon = list(alpha = 0.3),
        roc_line = list(),
        zero_line = list(),
        trend = list(),
        peaks = list(size = 3)
      )
  }

  p_res <-
    ggplot2::ggplot(
      data_source_filter,
      mapping = ggplot2::aes(
        y = .data$ROC,
        x = .data$Age
      )
    )

  # The age grid lines stand in for the grid that the package theme lacks
  if (
    isFALSE(theme_default)
  ) {
    p_res <-
      p_res +
      util_build_theme() +
      ggplot2::geom_vline(
        xintercept = seq(0, age_threshold, 2e3),
        colour = purrr::chuck(vec_colours, "grey_lighter"),
        linewidth = 0.1
      )
  }

  p_res <-
    p_res +
    ggplot2::scale_x_continuous(trans = "reverse") +
    ggplot2::coord_flip(
      xlim = c(age_threshold, 0),
      ylim = c(0, roc_threshold)
    ) +
    rlang::exec(
      ggplot2::geom_ribbon,
      mapping = ggplot2::aes(
        ymin = .data$ROC_up,
        ymax = .data$ROC_dw
      ),
      !!!purrr::chuck(list_style, "ribbon")
    ) +
    rlang::exec(
      ggplot2::geom_line,
      alpha = 1,
      linewidth = 1,
      !!!purrr::chuck(list_style, "roc_line")
    ) +
    rlang::exec(
      ggplot2::geom_hline,
      yintercept = 0,
      lty = 3,
      !!!purrr::chuck(list_style, "zero_line")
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
        rlang::exec(
          ggplot2::geom_hline,
          yintercept = stats::median(
            dplyr::pull(data_source_filter, "ROC"),
            na.rm = TRUE
          ),
          linewidth = 1,
          !!!purrr::chuck(list_style, "trend")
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
        rlang::exec(
          ggplot2::geom_line,
          data = data.frame(
            ROC = make_trend(
              data_source = data_roc_complete,
              sel_method = "linear",
              silent = silent
            ),
            Age = dplyr::pull(data_roc_complete, "Age")
          ),
          linewidth = 1,
          !!!purrr::chuck(list_style, "trend")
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
        rlang::exec(
          ggplot2::geom_line,
          data = data.frame(
            ROC = make_trend(
              data_source = data_roc_complete,
              sel_method = "non_linear",
              silent = silent
            ),
            Age = dplyr::pull(data_roc_complete, "Age")
          ),
          linewidth = 1,
          !!!purrr::chuck(list_style, "trend")
        )
    }
  }

  if (isTRUE(peaks)) {
    util_check_col_names(data_source, "Peak")

    p_res <-
      p_res +
      rlang::exec(
        ggplot2::geom_point,
        data = data_source_filter %>%
          dplyr::filter(.data$Peak == TRUE),
        alpha = 1,
        !!!purrr::chuck(list_style, "peaks")
      )
  }

  return(p_res)
}
