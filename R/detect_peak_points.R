#' @title Detect significant peak points
#' @description
#' Detect points of sudden increase in Rate-of-Change values from the
#' output of [estimate_roc()].
#' @param data_source
#' `tibble`. Output of [estimate_roc()].
#' @param sel_method
#' `character`. Method to use for peak-point detection.
#' \itemize{
#' \item `"threshold"` - Each point is compared to the median of all RoC
#' values (`ROC`). A point is significant if its `ROC_dw`, the 2.5 %
#' quantile of RoC across randomisation runs (the lower bound of its 95 %
#' interval), lies above that median, that is, if its whole 95 % interval
#' lies above the median.
#' \item `"trend_linear"` - A linear model is fitted between RoC values
#' and their ages. A peak is significant if it is `sd_threshold` SD
#' above the fitted value.
#' \item `"trend_non_linear"` - A conservative GAM
#' (`RoC ~ s(age, k = 3)`) is fitted. A peak is significant if it is
#' `sd_threshold` SD above the fitted value.
#' \item `"GAM_deriv"` - A smooth GAM (`RoC ~ s(age)`) is fitted and the
#' first derivative evaluated using the `gratia` package (Simpson, 2018).
#' A peak is significant if the confidence interval of the first
#' derivative excludes zero.
#' \item `"SNI"` - Signal-to-noise index adapted from Kelly et al.
#' (2011). A peak is significant if SNI > 3.
#' }
#' @param sd_threshold
#' `numeric`. Number of standard deviations above the trend required for
#' a point to be classified as a peak (default = 2). Used by
#' `"trend_linear"` and `"trend_non_linear"`.
#' @param silent
#' `logical`. If `TRUE`, do not warn about RoC values of zero or `NA`
#' (see Details). Errors still occur (default = `FALSE`).
#' @return
#' The input `tibble` with all its columns and an additional `logical`
#' column `Peak` that is `TRUE` for samples identified as significant peak
#' points and `NA` for samples whose RoC is `NA`. With `"SNI"`, `Peak` is
#' also `NA` where the SNI cannot be computed and the RoC lies above the
#' trend. The output can therefore be passed to [check_rand()].
#' @details
#' The trends of `"trend_linear"`, `"trend_non_linear"`, and `"SNI"`, and
#' the GAM of `"GAM_deriv"`, assume a Gamma distribution of RoC (Tweedie
#' with power 2) with a log link, which is defined only for values above
#' zero. RoC is zero between two Working Units with identical composition,
#' which can happen after smoothing. For fitting the trend only, such
#' values are replaced by half of the smallest RoC value above zero, with
#' a warning unless `silent = TRUE`. The returned `ROC` column and the
#' residuals of `"trend_linear"`, `"trend_non_linear"`, and `"SNI"` use
#' the original values.
#'
#' Rows whose RoC is `NA` are skipped, with a warning unless
#' `silent = TRUE`: all five methods detect peaks from the remaining rows
#' only (the median of `"threshold"`, the fitted trends, and the window of
#' `"SNI"`), and the skipped rows get `Peak = NA`. The function stops with
#' an error when no RoC value other than `NA` is left.
#' @seealso [estimate_roc()], [check_rand()], [plot_roc()]
#' @references
#' Kelly, R.F., Higuera, P.E., Barrett, C.M., Feng Sheng, H., 2011.
#' A signal-to-noise index to quantify the potential for peak detection
#' in sediment-charcoal records. Quat. Res. 75, 11-17.
#'
#' Simpson, G.L., 2018. Modelling palaeoecological time series using
#' generalised additive models. Front. Ecol. Evol. 6, 1-21.
#'
#' Wood, S.N., 2011. Fast stable restricted maximum likelihood and
#' marginal likelihood estimation of semiparametric generalized linear
#' models. J. R. Stat. Soc. Ser. B Stat. Methodol. 73, 3-36.
#' @export
#' @examples
#' \donttest{
#' data("example_data", package = "RRatepol")
#'
#' # RoC of the first sequence with age uncertainty. 100 runs are only a
#' #    pilot; see `check_rand()` for the number of runs of a real analysis.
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
#' # Peaks 2 standard deviations above a non-linear (GAM) trend. The result
#' #    is the input with an added logical column `Peak`.
#' data_peaks <-
#'   detect_peak_points(
#'     data_source = data_roc,
#'     sel_method = "trend_non_linear",
#'     sd_threshold = 2
#'   )
#'
#' data_peaks
#'
#' plot_roc(
#'   data_source = data_peaks,
#'   peaks = TRUE,
#'   trend = "trend_non_linear"
#' )
#'
#' # A less strict criterion: 1.5 standard deviations above a linear trend
#' data_peaks_linear <-
#'   detect_peak_points(
#'     data_source = data_roc,
#'     sel_method = "trend_linear",
#'     sd_threshold = 1.5
#'   )
#'
#' # All methods, and the number of peak points each of them finds
#' list_peaks <-
#'   c("threshold", "trend_linear", "trend_non_linear", "GAM_deriv", "SNI") %>%
#'   purrr::set_names() %>%
#'   purrr::map(
#'     .f = ~ detect_peak_points(
#'       data_source = data_roc,
#'       sel_method = .x
#'     )
#'   )
#'
#' purrr::map_int(
#'   .x = list_peaks,
#'   .f = ~ sum(
#'     dplyr::pull(.data = .x, var = "Peak"),
#'     na.rm = TRUE
#'   )
#' )
#' }
detect_peak_points <-
  function(data_source,
           sel_method = c(
             "trend_linear", "trend_non_linear",
             "threshold", "GAM_deriv", "SNI"
           ),
           sd_threshold = 2,
           silent = FALSE) {
    util_check_class(data_source, "data.frame")

    util_check_col_names(data_source, "ROC")

    util_check_flag(silent)

    util_check_class(sel_method, "character")

    util_check_vector_values(
      sel_method,
      c(
        "trend_linear", "trend_non_linear",
        "threshold", "GAM_deriv", "SNI"
      )
    )

    sel_method <- match.arg(sel_method)

    util_check_class(sd_threshold, "numeric")

    if (
      length(sd_threshold) == 1
    ) {
      msg_sd_threshold <-
        "{.arg sd_threshold} must be above zero, not {.val {sd_threshold}}."
    } else {
      msg_sd_threshold <-
        "{.arg sd_threshold} must be a single number above zero."
    }

    util_check_condition(
      condition = isTRUE(sd_threshold > 0),
      msg = msg_sd_threshold
    )

    # Peaks are detected from the rows whose RoC is not NA; the skipped
    #    rows get Peak = NA when the result is assembled
    data_roc_complete <-
      util_skip_na_roc(
        data_source = data_source,
        silent = silent
      )

    #----------------------------------------------------------#
    # 1. Median peak threshold -----
    #----------------------------------------------------------#
    if (
      sel_method == "threshold"
    ) {
      util_check_col_names(data_source, "ROC_dw")

      # threshold for RoC peaks is set as median of all RoC in dataset
      r_threshold <-
        stats::median(data_roc_complete$ROC)

      # mark as Peak the points whose ROC_dw (2.5 % quantile across runs,
      #   the lower bound of the 95 % interval) lies above the threshold
      data_roc_complete$Peak <-
        data_roc_complete$ROC_dw > r_threshold
    }

    #----------------------------------------------------------#
    # 2. Linear trend  -----
    #----------------------------------------------------------#
    if (
      sel_method == "trend_linear"
    ) {
      util_check_col_names(data_source, "Age")

      # mark points that are abowe the linear model
      #   (exactly sd_threshold SD higher than prediction)
      vec_pred_linear <-
        make_trend(
          data_source = data_roc_complete,
          sel_method = "linear",
          silent = silent
        )

      vec_residuals <-
        purrr::chuck(data_roc_complete, "ROC") - vec_pred_linear

      data_roc_complete$Peak <-
        vec_residuals > (sd_threshold * stats::sd(vec_residuals))
    }

    #----------------------------------------------------------#
    # 3. Non-linear trend  -----
    #----------------------------------------------------------#
    if (
      sel_method == "trend_non_linear"
    ) {
      util_check_col_names(data_source, "Age")
      # mark points that are abowe the GAM model
      #   (exactly sd_threshold SD higher than GAM prediction)
      vec_pred_gam <-
        make_trend(
          data_source = data_roc_complete,
          sel_method = "non_linear",
          silent = silent
        )

      vec_residuals <-
        purrr::chuck(data_roc_complete, "ROC") - vec_pred_gam

      data_roc_complete$Peak <-
        vec_residuals > (sd_threshold * stats::sd(vec_residuals))
    }

    #----------------------------------------------------------#
    # 4. Firts derivative of GAM model  -----
    #----------------------------------------------------------#
    if (
      sel_method == "GAM_deriv"
    ) {
      util_check_col_names(data_source, "Age")

      # The Gamma model needs RoC above zero, so zeros are replaced for
      #    the fit only
      data_fit <-
        util_replace_zero_roc(
          data_source = data_roc_complete,
          silent = silent
        )

      # fit gam well smother gam model and use first derivative of the function
      #   to detect signifiant increases in the function
      gam_model <-
        mgcv::gam(
          ROC ~ s(Age),
          data = data_fit,
          family = mgcv::Tweedie(p = 2),
          method = "REML"
        )

      new_data <-
        tibble::tibble(Age = data_roc_complete$Age)

      gam_deriv <-
        gratia::derivatives(gam_model,
          data = new_data,
          n = 1000
        )

      data_roc_complete$Peak <-
        (gam_deriv$.lower_ci > 0)
    }

    #----------------------------------------------------------#
    # 5. Signal-to-Noise-ratio Index  -----
    #----------------------------------------------------------#
    if (
      sel_method == "SNI"
    ) {
      util_check_col_names(data_source, "Age")
      # set moving window of 5 times higher than average distance between samples
      mean_age_window <- 5 * mean(diff(data_roc_complete$Age))

      # create GAM
      pred_gam <-
        make_trend(
          data_source = data_roc_complete,
          sel_method = "non_linear",
          silent = silent
        )

      # calculate SNI (singal to noise ratio)
      SNI_calc <-
        detect_sni(
          data.frame(
            data_roc_complete$Age,
            data_roc_complete$ROC,
            pred_gam
          ),
          mean_age_window
        )

      # mark points with SNI higher than 3
      data_roc_complete$Peak <-
        (SNI_calc$SNI > 3) & (data_roc_complete$ROC > pred_gam)
    }

    #----------------------------------------------------------#
    # 6. save result  -----
    #----------------------------------------------------------#

    # Keep all input columns, including the Monte Carlo error columns of
    #   estimate_roc() needed by check_rand(); rows whose RoC is NA get
    #   Peak = NA
    vec_is_roc_na <-
      base::is.na(
        dplyr::pull(data_source, "ROC")
      )

    vec_peak <-
      base::replace(
        x = base::rep(NA, base::nrow(data_source)),
        list = base::which(!vec_is_roc_na),
        values = dplyr::pull(data_roc_complete, "Peak")
      )

    res <-
      dplyr::mutate(
        data_source,
        Peak = vec_peak
      )

    return(res)
  }
