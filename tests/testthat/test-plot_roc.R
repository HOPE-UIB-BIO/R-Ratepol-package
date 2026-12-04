# ================================================================ #
# 1. data_source: input validation                                  #
# ================================================================ #

testthat::test_that(
  "plot_roc() errors on missing data_source",
  {
    testthat::expect_error(
      plot_roc(
        data_source = ,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      ),
      'argument "data_source" is missing, with no default'
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid data_source type",
  {
    purrr::walk(
      .x = list(NULL, "data_source", 123, 0, NA, list()),
      .f = function(bad_input) {
        testthat::expect_error(
          plot_roc(
            data_source = bad_input,
            age_threshold = NULL,
            roc_threshold = NULL,
            peaks = FALSE,
            trend = NULL
          ),
          "^`data_source` must be of class <data.frame>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() errors when data_source lacks required columns",
  {
    testthat::expect_error(
      plot_roc(
        data_source = data.frame(),
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      ),
      base::paste0(
        "^`data_source` must contain the columns Age, ROC, ROC_up, and ",
        "ROC_dw[.]\n",
        "x Age, ROC, ROC_up, and ROC_dw are missing[.]$"
      )
    )
  }
)

testthat::test_that(
  "plot_roc() errors on zero-row data_source",
  {
    testthat::expect_error(
      suppressWarnings(
        plot_roc(
          data_source = data.frame(
            Age = numeric(0),
            ROC = numeric(0),
            ROC_up = numeric(0),
            ROC_dw = numeric(0)
          ),
          age_threshold = NULL,
          roc_threshold = NULL,
          peaks = FALSE,
          trend = NULL
        )
      ),
      # with age_threshold == NULL it uses max(Age) -> NULL
      "'to' must be a finite number"
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid silent",
  {
    data_source <-
      make_plot_roc_data()

    purrr::walk(
      .x = base::list(NA, "no", 1, base::c(TRUE, FALSE), NULL),
      .f = function(bad_input) {
        testthat::expect_error(
          plot_roc(
            data_source = data_source,
            silent = bad_input
          ),
          "^`silent` must be (a single )?`TRUE` or `FALSE`(, not .+)?[.]$"
        )
      }
    )

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        silent = NA
      ),
      "^`silent` must be `TRUE` or `FALSE`, not NA[.]$"
    )

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        silent = "no"
      ),
      "^`silent` must be `TRUE` or `FALSE`, not \"no\"[.]$"
    )
  }
)

# ================================================================ #
# 2. age_threshold: input validation                                #
# ================================================================ #

testthat::test_that(
  "plot_roc() accepts missing or NULL age_threshold",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_no_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      )
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid age_threshold type",
  {
    data_source <-
      make_plot_roc_data()

    purrr::walk(
      .x = list("8000", NA, list(), data.frame()),
      .f = function(bad_val) {
        testthat::expect_error(
          plot_roc(
            data_source = data_source,
            age_threshold = bad_val,
            roc_threshold = NULL,
            peaks = FALSE,
            trend = NULL
          ),
          "^`age_threshold` must be of class <NULL> or <numeric>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() errors when age_threshold has length > 1",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = c(100, 8000),
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      ),
      "'to' must be of length 1"
    )
  }
)

testthat::test_that(
  "plot_roc() errors on negative age_threshold",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = -8000,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      ),
      "wrong sign in 'by' argument"
    )
  }
)

# ================================================================ #
# 3. roc_threshold: input validation                                #
# ================================================================ #

testthat::test_that(
  "plot_roc() accepts missing or NULL roc_threshold",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_no_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      )
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid roc_threshold type",
  {
    data_source <-
      make_plot_roc_data()

    purrr::walk(
      .x = list("1", NA, list(), data.frame()),
      .f = function(bad_val) {
        testthat::expect_error(
          plot_roc(
            data_source = data_source,
            age_threshold = NULL,
            roc_threshold = bad_val,
            peaks = FALSE,
            trend = NULL
          ),
          "^`roc_threshold` must be of class <NULL> or <numeric>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() errors when roc_threshold has length > 1",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = c(1, 2),
        peaks = FALSE,
        trend = NULL
      ),
      "`ylim` must be a vector of length 2"
    )
  }
)

# ================================================================ #
# 4. peaks: input validation                                        #
# ================================================================ #

testthat::test_that(
  "plot_roc() accepts missing peaks and uses FALSE as default",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_no_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = , # uses FALSE as default
        trend = NULL
      )
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid non-logical peaks type",
  {
    data_source <-
      make_plot_roc_data()

    purrr::walk(
      .x = list(NULL, "FALSE", 1, list(), data.frame()),
      .f = function(bad_val) {
        testthat::expect_error(
          plot_roc(
            data_source = data_source,
            age_threshold = NULL,
            roc_threshold = NULL,
            peaks = bad_val,
            trend = NULL
          ),
          "^`peaks` must be (a single )?`TRUE` or `FALSE`(, not .+)?[.]$"
        )
      }
    )
  }
)

# ================================================================ #
# 5. trend: input validation                                        #
# ================================================================ #

testthat::test_that(
  "plot_roc() accepts missing or NULL trend",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_no_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      )
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid non-character trend type",
  {
    data_source <-
      make_plot_roc_data()

    purrr::walk(
      .x = list(FALSE, 1, NA, list(), data.frame()),
      .f = function(bad_val) {
        testthat::expect_error(
          plot_roc(
            data_source = data_source,
            age_threshold = NULL,
            roc_threshold = NULL,
            peaks = FALSE,
            trend = bad_val
          ),
          "^`trend` must be of class <NULL> or <character>, not <.+>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() errors on invalid trend method name",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = "my_trend"
      ),
      base::paste0(
        "^`trend` must be one of \"threshold\", \"trend_linear\", or ",
        "\"trend_non_linear\", not \"my_trend\"[.]$"
      )
    )
  }
)

testthat::test_that(
  "plot_roc() errors when trend has length > 1",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = c("threshold", "trend_linear")
      ),
      "the condition has length > 1"
    )
  }
)

# ================================================================ #
# 6. Functionality                                                   #
# ================================================================ #

testthat::test_that(
  "plot_roc() returns a ggplot object",
  {
    data_source <-
      make_plot_roc_data()

    res <-
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      )

    testthat::expect_s3_class(res, "ggplot")
  }
)

testthat::test_that(
  "plot_roc() correctly displays peak points",
  {
    data_source <-
      make_plot_roc_data()

    p <-
      plot_roc(
        data_source = data_source,
        age_threshold = 8000,
        roc_threshold = NULL,
        peaks = TRUE,
        trend = NULL
      )

    built <-
      ggplot2::ggplot_build(p)

    point_data <-
      built$data[[which(
        sapply(
          built$plot$layers, function(l) {
            inherits(l$geom, "GeomPoint")
          }
        )
      )]]

    expected_peaks <-
      dplyr::filter(data_source, Peak == TRUE)

    testthat::expect_equal(
      base::nrow(point_data),
      base::nrow(expected_peaks)
    )

    testthat::expect_true(
      base::all(
        dplyr::pull(point_data, "fill") ==
          util_select_colour(colour_name = "red")
      )
    )

    testthat::expect_true(
      base::all(
        dplyr::pull(point_data, "colour") ==
          util_select_colour(colour_name = "paper")
      )
    )
  }
)

testthat::test_that(
  "plot_roc() draws the layers in the colours of the palette",
  {
    data_source <-
      make_plot_roc_data()

    p <-
      plot_roc(
        data_source = data_source,
        age_threshold = 8000,
        roc_threshold = NULL,
        peaks = TRUE,
        trend = "threshold",
        silent = TRUE
      )

    vec_geoms <-
      purrr::map_chr(
        .x = purrr::pluck(p, "layers"),
        .f = ~ base::class(purrr::pluck(.x, "geom"))[1]
      )

    list_layer_data <-
      purrr::map(
        .x = base::seq_along(vec_geoms),
        .f = ~ ggplot2::layer_data(
          plot = p,
          i = .x
        )
      ) %>%
      rlang::set_names(vec_geoms)

    # Layer type, colour column, and expected palette colours; the
    #    horizontal lines are the zero line and the threshold
    list_expected <-
      base::list(
        base::list("GeomVline", "colour", "grey_lighter"),
        base::list("GeomRibbon", "fill", "grey_light"),
        base::list("GeomLine", "colour", "grey"),
        base::list("GeomHline", "colour", base::c("grey_dark", "blue"))
      )

    purrr::walk(
      .x = list_expected,
      .f = ~ {
        sel_expected <- .x

        sel_column <-
          purrr::chuck(sel_expected, 2)

        vec_colours_drawn <-
          list_layer_data[
            base::names(list_layer_data) == purrr::chuck(sel_expected, 1)
          ] %>%
          purrr::map(
            .f = ~ base::unique(dplyr::pull(.x, sel_column))
          ) %>%
          base::unlist()

        testthat::expect_setequal(
          base::unname(vec_colours_drawn),
          base::unname(
            util_select_colour(
              colour_name = purrr::chuck(sel_expected, 3)
            )
          )
        )
      }
    )

    testthat::expect_equal(
      purrr::chuck(p, "theme", "text", "colour"),
      base::unname(
        util_select_colour(colour_name = "ink")
      )
    )
  }
)

testthat::test_that(
  "plot_roc() sets proper axis limits from threshold parameters",
  {
    data_source <-
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        smooth_method = "shep",
        smooth_n_points = 5,
        working_units = "levels",
        standardise = FALSE,
        dissimilarity_coefficient = "euc",
        tranform_to_proportions = TRUE,
        use_parallel = FALSE,
        silent = TRUE
      )

    age_threshold <- 8000
    roc_threshold <- 2

    p <-
      plot_roc(
        data_source = data_source,
        age_threshold = age_threshold,
        roc_threshold = roc_threshold,
        peaks = FALSE,
        trend = NULL
      )

    testthat::expect_s3_class(p, "ggplot")

    # Check the limits stored in the coord_flip object directly —
    # panel_params includes ggplot2 axis expansion so those values differ.
    # In coord_flip, $limits$x corresponds to Age (xlim) and
    # $limits$y corresponds to ROC (ylim).
    coord_limits <-
      p$coordinates$limits

    testthat::expect_equal(
      base::sort(coord_limits$x),
      c(0, age_threshold)
    )
    testthat::expect_equal(
      coord_limits$y,
      c(0, roc_threshold)
    )
  }
)

testthat::test_that(
  "plot_roc() adds trend line when trend is specified",
  {
    data_source <-
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        smooth_method = "shep",
        smooth_n_points = 5,
        working_units = "levels",
        standardise = FALSE,
        dissimilarity_coefficient = "euc",
        tranform_to_proportions = TRUE,
        use_parallel = FALSE,
        silent = TRUE
      ) |>
      detect_peak_points(
        sel_method = "trend_linear",
        sd_threshold = 2
      )

    p <-
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = TRUE,
        trend = "trend_linear"
      )

    # base layers + point layer + trend layer
    testthat::expect_true(base::length(p$layers) > 4)
  }
)

testthat::test_that(
  "plot_roc() produces different plots for different trend methods",
  {
    data_source <-
      make_plot_roc_data()

    p_linear <-
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = TRUE,
        trend = "trend_linear"
      )
    p_nonlinear <-
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = TRUE,
        trend = "trend_non_linear"
      )
    p_threshold <-
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = TRUE,
        trend = "threshold"
      )

    testthat::expect_false(identical(p_linear, p_nonlinear))
    testthat::expect_false(identical(p_linear, p_threshold))
    testthat::expect_false(identical(p_threshold, p_nonlinear))
  }
)

testthat::test_that(
  "plot_roc() errors when peaks has length > 1",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = c(TRUE, FALSE),
        trend = NULL
      ),
      "^`peaks` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "plot_roc() errors when peaks is NA",
  {
    data_source <-
      make_plot_roc_data()

    testthat::expect_error(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = NA,
        trend = NULL
      ),
      "^`peaks` must be `TRUE` or `FALSE`, not NA[.]$"
    )
  }
)

testthat::test_that(
  "plot_roc() warns when ROC column contains NAs",
  {
    data_source <-
      make_plot_roc_data()

    data_source$ROC[1] <- NA

    testthat::expect_warning(
      plot_roc(
        data_source = data_source,
        age_threshold = NULL,
        roc_threshold = NULL,
        peaks = FALSE,
        trend = NULL
      ),
      "ROC contains 1 value of `NA`"
    )
  }
)

# ================================================================ #
# 7. RoC values of zero                                            #
# ================================================================ #

testthat::test_that(
  "plot_roc() draws trends when ROC contains zeros",
  {
    data_source <-
      build_roc_with_zeros_fixture() %>%
      detect_peak_points(
        sel_method = "threshold"
      )

    purrr::walk(
      .x = c("trend_linear", "trend_non_linear"),
      .f = function(sel_trend) {
        testthat::expect_warning(
          p <-
            plot_roc(
              data_source = data_source,
              peaks = TRUE,
              trend = sel_trend
            ),
          "ROC contains [0-9]+ values? of zero"
        )

        testthat::expect_s3_class(p, "ggplot")

        testthat::expect_no_error(
          ggplot2::ggplot_build(p)
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() with silent = TRUE does not warn about zero RoC",
  {
    data_source <-
      build_roc_with_zeros_fixture() %>%
      detect_peak_points(
        sel_method = "threshold"
      )

    purrr::walk(
      .x = c("trend_linear", "trend_non_linear"),
      .f = function(sel_trend) {
        testthat::expect_no_warning(
          plot_roc(
            data_source = data_source,
            peaks = TRUE,
            trend = sel_trend,
            silent = TRUE
          )
        )
      }
    )
  }
)

# ================================================================ #
# 8. RoC values of NA                                              #
# ================================================================ #

# The trend and the threshold are drawn in the palette blue; the layer data
#    are built with ggplot2, which warns about the gap that NA leaves in
#    the RoC line
testthat::test_that(
  "plot_roc() draws trend lines from the rows without NA",
  {
    data_source <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    n_rows_without_na <-
      base::sum(
        !base::is.na(
          dplyr::pull(data_source, "ROC")
        )
      )

    purrr::walk(
      .x = base::c("trend_linear", "trend_non_linear"),
      .f = function(sel_trend) {
        vec_warnings <-
          testthat::capture_warnings(
            p <-
              plot_roc(
                data_source = data_source,
                peaks = TRUE,
                trend = sel_trend
              )
          )

        testthat::expect_length(vec_warnings, 1)

        testthat::expect_match(
          vec_warnings,
          "ROC contains 1 value of `NA`, which is left out of the plotted"
        )

        list_layer_data <-
          base::suppressWarnings(
            purrr::map(
              .x = base::seq_along(purrr::pluck(p, "layers")),
              .f = ~ ggplot2::layer_data(plot = p, i = .x)
            )
          )

        list_trend_data <-
          purrr::keep(
            .x = list_layer_data,
            .p = ~ base::nrow(.x) > 0 &&
              base::all(
                dplyr::pull(.x, "colour") %in%
                  util_select_colour(colour_name = "blue")
              )
          )

        testthat::expect_length(list_trend_data, 1)

        data_trend <-
          purrr::chuck(list_trend_data, 1)

        testthat::expect_equal(
          base::nrow(data_trend),
          n_rows_without_na
        )

        testthat::expect_false(
          base::anyNA(dplyr::pull(data_trend, "y"))
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() draws the threshold from the rows without NA",
  {
    data_source <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    p <-
      base::suppressWarnings(
        plot_roc(
          data_source = data_source,
          peaks = TRUE,
          trend = "threshold",
          silent = TRUE
        )
      )

    list_layer_data <-
      base::suppressWarnings(
        purrr::map(
          .x = base::seq_along(purrr::pluck(p, "layers")),
          .f = ~ ggplot2::layer_data(plot = p, i = .x)
        )
      )

    list_threshold_data <-
      purrr::keep(
        .x = list_layer_data,
        .p = ~ base::nrow(.x) > 0 &&
          base::all(
            dplyr::pull(.x, "colour") %in%
              util_select_colour(colour_name = "blue")
          )
      )

    testthat::expect_length(list_threshold_data, 1)

    testthat::expect_equal(
      dplyr::pull(
        purrr::chuck(list_threshold_data, 1),
        "yintercept"
      ),
      stats::median(
        dplyr::pull(data_source, "ROC"),
        na.rm = TRUE
      )
    )
  }
)

# The trend lines are fitted to all rows, so NA in a row older than
#    age_threshold must be reported although that row is not plotted
testthat::test_that(
  "plot_roc() warns about NA beyond age_threshold",
  {
    data_source <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    vec_age <-
      dplyr::pull(data_source, "Age")

    age_na <-
      vec_age[base::is.na(dplyr::pull(data_source, "ROC"))]

    age_below_na <-
      base::max(vec_age[vec_age < age_na])

    purrr::walk(
      .x = base::c("trend_linear", "trend_non_linear"),
      .f = function(sel_trend) {
        vec_warnings <-
          testthat::capture_warnings(
            plot_roc(
              data_source = data_source,
              age_threshold = age_below_na,
              peaks = TRUE,
              trend = sel_trend
            )
          )

        testthat::expect_length(vec_warnings, 1)

        testthat::expect_match(
          vec_warnings,
          "ROC contains 1 value of `NA`"
        )
      }
    )
  }
)

# Without a trend line, rows older than age_threshold are not used
testthat::test_that(
  "plot_roc() does not warn about NA beyond age_threshold without trend",
  {
    data_source <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    vec_age <-
      dplyr::pull(data_source, "Age")

    age_na <-
      vec_age[base::is.na(dplyr::pull(data_source, "ROC"))]

    age_below_na <-
      base::max(vec_age[vec_age < age_na])

    testthat::expect_no_warning(
      plot_roc(
        data_source = data_source,
        age_threshold = age_below_na
      )
    )

    testthat::expect_no_warning(
      plot_roc(
        data_source = data_source,
        age_threshold = age_below_na,
        peaks = TRUE,
        trend = "threshold"
      )
    )
  }
)

# NA in a plotted row is reported; NA in an older row then is not
testthat::test_that(
  "plot_roc() warns once when NA is in plotted and older rows",
  {
    data_peaks <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    vec_age <-
      dplyr::pull(data_peaks, "Age")

    age_na <-
      vec_age[base::is.na(dplyr::pull(data_peaks, "ROC"))]

    age_below_na <-
      base::max(vec_age[vec_age < age_na])

    data_source <-
      dplyr::mutate(
        data_peaks,
        ROC = base::replace(
          x = ROC,
          list = base::which.min(Age),
          values = NA_real_
        )
      )

    purrr::walk(
      .x = base::c("trend_linear", "trend_non_linear"),
      .f = ~ {
        vec_warnings <-
          testthat::capture_warnings(
            plot_roc(
              data_source = data_source,
              age_threshold = age_below_na,
              peaks = TRUE,
              trend = .x
            )
          )

        testthat::expect_length(vec_warnings, 1)

        testthat::expect_match(
          vec_warnings,
          "ROC contains 1 value of `NA`, which is left out of the plotted",
          fixed = TRUE
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() with silent = TRUE does not warn about NA beyond age_threshold",
  {
    data_source <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    vec_age <-
      dplyr::pull(data_source, "Age")

    age_na <-
      vec_age[base::is.na(dplyr::pull(data_source, "ROC"))]

    age_below_na <-
      base::max(vec_age[vec_age < age_na])

    purrr::walk(
      .x = base::c("trend_linear", "trend_non_linear"),
      .f = function(sel_trend) {
        testthat::expect_no_warning(
          plot_roc(
            data_source = data_source,
            age_threshold = age_below_na,
            peaks = TRUE,
            trend = sel_trend,
            silent = TRUE
          )
        )
      }
    )
  }
)

testthat::test_that(
  "plot_roc() with silent = TRUE does not warn about NA",
  {
    data_source <-
      detect_peak_points(
        data_source = build_roc_with_na_fixture(),
        sel_method = "threshold",
        silent = TRUE
      )

    purrr::walk(
      .x = base::c("threshold", "trend_linear", "trend_non_linear"),
      .f = ~ testthat::expect_no_warning(
        plot_roc(
          data_source = data_source,
          peaks = TRUE,
          trend = .x,
          silent = TRUE
        )
      )
    )

    testthat::expect_no_warning(
      plot_roc(
        data_source = data_source,
        silent = TRUE
      )
    )
  }
)

# ================================================================ #
# 9. theme_default                                                 #
# ================================================================ #

testthat::test_that(
  "plot_roc() errors when theme_default is not a single flag",
  {
    data_source <-
      make_plot_roc_data()

    purrr::walk(
      .x = base::list(NA, "yes", 1, base::c(TRUE, FALSE), NULL),
      .f = ~ testthat::expect_error(
        plot_roc(
          data_source = data_source,
          theme_default = .x
        ),
        "^`theme_default` must be"
      )
    )
  }
)

testthat::test_that(
  "plot_roc() with theme_default = TRUE adds no theme",
  {
    data_source <-
      make_plot_roc_data()

    p <-
      plot_roc(
        data_source = data_source,
        peaks = TRUE,
        trend = "threshold",
        silent = TRUE,
        theme_default = TRUE
      )

    testthat::expect_s3_class(p, "ggplot")

    testthat::expect_null(
      purrr::pluck(p, "theme", "text")
    )

    testthat::expect_null(
      purrr::pluck(p, "theme", "axis.line")
    )
  }
)

testthat::test_that(
  "plot_roc() with theme_default = TRUE sets no layer colours",
  {
    data_source <-
      make_plot_roc_data()

    p <-
      plot_roc(
        data_source = data_source,
        peaks = TRUE,
        trend = "threshold",
        silent = TRUE,
        theme_default = TRUE
      )

    vec_geoms <-
      purrr::map_chr(
        .x = purrr::pluck(p, "layers"),
        .f = ~ base::class(purrr::pluck(.x, "geom"))[1]
      )

    # No age grid lines; ribbon, RoC line, zero line, threshold, and
    #    peak points remain
    testthat::expect_false("GeomVline" %in% vec_geoms)

    testthat::expect_setequal(
      vec_geoms,
      base::c("GeomRibbon", "GeomLine", "GeomHline", "GeomPoint")
    )

    vec_params_set <-
      purrr::map(
        .x = purrr::pluck(p, "layers"),
        .f = ~ base::names(purrr::pluck(.x, "aes_params"))
      ) %>%
      base::unlist()

    testthat::expect_false(
      base::any(
        vec_params_set %in% base::c("colour", "fill", "shape", "stroke")
      )
    )

    testthat::expect_no_warning(
      ggplot2::ggplot_build(p)
    )
  }
)

testthat::test_that(
  "plot_roc() theme_default keeps the plotted values",
  {
    data_source <-
      make_plot_roc_data()

    list_plots <-
      purrr::map(
        .x = base::c(FALSE, TRUE),
        .f = ~ plot_roc(
          data_source = data_source,
          age_threshold = 8000,
          peaks = TRUE,
          trend = "threshold",
          silent = TRUE,
          theme_default = .x
        )
      )

    list_points <-
      purrr::map(
        .x = list_plots,
        .f = ~ {
          sel_plot <- .x

          index_point <-
            base::which(
              purrr::map_lgl(
                .x = purrr::pluck(sel_plot, "layers"),
                .f = ~ base::inherits(purrr::pluck(.x, "geom"), "GeomPoint")
              )
            )

          ggplot2::layer_data(
            plot = sel_plot,
            i = index_point
          ) %>%
            dplyr::select("x", "y")
        }
      )

    testthat::expect_equal(
      purrr::chuck(list_points, 1),
      purrr::chuck(list_points, 2)
    )
  }
)

testthat::test_that(
  "plot_roc() with theme_default = TRUE draws a see-through envelope",
  {
    data_source <-
      make_plot_roc_data()

    p <-
      plot_roc(
        data_source = data_source,
        silent = TRUE,
        theme_default = TRUE
      )

    index_ribbon <-
      base::which(
        purrr::map_lgl(
          .x = purrr::pluck(p, "layers"),
          .f = ~ base::inherits(purrr::pluck(.x, "geom"), "GeomRibbon")
        )
      )

    data_ribbon <-
      ggplot2::layer_data(
        plot = p,
        i = index_ribbon
      )

    testthat::expect_equal(
      base::unique(dplyr::pull(data_ribbon, "alpha")),
      0.3
    )
  }
)
