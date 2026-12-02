# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "smooth_community_data() errors on invalid data_source_smooth type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123, data.frame()),
      .f = function(bad_input) {
        testthat::expect_error(
          smooth_community_data(
            data_source_smooth = bad_input,
            smooth_method = "shep"
          ),
          "'data_source_smooth' must be one of the following: 'list'"
        )
      }
    )
  }
)

# ================================================================ #
# 2. Valid output                                                  #
# ================================================================ #

testthat::test_that(
  "smooth_community_data() returns list for smooth_method = 'shep'",
  {
    result <-
      suppressWarnings(
        smooth_community_data(
          data_source_smooth = make_extracted_data(),
          smooth_method = "shep"
        )
      )

    testthat::expect_type(result, "list")
    testthat::expect_true(
      base::nrow(purrr::chuck(result, "community")) > 0
    )
  }
)

testthat::test_that(
  "smooth_community_data() returns list for smooth_method = 'm.avg'",
  {
    result <-
      suppressWarnings(
        smooth_community_data(
          data_source_smooth = make_extracted_data(),
          smooth_method = "m.avg",
          smooth_n_points = 3
        )
      )

    testthat::expect_type(result, "list")
    testthat::expect_true(
      base::nrow(purrr::chuck(result, "community")) > 0
    )
  }
)

# ================================================================ #
# 3. Messages                                                      #
# ================================================================ #

testthat::test_that(
  "smooth_community_data() names the method and its settings if verbose",
  {
    list_expected <-
      base::list(
        "m.avg" = "Smoothing: moving average over 3 samples.",
        "grim" = base::paste(
          "Smoothing: Grimm's method with 3 to 9 samples and a maximum age",
          "range of 500 years."
        ),
        "age.w" = base::paste(
          "Smoothing: age-weighted average over 3 samples with an age",
          "threshold of 500 years."
        ),
        "shep" = "Smoothing: Shepard's 5-term filter."
      )

    data_source_smooth <-
      make_extracted_data()

    purrr::iwalk(
      .x = list_expected,
      .f = ~ {
        sel_text <- .x
        sel_method <- .y

        text_messages <-
          testthat::capture_messages(
            base::suppressWarnings(
              smooth_community_data(
                data_source_smooth = data_source_smooth,
                smooth_method = sel_method,
                smooth_n_points = 3,
                smooth_n_max = 9,
                smooth_age_range = 500,
                verbose = TRUE
              )
            )
          ) %>%
          squish_condition_text()

        testthat::expect_match(text_messages, sel_text, fixed = TRUE)
      }
    )
  }
)

testthat::test_that(
  "smooth_community_data() with silent = TRUE prints nothing",
  {
    data_source_smooth <-
      make_extracted_data()

    purrr::walk(
      .x = base::c("m.avg", "grim", "age.w", "shep"),
      .f = ~ testthat::expect_silent(
        smooth_community_data(
          data_source_smooth = data_source_smooth,
          smooth_method = .x,
          smooth_n_points = 3,
          smooth_n_max = 9,
          smooth_age_range = 500,
          verbose = TRUE,
          silent = TRUE
        )
      )
    )
  }
)
