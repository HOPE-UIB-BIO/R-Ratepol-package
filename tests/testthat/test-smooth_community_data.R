# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "smooth_community_data() errors on invalid data_source_smooth type",
  {
    purrr::walk2(
      .x = list(NULL, "my_data", 123, data.frame()),
      .y = base::c("NULL", "character", "numeric", "data[.]frame"),
      .f = function(bad_input, sel_class) {
        testthat::expect_error(
          smooth_community_data(
            data_source_smooth = bad_input,
            smooth_method = "shep"
          ),
          base::paste0(
            "^`data_source_smooth` must be of class <list>, ",
            "not <", sel_class, ">[.]$"
          )
        )
      }
    )
  }
)

testthat::test_that(
  "smooth_community_data() errors on invalid community or age",
  {
    data_source_smooth <-
      make_extracted_data()

    # Empty community: no rows, then no columns
    data_no_rows <-
      data_source_smooth

    data_no_rows[["community"]] <-
      purrr::chuck(data_source_smooth, "community")[0, , drop = FALSE]

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_no_rows,
        smooth_method = "shep"
      ),
      base::paste0(
        "^`data_source_smooth` must have a community element with at ",
        "least one row[.]$"
      )
    )

    data_no_cols <-
      data_source_smooth

    data_no_cols[["community"]] <-
      purrr::chuck(data_source_smooth, "community")[, 0, drop = FALSE]

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_no_cols,
        smooth_method = "shep"
      ),
      base::paste0(
        "^`data_source_smooth` must have a community element with at ",
        "least one column[.]$"
      )
    )

    # Row names
    data_rownames <-
      data_source_smooth

    base::rownames(data_rownames[["age"]]) <-
      base::rev(base::rownames(purrr::chuck(data_rownames, "age")))

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_rownames,
        smooth_method = "shep"
      ),
      base::paste0(
        "^The community and age elements of `data_source_smooth` must ",
        "have identical row names[.]$"
      )
    )

    # Non-numeric column
    data_character <-
      data_source_smooth

    data_character[["community"]][[1]] <-
      base::as.character(purrr::chuck(data_character, "community", 1))

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_character,
        smooth_method = "shep"
      ),
      base::paste0(
        "^All columns of the community element of ",
        "`data_source_smooth` must be numeric[.]$"
      )
    )

    # Missing values
    data_na_community <-
      data_source_smooth

    data_na_community[["community"]][1, 1] <-
      NA_real_

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_na_community,
        smooth_method = "shep"
      ),
      base::paste0(
        "^The community element of `data_source_smooth` must not ",
        "contain missing values[.]\nx It contains 1 missing value[.]$"
      )
    )

    data_na_age <-
      data_source_smooth

    data_na_age[["age"]][1:2, "age"] <-
      NA_real_

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_na_age,
        smooth_method = "shep"
      ),
      base::paste0(
        "^The age element of `data_source_smooth` must not contain ",
        "missing values[.]\nx It contains 2 missing values[.]$"
      )
    )

    # Unsorted age
    data_unsorted <-
      data_source_smooth

    data_unsorted[["age"]][["age"]] <-
      base::rev(purrr::chuck(data_unsorted, "age", "age"))

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_unsorted,
        smooth_method = "shep"
      ),
      base::paste0(
        "^The age column of `data_source_smooth` must be sorted in ",
        "increasing order[.]$"
      )
    )
  }
)

testthat::test_that(
  "smooth_community_data() errors on invalid smooth_method",
  {
    data_source_smooth <-
      make_extracted_data()

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = 1
      ),
      "^`smooth_method` must be of class <character>, not <numeric>[.]$"
    )
  }
)

testthat::test_that(
  "smooth_community_data() errors on invalid smooth_n_points",
  {
    data_source_smooth <-
      make_extracted_data()

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "m.avg",
        smooth_n_points = base::c(3, 5)
      ),
      "^`smooth_n_points` must have length 1, not 2[.]$"
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "m.avg",
        smooth_n_points = "3"
      ),
      "^`smooth_n_points` must be numeric, not <character>[.]$"
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "m.avg",
        smooth_n_points = 65
      ),
      base::paste0(
        "^`smooth_n_points` must not exceed the number of samples in ",
        "community[.]\nx `smooth_n_points` is 65 and community has 63 ",
        "samples[.]$"
      )
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "shep",
        smooth_n_points = 2
      ),
      base::paste0(
        "^`smooth_n_points` must be greater than 2 for the \"shep\" ",
        "method, not 2[.]$"
      )
    )

    purrr::walk(
      .x = base::c("m.avg", "age.w", "grim", "shep"),
      .f = ~ testthat::expect_error(
        smooth_community_data(
          data_source_smooth = data_source_smooth,
          smooth_method = .x,
          smooth_n_points = 4.5
        ),
        "^`smooth_n_points` must be a whole number, not 4.5[.]$"
      )
    )

    purrr::walk(
      .x = base::c("m.avg", "age.w", "grim"),
      .f = ~ testthat::expect_error(
        smooth_community_data(
          data_source_smooth = data_source_smooth,
          smooth_method = .x,
          smooth_n_points = -1
        ),
        "^`smooth_n_points` must be positive, not -1[.]$"
      )
    )

    purrr::walk(
      .x = base::c("m.avg", "age.w", "grim"),
      .f = ~ testthat::expect_error(
        smooth_community_data(
          data_source_smooth = data_source_smooth,
          smooth_method = .x,
          smooth_n_points = 4
        ),
        "^`smooth_n_points` must be odd, not 4[.]$"
      )
    )
  }
)

testthat::test_that(
  "smooth_community_data() errors on invalid logical arguments",
  {
    data_source_smooth <-
      make_extracted_data()

    purrr::walk(
      .x = base::c("round_results", "verbose", "silent"),
      .f = function(sel_arg) {
        list_args <-
          base::list(
            data_source_smooth = data_source_smooth,
            smooth_method = "shep"
          )

        list_args[[sel_arg]] <- NA

        testthat::expect_error(
          base::do.call(smooth_community_data, list_args),
          base::paste0(
            "^`", sel_arg, "` must be `TRUE` or `FALSE`, not NA[.]$"
          )
        )
      }
    )
  }
)

testthat::test_that(
  "smooth_community_data() errors on invalid smooth_age_range",
  {
    data_source_smooth <-
      make_extracted_data()

    purrr::walk(
      .x = base::c("age.w", "grim"),
      .f = function(sel_method) {
        testthat::expect_error(
          smooth_community_data(
            data_source_smooth = data_source_smooth,
            smooth_method = sel_method,
            smooth_n_points = 3,
            smooth_age_range = base::c(500, 600)
          ),
          "^`smooth_age_range` must have length 1, not 2[.]$"
        )

        testthat::expect_error(
          smooth_community_data(
            data_source_smooth = data_source_smooth,
            smooth_method = sel_method,
            smooth_n_points = 3,
            smooth_age_range = "500"
          ),
          "^`smooth_age_range` must be numeric, not <character>[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "smooth_community_data() errors on invalid smooth_n_max for grim",
  {
    data_source_smooth <-
      make_extracted_data()

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 3,
        smooth_n_max = "9"
      ),
      "^`smooth_n_max` must be numeric, not <character>[.]$"
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 3,
        smooth_n_max = base::c(7, 9)
      ),
      "^`smooth_n_max` must have length 1, not 2[.]$"
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 3,
        smooth_n_max = 8
      ),
      "^`smooth_n_max` must be odd, not 8[.]$"
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 3,
        smooth_n_max = 9.5
      ),
      "^`smooth_n_max` must be a whole number, not 9.5[.]$"
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 3,
        smooth_n_max = 65
      ),
      base::paste0(
        "^`smooth_n_max` must not exceed the number of samples in ",
        "community[.]\nx `smooth_n_max` is 65 and community has 63 ",
        "samples[.]$"
      )
    )

    testthat::expect_error(
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 9,
        smooth_n_max = 7
      ),
      base::paste0(
        "^`smooth_n_points` must be less than `smooth_n_max` for the ",
        "\"grim\" method[.]\nx `smooth_n_points` is 9 and ",
        "`smooth_n_max` is 7[.]$"
      )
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

testthat::test_that(
  "smooth_community_data() ignores smooth_n_max for other methods than grim",
  {
    data_source_smooth <-
      build_smooth_fixture(
        vec_values = base::c(base::rep(0, 5), 10, base::rep(0, 5))
      )

    purrr::walk(
      .x = base::c("m.avg", "age.w", "shep"),
      .f = ~ testthat::expect_no_error(
        smooth_community_data(
          data_source_smooth = data_source_smooth,
          smooth_method = .x,
          smooth_n_points = 3,
          smooth_n_max = "a",
          silent = TRUE
        )
      )
    )
  }
)

# 10 samples, 10 years apart, one taxon with 10 in the last sample only.
#    With the defaults (smooth_n_points = 5, smooth_n_max = 9,
#    smooth_age_range = 500), the windows computed by hand are 2-10 for
#    samples 6 to 8, 3-10 for sample 9, and 4-10 for sample 10; the
#    windows of samples 1 to 5 end at sample 9 at most
testthat::test_that(
  "smooth_community_data() grim windows can reach the last sample",
  {
    vec_sample_id <-
      base::paste0("s", 1:10)

    data_source_smooth <-
      base::list(
        community = base::data.frame(
          taxon_a = base::c(base::rep(0, 9), 10),
          row.names = vec_sample_id
        ),
        age = base::data.frame(
          sample_id = vec_sample_id,
          age = base::seq(
            from = 0,
            to = 90,
            by = 10
          ),
          row.names = vec_sample_id
        )
      )

    result <-
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        silent = TRUE
      )

    testthat::expect_equal(
      purrr::chuck(result, "community", "taxon_a"),
      base::c(base::rep(0, 5), 10 / 9, 10 / 9, 10 / 9, 10 / 8, 10 / 7),
      tolerance = 1e-8
    )
  }
)

# 11 samples, one taxon with 10 in sample 6 only. A window of n samples
#    centred on sample i holds the samples i - (n - 1) / 2 to
#    i + (n - 1) / 2, cut at samples 1 and 11, and its mean is 10 divided
#    by its number of samples if it includes sample 6, and 0 otherwise.
#    With n = 7, the windows of samples 3 (1-6) and 9 (6-11) are cut and
#    hold 6 samples. The large smooth_age_range gives all samples the
#    weight 1 in "age.w", which then equals "m.avg"
list_expected_centred_windows <-
  base::list(
    "3" = base::c(base::rep(0, 4), base::rep(10 / 3, 3), base::rep(0, 4)),
    "5" = base::c(base::rep(0, 3), base::rep(2, 5), base::rep(0, 3)),
    "7" = base::c(
      0, 0, 10 / 6, base::rep(10 / 7, 5), 10 / 6, 0, 0
    )
  )

testthat::test_that(
  "smooth_community_data() m.avg and age.w windows hold n samples",
  {
    data_source_smooth <-
      build_smooth_fixture(
        vec_values = base::c(base::rep(0, 5), 10, base::rep(0, 5))
      )

    purrr::iwalk(
      .x = list_expected_centred_windows,
      .f = ~ {
        sel_expected <- .x

        sel_n_points <-
          base::as.numeric(.y)

        purrr::walk(
          .x = base::c("m.avg", "age.w"),
          .f = ~ testthat::expect_equal(
            smooth_community_data(
              data_source_smooth = data_source_smooth,
              smooth_method = .x,
              smooth_n_points = sel_n_points,
              smooth_age_range = 10000,
              silent = TRUE
            ) %>%
              purrr::chuck("community", "taxon_a"),
            sel_expected,
            tolerance = 1e-8
          )
        )
      }
    )
  }
)

# The same example for "grim". smooth_age_range = 1 stops any widening,
#    so the values show the starting windows. With
#    smooth_n_max = smooth_n_points + 2, the windows that start at the
#    first sample end where the centred windows end
testthat::test_that(
  "smooth_community_data() grim starting windows hold n samples",
  {
    data_source_smooth <-
      build_smooth_fixture(
        vec_values = base::c(base::rep(0, 5), 10, base::rep(0, 5))
      )

    purrr::iwalk(
      .x = list_expected_centred_windows,
      .f = ~ {
        sel_n_points <-
          base::as.numeric(.y)

        testthat::expect_equal(
          smooth_community_data(
            data_source_smooth = data_source_smooth,
            smooth_method = "grim",
            smooth_n_points = sel_n_points,
            smooth_n_max = sel_n_points + 2,
            smooth_age_range = 1,
            silent = TRUE
          ) %>%
            purrr::chuck("community", "taxon_a"),
          .x,
          tolerance = 1e-8
        )
      }
    )
  }
)

# 11 samples, one taxon with 10 in sample 1 only; no widening as above.
#    The windows of samples 1 to (smooth_n_max - 1) / 2 start at sample 1
#    and end (smooth_n_points - 1) / 2 samples after the sample.
#    smooth_n_points = 3, smooth_n_max = 7: windows 1-2, 1-3, 1-4, then
#    3-5. smooth_n_points = 5, smooth_n_max = 9 (defaults): windows 1-3,
#    1-4, 1-5, 1-6, then 3-7
testthat::test_that(
  "smooth_community_data() grim windows of the first samples start at 1",
  {
    data_source_smooth <-
      build_smooth_fixture(
        vec_values = base::c(10, base::rep(0, 10))
      )

    res_3_7 <-
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 3,
        smooth_n_max = 7,
        smooth_age_range = 1,
        silent = TRUE
      )

    res_5_9 <-
      smooth_community_data(
        data_source_smooth = data_source_smooth,
        smooth_method = "grim",
        smooth_n_points = 5,
        smooth_n_max = 9,
        smooth_age_range = 1,
        silent = TRUE
      )

    testthat::expect_equal(
      purrr::chuck(res_3_7, "community", "taxon_a"),
      base::c(10 / 2, 10 / 3, 10 / 4, base::rep(0, 8)),
      tolerance = 1e-8
    )

    testthat::expect_equal(
      purrr::chuck(res_5_9, "community", "taxon_a"),
      base::c(10 / 3, 10 / 4, 10 / 5, 10 / 6, base::rep(0, 7)),
      tolerance = 1e-8
    )
  }
)

# 11 samples, one taxon with 10 in sample 3 only. The 5-term filter gives
#    (17 * x[i] + 12 * (x[i - 1] + x[i + 1]) - 3 * (x[i - 2] + x[i + 2]))
#    / 35, with negative values set to 0. smooth_n_points of 3 and 5 leave
#    samples 1-2 and 10-11 unsmoothed (34 / 7 in sample 3, 24 / 7 in
#    sample 4); 7 leaves samples 1-4 and 8-11 unsmoothed (sample 3 keeps
#    10, sample 5 gives a negative value, set to 0)
testthat::test_that(
  "smooth_community_data() shep leaves the documented end samples",
  {
    data_source_smooth <-
      build_smooth_fixture(
        vec_values = base::c(0, 0, 10, base::rep(0, 8))
      )

    list_expected <-
      base::list(
        "3" = base::c(0, 0, 34 / 7, 24 / 7, base::rep(0, 7)),
        "5" = base::c(0, 0, 34 / 7, 24 / 7, base::rep(0, 7)),
        "7" = base::c(0, 0, 10, base::rep(0, 8))
      )

    purrr::iwalk(
      .x = list_expected,
      .f = ~ testthat::expect_equal(
        smooth_community_data(
          data_source_smooth = data_source_smooth,
          smooth_method = "shep",
          smooth_n_points = base::as.numeric(.y),
          silent = TRUE
        ) %>%
          purrr::chuck("community", "taxon_a"),
        .x,
        tolerance = 1e-8
      )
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
