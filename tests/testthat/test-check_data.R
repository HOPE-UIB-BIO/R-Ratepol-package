# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "check_data() errors when data_source_check is not a list",
  {
    data_source_check <-
      extract_data(
        data_community_extract =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_age_extract =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty =
          purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
        silent = TRUE
      )

    data_source_not_list <-
      base::structure(
        data_source_check,
        class = "data.frame"
      )

    testthat::expect_error(
      check_data(
        data_source_check = data_source_not_list,
        silent = TRUE
      ),
      "^`data_source_check` must be of class <list>, not <data[.]frame>[.]$"
    )
  }
)

testthat::test_that(
  "check_data() errors when extract_data() returns empty data",
  {
    data_community_empty <-
      base::data.frame(
        sample_id = base::character(0)
      )

    data_age_empty <-
      base::data.frame(
        sample_id = base::character(0),
        age = base::numeric(0)
      )

    mat_age_uncertainty_empty <-
      base::matrix(
        nrow = 0,
        ncol = 0
      )

    data_source_empty <-
      extract_data(
        data_community_extract = data_community_empty,
        data_age_extract = data_age_empty,
        age_uncertainty = mat_age_uncertainty_empty,
        silent = TRUE
      )

    testthat::expect_error(
      check_data(
        data_source_check = data_source_empty,
        silent = TRUE
      ),
      base::paste0(
        "^`data_source_check` must have a community element with at least ",
        "one row and one column[.]\nx community has 0 rows and 0 columns[.]$"
      )
    )
  }
)

testthat::test_that(
  "check_data() errors when the age element is empty or has several columns",
  {
    data_source_check <-
      extract_data(
        data_community_extract =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_age_extract =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty = NULL,
        silent = TRUE
      )

    data_age_no_rows <-
      data_source_check

    data_age_no_rows[["age"]] <-
      purrr::chuck(data_source_check, "age")[0, , drop = FALSE]

    testthat::expect_error(
      check_data(
        data_source_check = data_age_no_rows,
        silent = TRUE
      ),
      base::paste0(
        "^`data_source_check` must have an age element with at least one ",
        "row and exactly one column[.]\nx age has 0 rows and 1 column[.]$"
      )
    )

    data_age_two_cols <-
      data_source_check

    data_age_two_cols[["age"]][["extra"]] <-
      purrr::chuck(data_age_two_cols, "age", "age")

    testthat::expect_error(
      check_data(
        data_source_check = data_age_two_cols,
        silent = TRUE
      ),
      base::paste0(
        "^`data_source_check` must have an age element with at least one ",
        "row and exactly one column[.]\nx age has 63 rows and 2 columns[.]$"
      )
    )
  }
)

# ================================================================ #
# 2. Messages                                                      #
# ================================================================ #

testthat::test_that(
  "check_data() reports missing values and a summary of the ages",
  {
    # Missing values in all three inputs; extract_data() replaces them in
    #    the community data and removes the samples without age
    data_community_na <-
      purrr::chuck(RRatepol::example_data, "pollen_data", 1)

    data_community_na[5:10, 3] <- NA

    data_age_na <-
      purrr::chuck(RRatepol::example_data, "sample_age", 1)

    data_age_na[5:10, "age"] <- NA

    mat_age_uncertainty_na <-
      purrr::chuck(RRatepol::example_data, "age_uncertainty", 1)

    mat_age_uncertainty_na[5:10, 5] <- NA

    data_source_check <-
      extract_data(
        data_community_extract = data_community_na,
        data_age_extract = data_age_na,
        age_uncertainty = mat_age_uncertainty_na,
        silent = TRUE
      )

    text_messages <-
      testthat::capture_messages(
        check_data(
          data_source_check = data_source_check,
          silent = FALSE
        )
      ) %>%
      squish_condition_text()

    testthat::expect_match(
      text_messages,
      base::paste0(
        "Missing values: 0 in the community data, 0 in the age data, ",
        "and 0 in the age uncertainty."
      ),
      fixed = TRUE
    )

    testthat::expect_match(
      text_messages,
      "Ages: minimum -21, maximum 8402, mean 4806, and median 4970.",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "check_data() says when age uncertainty is not provided",
  {
    data_source_check <-
      extract_data(
        data_community_extract =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_age_extract =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty = NULL,
        silent = TRUE
      )

    text_messages <-
      testthat::capture_messages(
        check_data(
          data_source_check = data_source_check,
          silent = FALSE
        )
      ) %>%
      squish_condition_text()

    testthat::expect_match(
      text_messages,
      "Age uncertainty: not provided.",
      fixed = TRUE
    )

    testthat::expect_match(
      text_messages,
      "Missing values: 0 in the community data and 0 in the age data.",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "check_data() with silent = TRUE prints nothing",
  {
    data_source_check <-
      extract_data(
        data_community_extract =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_age_extract =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty =
          purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
        silent = TRUE
      )

    testthat::expect_silent(
      check_data(
        data_source_check = data_source_check,
        silent = TRUE
      )
    )
  }
)
