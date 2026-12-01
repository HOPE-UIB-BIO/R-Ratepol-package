test_that(
  "function throws error if wrong input is supplied",
  {
    data_source_check <-
      extract_data(
        data_community_extract = RRatepol::example_data$pollen_data[[1]],
        data_age_extract = RRatepol::example_data$sample_age[[1]],
        age_uncertainty = RRatepol::example_data$age_uncertainty[[1]],
        silent = TRUE
      )

    class(data_source_check) <-
      "data.frame"

    expect_error(
      check_data(
        data_source_check,
        silent = TRUE,
        "'data_source_check' must be one of the following: 'list'"
      )
    )
  }
)


test_that(
  "check_data() tells the user when extract_data() returns empty data",
  {
    # Create deliberately empty but valid-structured inputs
    empty_community <-
      data.frame(sample_id = character(0))
    empty_age <-
      data.frame(sample_id = character(0), age = numeric(0))
    empty_uncertainty <-
      matrix(nrow = 0, ncol = 0)

    # Get result from extract_data() (assuming it doesn’t crash)
    result_empty <-
      extract_data(
        data_community_extract = empty_community,
        data_age_extract = empty_age,
        age_uncertainty = empty_uncertainty,
        silent = TRUE
      )

    expect_error(
      check_data(
        result_empty,
        silent = TRUE
      ),
      "Object 'data_source_check' was supplied with empty elements: 'community' and 'age'"
    )
  }
)


test_that(
  paste(
    "check_data() reports cleaned missing-value counts and finite age",
    "summary values"
  ),
  {
    # introduce NAs:
    example_community_NA <-
      RRatepol::example_data$pollen_data[[1]]

    example_community_NA[5:10, 3] <-
      NA

    example_age_NA <-
      RRatepol::example_data$sample_age[[1]]

    example_age_NA[5:10, 3] <-
      NA

    example_uncertainty_NA <-
      RRatepol::example_data$age_uncertainty[[1]]

    example_uncertainty_NA[5:10, 5] <-
      NA

    result_NA <-
      extract_data(
        example_community_NA,
        example_age_NA,
        example_uncertainty_NA,
        silent = TRUE
      )

    msg <-
      capture.output(
        check_data(
          result_NA,
          silent = FALSE
        ),
        type = "message"
      )

    msg_text <-
      squish_condition_text(msg)

    expect_true(
      grepl(
        paste0(
          "Missing values: 0 in the community data, 0 in the age data, ",
          "and 0 in the age uncertainty."
        ),
        msg_text,
        fixed = TRUE
      )
    )

    expect_true(
      grepl(
        "Ages: minimum -21, maximum 8402, mean 4806, and median 4970.",
        msg_text,
        fixed = TRUE
      )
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
