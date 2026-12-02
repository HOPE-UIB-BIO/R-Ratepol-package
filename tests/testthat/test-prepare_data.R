# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "prepare_data() errors on invalid data_source_prep type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123, data.frame()),
      .f = function(bad_input) {
        testthat::expect_error(
          prepare_data(
            data_source_prep = bad_input,
            working_units = "levels",
            bin_size = 500,
            rand = 1
          ),
          base::paste0(
            "^`data_source_prep` must be of class <list>, not ",
            "<[A-Za-z.]+>[.]$"
          )
        )
      }
    )
  }
)

# ================================================================ #
# 2. Valid output                                                  #
# ================================================================ #

testthat::test_that(
  "prepare_data() returns list for working_units = 'levels'",
  {
    result <-
      suppressWarnings(
        prepare_data(
          data_source_prep = make_extracted_data(),
          working_units = "levels",
          bin_size = 500,
          rand = 1
        )
      )

    testthat::expect_type(result, "list")
  }
)

testthat::test_that(
  "prepare_data() returns list for working_units = 'bins'",
  {
    result <-
      suppressWarnings(
        prepare_data(
          data_source_prep = make_extracted_data(),
          working_units = "bins",
          bin_size = 500,
          rand = 1
        )
      )

    testthat::expect_type(result, "list")
  }
)

testthat::test_that(
  "prepare_data() works with working_units = 'levels' and bin_size = NULL",
  {
    result <-
      suppressWarnings(
        prepare_data(
          data_source_prep = make_extracted_data(),
          working_units = "levels",
          bin_size = NULL,
          rand = 1
        )
      )

    testthat::expect_type(result, "list")
  }
)

testthat::test_that(
  "prepare_data() errors on empty community in data_source_prep",
  {
    data_extracted <-
      make_extracted_data()

    data_extracted$community <-
      data_extracted$community[0, ]

    testthat::expect_error(
      prepare_data(
        data_source_prep = data_extracted,
        working_units = "levels",
        rand = 1
      ),
      "^`data_source_prep[$]community` must have at least one row[.]$"
    )
  }
)

testthat::test_that(
  "prepare_data() errors on empty or missing age in data_source_prep",
  {
    data_extracted <-
      make_extracted_data()

    data_empty_age <-
      data_extracted

    data_empty_age[["age"]] <-
      purrr::chuck(data_empty_age, "age")[0, , drop = FALSE]

    testthat::expect_error(
      prepare_data(
        data_source_prep = data_empty_age,
        working_units = "levels",
        rand = 1
      ),
      "^`data_source_prep[$]age` must have at least one row[.]$"
    )

    data_no_age <-
      data_extracted[base::c("community", "age_un")]

    testthat::expect_error(
      prepare_data(
        data_source_prep = data_no_age,
        working_units = "levels",
        rand = 1
      ),
      "^`data_source_prep[$]age` must have at least one row[.]$"
    )
  }
)
