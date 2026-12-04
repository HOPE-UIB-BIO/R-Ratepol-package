# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "reduce_data() errors on invalid data_source_reduce type",
  {
    purrr::walk(
      .x = list(NULL, "my_data", 123, data.frame()),
      .f = function(bad_input) {
        testthat::expect_error(
          reduce_data(
            data_source_reduce = bad_input
          ),
          base::paste0(
            "^`data_source_reduce` must be of class <list>, not ",
            "<[A-Za-z.]+>[.]$"
          )
        )
      }
    )
  }
)

testthat::test_that(
  "reduce_data() errors when community or age is NULL",
  {
    data_extracted <-
      make_extracted_data()

    data_no_community <-
      data_extracted[base::c("age", "age_un")]

    testthat::expect_error(
      reduce_data(
        data_source_reduce = data_no_community
      ),
      "^`data_source_reduce[$]community` must not be `NULL`[.]$"
    )

    data_no_age <-
      data_extracted[base::c("community", "age_un")]

    testthat::expect_error(
      reduce_data(
        data_source_reduce = data_no_age
      ),
      "^`data_source_reduce[$]age` must not be `NULL`[.]$"
    )
  }
)

# ================================================================ #
# 2. Valid output                                                  #
# ================================================================ #

testthat::test_that(
  "reduce_data() returns list with expected structure",
  {
    result <-
      reduce_data(
        data_source_reduce = make_extracted_data()
      )

    testthat::expect_type(result, "list")
    testthat::expect_true(
      base::all(
        c("community", "age", "age_un") %in% base::names(result)
      )
    )
    testthat::expect_true(
      base::nrow(purrr::chuck(result, "community")) > 0
    )
  }
)


