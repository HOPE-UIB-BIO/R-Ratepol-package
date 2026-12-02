# ================================================================ #
# 1. Required arguments: input validation                          #
# ================================================================ #

testthat::test_that(
  "run_iteration() errors on missing data_source_run",
  {
    testthat::expect_error(
      run_iteration(
        data_source_run = ,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      'argument "data_source_run" is missing, with no default'
    )
  }
)

testthat::test_that(
  "run_iteration() errors on invalid data_source_run type",
  {
    purrr::walk2(
      .x = list(NULL, "my_data", 123),
      .y = base::c("NULL", "character", "numeric"),
      .f = function(bad_input, bad_class) {
        testthat::expect_error(
          run_iteration(
            data_source_run = bad_input,
            bin_selection = "first",
            standardise = FALSE,
            tranform_to_proportions = TRUE,
            dissimilarity_coefficient = "euc",
            time_standardisation = 500
          ),
          base::paste0(
            "^`data_source_run` must be of class <list>, ",
            "not <", bad_class, ">[.]$"
          )
        )
      }
    )
  }
)

# ================================================================ #
# 2. Valid output: returns data.frame with expected columns        #
# ================================================================ #

testthat::test_that(
  "run_iteration() returns data.frame with label, res_age, roc",
  {
    data_run <-
      make_run_data()

    result <-
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      )

    testthat::expect_s3_class(result, "data.frame")
    testthat::expect_true(
      base::all(
        c("label", "res_age", "roc") %in% base::colnames(result)
      )
    )
    testthat::expect_true(base::nrow(result) > 0)
  }
)

testthat::test_that(
  "run_iteration() works with all dissimilarity coefficients",
  {
    data_run <-
      make_run_data()

    purrr::walk(
      .x = c("euc", "euc.sd", "chord", "chisq", "gower", "bray"),
      .f = function(dc) {
        result <-
          run_iteration(
            data_source_run = data_run,
            bin_selection = "first",
            standardise = FALSE,
            tranform_to_proportions = TRUE,
            dissimilarity_coefficient = dc,
            time_standardisation = 500
          )

        testthat::expect_s3_class(result, "data.frame")
        testthat::expect_true(base::nrow(result) > 0)
      }
    )
  }
)

testthat::test_that(
  "run_iteration() errors when time_standardisation is 0",
  {
    data_run <-
      make_run_data()

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = 0
      ),
      "^`time_standardisation` must be a number other than 0, not 0[.]$"
    )
  }
)

testthat::test_that(
  "run_iteration() errors when time_standardisation is NA",
  {
    data_run <-
      make_run_data()

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = NA_real_
      ),
      "^`time_standardisation` must be a number other than 0, not NA[.]$"
    )
  }
)

testthat::test_that(
  "run_iteration() errors when standardise is not logical",
  {
    data_run <-
      make_run_data()

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = "yes",
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      "^`standardise` must be `TRUE` or `FALSE`, not \"yes\"[.]$"
    )
  }
)

testthat::test_that(
  "run_iteration() errors when standardise has length > 1",
  {
    data_run <-
      make_run_data()

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = base::c(TRUE, FALSE),
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      "^`standardise` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "run_iteration() errors when tranform_to_proportions is invalid",
  {
    data_run <-
      make_run_data()

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = "yes",
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      base::paste0(
        "^`tranform_to_proportions` must be `TRUE` or `FALSE`, ",
        "not \"yes\"[.]$"
      )
    )

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = base::c(TRUE, FALSE),
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      "^`tranform_to_proportions` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "run_iteration() rejects NA in standardise and tranform_to_proportions",
  {
    data_run <-
      make_run_data()

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = NA,
        tranform_to_proportions = TRUE,
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      "^`standardise` must be `TRUE` or `FALSE`, not NA[.]$"
    )

    testthat::expect_error(
      run_iteration(
        data_source_run = data_run,
        bin_selection = "first",
        standardise = FALSE,
        tranform_to_proportions = NA,
        dissimilarity_coefficient = "euc",
        time_standardisation = 500
      ),
      "^`tranform_to_proportions` must be `TRUE` or `FALSE`, not NA[.]$"
    )
  }
)

testthat::test_that(
  "run_iteration() errors when the standardisation does not succeed",
  {
    data_run <-
      make_run_data()

    # A standardisation that leaves the counts as they are
    testthat::local_mocked_bindings(
      standardise_community_data = function(
        data_source_standard,
        n_individuals
      ) {
        data_source_standard
      }
    )

    cnd_error <-
      rlang::catch_cnd(
        run_iteration(
          data_source_run = data_run,
          bin_selection = "first",
          standardise = TRUE,
          tranform_to_proportions = TRUE,
          dissimilarity_coefficient = "euc",
          time_standardisation = 500
        ),
        classes = "error"
      )

    # cli wraps long texts, so the white space is squished before matching
    testthat::expect_match(
      squish_condition_text(
        vec_text = base::conditionMessage(cnd_error)
      ),
      base::paste0(
        "^Standardising the counts to [0-9]+ individuals did not succeed[.] ",
        "x Not every Working Unit has [0-9]+ individuals afterwards[.] ",
        "i Try `standardise = FALSE`[.]$"
      )
    )
  }
)

testthat::test_that(
  "run_iteration() errors when fewer than two Working Units remain",
  {
    # One bin holds the whole record, so there is nothing to compare
    data_prepared <-
      base::suppressWarnings(
        prepare_data(
          data_source_prep = make_extracted_data(),
          working_units = "bins",
          bin_size = 1e6,
          rand = 1
        )
      )

    data_run <-
      purrr::chuck(
        util_flatten_list_by_one(data_prepared),
        1
      )

    cnd_error <-
      rlang::catch_cnd(
        run_iteration(
          data_source_run = data_run,
          bin_selection = "first",
          standardise = FALSE,
          tranform_to_proportions = TRUE,
          dissimilarity_coefficient = "euc",
          time_standardisation = 500
        ),
        classes = "error"
      )

    # cli wraps long texts, so the white space is squished before matching
    testthat::expect_identical(
      squish_condition_text(
        vec_text = base::conditionMessage(cnd_error)
      ),
      base::paste(
        "The rate of change could not be estimated.",
        "x 1 Working Unit remains, but at least two are needed.",
        "i Check that the data have at least two samples and that",
        "`bin_size` is smaller than the age range of the data."
      )
    )
  }
)

# ================================================================ #
# 3. Random-number streams                                         #
# ================================================================ #

testthat::test_that(
  "run_iteration() gives the same result for the same rng_stream",
  {
    base::set.seed(900723)

    vec_seed_user <-
      base::get(".Random.seed", envir = base::globalenv())

    data_run <-
      make_run_data()

    data_run_stream <-
      c(
        data_run,
        list(
          rng_stream = purrr::chuck(
            util_make_rng_streams(n_streams = 1, seed = 900723),
            1
          )
        )
      )

    # Different generator states before each call: only the stream
    #    should determine the random draws of the run
    list_res <-
      purrr::map(
        .x = list(
          list(data = data_run, seed = 1),
          list(data = data_run, seed = 2),
          list(data = data_run_stream, seed = 1),
          list(data = data_run_stream, seed = 2)
        ),
        .f = ~ {
          base::set.seed(purrr::chuck(.x, "seed"))

          run_iteration(
            data_source_run = purrr::chuck(.x, "data"),
            bin_selection = "random",
            standardise = TRUE,
            n_individuals = 150,
            tranform_to_proportions = TRUE,
            dissimilarity_coefficient = "euc",
            time_standardisation = 500
          )
        }
      )

    # Restore the generator of the test session
    base::assign(
      x = ".Random.seed",
      value = vec_seed_user,
      envir = base::globalenv()
    )

    # Without a stream, the result follows the generator state
    testthat::expect_false(
      base::identical(
        purrr::chuck(list_res, 1),
        purrr::chuck(list_res, 2)
      )
    )

    # With a stream, it does not
    testthat::expect_identical(
      purrr::chuck(list_res, 3),
      purrr::chuck(list_res, 4)
    )
  }
)
