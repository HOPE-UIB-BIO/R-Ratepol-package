# ================================================================ #
# 1. Required arguments: input validation                          #
# ================================================================ #

testthat::test_that(
  "estimate_roc() errors on missing data_source_community",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community = ,
        data_source_age = RRatepol::example_data$sample_age[[1]],
        silent = TRUE
      ),
      "^`data_source_community` must be supplied as a <data.frame>[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on missing data_source_age",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age = ,
        silent = TRUE
      ),
      "^`data_source_age` must be supplied as a <data.frame>[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on invalid data_source_community type",
  {
    purrr::walk2(
      .x = list(NULL, "data", 123, NA, list()),
      .y = base::c("NULL", "character", "numeric", "logical", "list"),
      .f = function(bad_input, bad_class) {
        testthat::expect_error(
          estimate_roc(
            data_source_community = bad_input,
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            silent = TRUE
          ),
          base::paste0(
            "^`data_source_community` must be of class <data.frame>, ",
            "not <", bad_class, ">[.]$"
          )
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on invalid data_source_age type",
  {
    purrr::walk2(
      .x = list(NULL, "data", 123, NA, list()),
      .y = base::c("NULL", "character", "numeric", "logical", "list"),
      .f = function(bad_input, bad_class) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age = bad_input,
            silent = TRUE
          ),
          base::paste0(
            "^`data_source_age` must be of class <data.frame>, ",
            "not <", bad_class, ">[.]$"
          )
        )
      }
    )
  }
)

# ================================================================ #
# 2. Character parameter validation                                #
# ================================================================ #

testthat::test_that(
  "estimate_roc() errors on invalid smooth_method",
  {
    purrr::walk(
      .x = list(NULL, 123, NA, "bad_method"),
      .f = function(bad_val) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            smooth_method = bad_val,
            silent = TRUE
          )
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on invalid working_units",
  {
    purrr::walk(
      .x = list(NULL, 123, NA, "bad_units"),
      .f = function(bad_val) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            working_units = bad_val,
            silent = TRUE
          )
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on invalid dissimilarity_coefficient",
  {
    purrr::walk(
      .x = list(NULL, 123, NA, "bad_dc"),
      .f = function(bad_val) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            dissimilarity_coefficient = bad_val,
            silent = TRUE
          )
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on invalid bin_selection",
  {
    purrr::walk(
      .x = list(NULL, 123, NA, "bad_selection"),
      .f = function(bad_val) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            working_units = "bins",
            bin_size = 500,
            bin_selection = bad_val,
            silent = TRUE
          )
        )
      }
    )
  }
)

# ================================================================ #
# 3. Logical and numeric parameter validation                      #
# ================================================================ #

testthat::test_that(
  "estimate_roc() errors on invalid logical parameters",
  {
    vec_params <-
      c("standardise", "tranform_to_proportions")

    purrr::walk(
      .x = vec_params,
      .f = function(param) {
        base_args <-
          list(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            silent = TRUE
          )
        base_args[[param]] <- "not_logical"

        testthat::expect_error(
          base::do.call(estimate_roc, base_args)
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors on invalid numeric parameters",
  {
    vec_params <-
      c("bin_size", "time_standardisation")

    purrr::walk(
      .x = vec_params,
      .f = function(param) {
        base_args <-
          list(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            silent = TRUE
          )
        base_args[[param]] <- "not_a_number"

        testthat::expect_error(
          base::do.call(estimate_roc, base_args)
        )
      }
    )
  }
)

# ================================================================ #
# 4. Valid output: structure and column names                      #
# ================================================================ #

testthat::test_that(
  "estimate_roc() returns data.frame with expected columns",
  {
    result <-
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        smooth_method = "none",
        working_units = "levels",
        bin_size = 500,
        bin_selection = "first",
        standardise = FALSE,
        dissimilarity_coefficient = "euc",
        tranform_to_proportions = TRUE,
        rand = NULL,
        use_parallel = FALSE,
        silent = TRUE
      )

    testthat::expect_s3_class(result, "data.frame")
    testthat::expect_true(
      base::all(
        c("Working_Unit", "Age", "ROC", "ROC_up", "ROC_dw") %in%
          base::colnames(result)
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() returns data.frame for all working_units",
  {
    purrr::walk(
      .x = c("levels", "bins", "MW"),
      .f = function(wu) {
        result <-
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            smooth_method = "none",
            working_units = wu,
            bin_size = 500,
            number_of_shifts = 1,
            bin_selection = "first",
            standardise = FALSE,
            dissimilarity_coefficient = "euc",
            tranform_to_proportions = TRUE,
            rand = NULL,
            use_parallel = FALSE,
            silent = TRUE
          )

        testthat::expect_s3_class(result, "data.frame")
        testthat::expect_true(base::nrow(result) > 0)
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() returns data.frame for all dissimilarity coefficients",
  {
    purrr::walk(
      .x = c("euc", "euc.sd", "chord", "chisq", "gower", "bray"),
      .f = function(dc) {
        result <-
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            smooth_method = "none",
            working_units = "levels",
            bin_size = 500,
            bin_selection = "first",
            standardise = FALSE,
            dissimilarity_coefficient = dc,
            tranform_to_proportions = TRUE,
            rand = NULL,
            use_parallel = FALSE,
            silent = TRUE
          )

        testthat::expect_s3_class(result, "data.frame")
        testthat::expect_true(base::nrow(result) > 0)
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() returns data.frame for all smooth methods",
  {
    purrr::walk(
      .x = c("none", "m.avg", "grim", "age.w", "shep"),
      .f = function(sm) {
        result <-
          estimate_roc(
            data_source_community =
              RRatepol::example_data$pollen_data[[1]],
            data_source_age =
              RRatepol::example_data$sample_age[[1]],
            smooth_method = sm,
            smooth_n_points = 5,
            smooth_age_range = 500,
            smooth_n_max = 9,
            working_units = "levels",
            bin_size = 500,
            bin_selection = "first",
            standardise = FALSE,
            dissimilarity_coefficient = "euc",
            tranform_to_proportions = TRUE,
            rand = NULL,
            use_parallel = FALSE,
            silent = TRUE
          )

        testthat::expect_s3_class(result, "data.frame")
        testthat::expect_true(base::nrow(result) > 0)
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when standardise has length > 1",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        standardise = c(TRUE, FALSE),
        use_parallel = FALSE,
        silent = TRUE
      ),
      "^`standardise` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when tranform_to_proportions has length > 1",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        tranform_to_proportions = c(TRUE, FALSE),
        use_parallel = FALSE,
        silent = TRUE
      ),
      "^`tranform_to_proportions` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() rejects NA in standardise and tranform_to_proportions",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        standardise = NA,
        use_parallel = FALSE,
        silent = TRUE
      ),
      "^`standardise` must be `TRUE` or `FALSE`, not NA[.]$"
    )

    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        tranform_to_proportions = NA,
        use_parallel = FALSE,
        silent = TRUE
      ),
      "^`tranform_to_proportions` must be `TRUE` or `FALSE`, not NA[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when verbose has length > 1",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        verbose = c(TRUE, FALSE),
        use_parallel = FALSE,
        silent = TRUE
      ),
      "^`verbose` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when verbose is not a single TRUE or FALSE",
  {
    purrr::walk2(
      .x = base::list(NA, "no", 1),
      .y = base::c("NA", "\"no\"", "1"),
      .f = function(bad_input, bad_text) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            verbose = bad_input,
            silent = TRUE
          ),
          base::paste0(
            "^`verbose` must be `TRUE` or `FALSE`, not ", bad_text, "[.]$"
          )
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when silent is not a single TRUE or FALSE",
  {
    purrr::walk2(
      .x = base::list(NA, "no", 1),
      .y = base::c("NA", "\"no\"", "1"),
      .f = function(bad_input, bad_text) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            silent = bad_input
          ),
          base::paste0(
            "^`silent` must be `TRUE` or `FALSE`, not ", bad_text, "[.]$"
          )
        )
      }
    )

    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        silent = base::c(TRUE, FALSE)
      ),
      "^`silent` must be a single `TRUE` or `FALSE`[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when use_parallel is 0",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        use_parallel = 0,
        silent = TRUE
      ),
      base::paste0(
        "^`use_parallel` must be a positive number of cores when numeric, ",
        "not 0[.]$"
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when use_parallel is negative",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        use_parallel = -2,
        silent = TRUE
      ),
      base::paste0(
        "^`use_parallel` must be a positive number of cores when numeric, ",
        "not -2[.]$"
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when interest_threshold has length > 1",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          RRatepol::example_data$pollen_data[[1]],
        data_source_age =
          RRatepol::example_data$sample_age[[1]],
        interest_threshold = c(100, 200),
        use_parallel = FALSE,
        silent = TRUE
      ),
      base::paste0(
        "^`interest_threshold` must be `NULL` or a single number[.]",
        "\nx It has length 2[.]$"
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when smooth_n_points is even",
  {
    purrr::walk(
      .x = base::c("m.avg", "grim", "age.w"),
      .f = ~ testthat::expect_error(
        estimate_roc(
          data_source_community =
            purrr::chuck(RRatepol::example_data, "pollen_data", 1),
          data_source_age =
            purrr::chuck(RRatepol::example_data, "sample_age", 1),
          smooth_method = .x,
          smooth_n_points = 4,
          silent = TRUE
        ),
        "^`smooth_n_points` must be odd, not 4[.]$"
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when smooth_n_points is not a positive whole number",
  {
    purrr::walk(
      .x = base::c("m.avg", "grim", "age.w"),
      .f = function(sel_method) {
        testthat::expect_error(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            smooth_method = sel_method,
            smooth_n_points = 4.5,
            silent = TRUE
          ),
          "^`smooth_n_points` must be a whole number, not 4.5[.]$"
        )

        testthat::expect_error(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            smooth_method = sel_method,
            smooth_n_points = -1,
            silent = TRUE
          ),
          "^`smooth_n_points` must be positive, not -1[.]$"
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when smooth_n_max is not a whole number",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "grim",
        smooth_n_max = 9.5,
        silent = TRUE
      ),
      "^`smooth_n_max` must be a whole number, not 9.5[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when smooth_n_max is even",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "grim",
        smooth_n_max = 8,
        silent = TRUE
      ),
      "^`smooth_n_max` must be odd, not 8[.]$"
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when smooth_n_max is not above smooth_n_points",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "grim",
        smooth_n_points = 11,
        smooth_n_max = 9,
        silent = TRUE
      ),
      base::paste0(
        "^`smooth_n_max` must be larger than `smooth_n_points`[.]",
        "\nx `smooth_n_max` is 9 and `smooth_n_points` is 11[.]$"
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() errors when smooth_n_points or smooth_n_max is a vector",
  {
    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "m.avg",
        smooth_n_points = base::c(3, 5),
        silent = TRUE
      ),
      "^`smooth_n_points` must be a single number[.]\nx It has length 2[.]$"
    )

    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "grim",
        smooth_n_max = base::c(9, 11),
        silent = TRUE
      ),
      "^`smooth_n_max` must be a single number[.]\nx It has length 2[.]$"
    )
  }
)

# ================================================================ #
# 5. Parallel computation                                          #
# ================================================================ #

# Workers load the installed RRatepol, so these tests need the package
#    installed. CRAN limits checks to two cores.

testthat::test_that(
  "estimate_roc() runs with a numeric use_parallel",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    res_serial <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        rand = 4,
        use_parallel = FALSE,
        silent = TRUE
      )

    res_parallel <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        rand = 4,
        use_parallel = 2,
        silent = TRUE
      )

    testthat::expect_s3_class(res_parallel, "data.frame")

    testthat::expect_identical(
      base::colnames(res_parallel),
      base::colnames(res_serial)
    )

    testthat::expect_identical(
      base::nrow(res_parallel),
      base::nrow(res_serial)
    )
  }
)

# A numeric use_parallel once silently ran on one core. Results are now
#    identical on any number of cores, so the cluster is detected by
#    recording the number of cores passed to parallel::makeCluster().
testthat::test_that(
  "estimate_roc() numeric use_parallel runs on a cluster",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    fn_make_cluster <-
      parallel::makeCluster

    n_cores_requested <- NULL

    testthat::local_mocked_bindings(
      makeCluster = function(spec, ...) {
        n_cores_requested <<- spec

        fn_make_cluster(spec, ...)
      },
      .package = "parallel"
    )

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        standardise = TRUE,
        rand = 4,
        use_parallel = 2,
        silent = TRUE
      )

    testthat::expect_identical(n_cores_requested, 2L)
  }
)

testthat::test_that(
  "estimate_roc() use_parallel = 1 gives the single-core result",
  {
    list_res <-
      purrr::map(
        .x = list(FALSE, 1),
        .f = ~ {
          base::set.seed(900723)

          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            smooth_method = "none",
            working_units = "MW",
            bin_size = 500,
            number_of_shifts = 2,
            bin_selection = "random",
            standardise = TRUE,
            rand = 4,
            use_parallel = .x,
            silent = TRUE
          )
        }
      )

    testthat::expect_identical(
      purrr::chuck(list_res, 1),
      purrr::chuck(list_res, 2)
    )
  }
)

testthat::test_that(
  "estimate_roc() parallel results are reproducible with a seed",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    list_res <-
      purrr::map(
        .x = 1:2,
        .f = ~ {
          base::set.seed(900723)

          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            smooth_method = "none",
            working_units = "MW",
            bin_size = 500,
            number_of_shifts = 2,
            bin_selection = "random",
            rand = 4,
            use_parallel = 2,
            silent = TRUE
          )
        }
      )

    testthat::expect_identical(
      purrr::chuck(list_res, 1),
      purrr::chuck(list_res, 2)
    )
  }
)

testthat::test_that(
  "estimate_roc() parallel run leaves the main RNG kind unchanged",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    vec_rng_before <-
      base::RNGkind()

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        rand = 4,
        use_parallel = 2,
        silent = TRUE
      )

    testthat::expect_identical(base::RNGkind(), vec_rng_before)
  }
)

# The tests below start from a known generator kind and state, so that
#    they do not depend on what earlier tests left in the session. Without
#    age uncertainty, the only draw from the user's generator is the seed
#    of the run streams.
testthat::test_that(
  "estimate_roc() single-core run restores the user's generator",
  {
    vec_kind_session <-
      base::RNGkind()

    base::set.seed(900723, kind = "Mersenne-Twister")

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        standardise = TRUE,
        rand = 4,
        use_parallel = FALSE,
        silent = TRUE
      )

    vec_kind_after <-
      base::RNGkind()

    vec_seed_after <-
      base::get(".Random.seed", envir = base::globalenv())

    base::set.seed(900723, kind = "Mersenne-Twister")

    seed_streams <-
      base::sample.int(n = .Machine$integer.max, size = 1)

    vec_kind_expected <-
      base::RNGkind()

    vec_seed_expected <-
      base::get(".Random.seed", envir = base::globalenv())

    # Restore the generator kind of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    testthat::expect_identical(vec_kind_after, vec_kind_expected)

    testthat::expect_identical(vec_seed_after, vec_seed_expected)
  }
)

testthat::test_that(
  "estimate_roc() restores the user's generator after an error",
  {
    # The mocked run switches to its stream before failing, as a real run
    #    that fails after its first random draw would
    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        util_set_rng_stream(purrr::chuck(data_source_run, "rng_stream"))

        base::stop("mocked run failure")
      }
    )

    vec_kind_session <-
      base::RNGkind()

    base::set.seed(900723, kind = "Mersenne-Twister")

    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        standardise = TRUE,
        rand = 4,
        use_parallel = FALSE,
        silent = TRUE
      ),
      "mocked run failure"
    )

    vec_seed_after <-
      base::get(".Random.seed", envir = base::globalenv())

    base::set.seed(900723, kind = "Mersenne-Twister")

    seed_streams <-
      base::sample.int(n = .Machine$integer.max, size = 1)

    vec_seed_expected <-
      base::get(".Random.seed", envir = base::globalenv())

    # Restore the generator kind of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    testthat::expect_identical(vec_seed_after, vec_seed_expected)
  }
)

# The age sequences are drawn in the main session before the seed of the
#    run streams, so that they stay as in earlier versions for the same
#    seed. The draws below repeat those of prepare_data().
testthat::test_that(
  "estimate_roc() draws the stream seed right after the age sequences",
  {
    fn_make_streams <-
      util_make_rng_streams

    seed_used <- NULL

    testthat::local_mocked_bindings(
      util_make_rng_streams = function(n_streams, seed) {
        seed_used <<- seed

        fn_make_streams(n_streams = n_streams, seed = seed)
      }
    )

    data_age_uncertainty <-
      purrr::chuck(RRatepol::example_data, "age_uncertainty", 1)

    base::set.seed(900723)

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty = data_age_uncertainty,
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        standardise = TRUE,
        rand = 4,
        use_parallel = FALSE,
        silent = TRUE
      )

    base::set.seed(900723)

    vec_rows_age <-
      base::sample(
        x = base::seq_len(base::nrow(data_age_uncertainty)),
        size = 4,
        replace = TRUE
      )

    seed_expected <-
      base::sample.int(n = .Machine$integer.max, size = 1)

    testthat::expect_identical(seed_used, seed_expected)
  }
)

# Without random bin selection and rarefaction, the runs draw no random
#    numbers, so no streams are created and the user's generator advances
#    only by the age draws, as in earlier versions.
testthat::test_that(
  "estimate_roc() without random runs draws only the age sequences",
  {
    data_age_uncertainty <-
      purrr::chuck(RRatepol::example_data, "age_uncertainty", 1)

    base::set.seed(900723)

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty = data_age_uncertainty,
        smooth_method = "none",
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "first",
        standardise = FALSE,
        rand = 4,
        use_parallel = FALSE,
        silent = TRUE
      )

    vec_seed_after <-
      base::get(".Random.seed", envir = base::globalenv())

    base::set.seed(900723)

    vec_rows_age <-
      base::sample(
        x = base::seq_len(base::nrow(data_age_uncertainty)),
        size = 4,
        replace = TRUE
      )

    vec_seed_expected <-
      base::get(".Random.seed", envir = base::globalenv())

    testthat::expect_identical(vec_seed_after, vec_seed_expected)
  }
)

# Each randomisation run has its own random-number stream, so the
#    distribution of runs over cores must not change the results. R CMD
#    check allows at most two cores.
testthat::test_that(
  "estimate_roc() gives the same result on any number of cores",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    list_res <-
      purrr::map(
        .x = list(FALSE, 1, 2),
        .f = ~ {
          base::set.seed(900723)

          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            age_uncertainty =
              purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
            smooth_method = "none",
            working_units = "MW",
            bin_size = 500,
            number_of_shifts = 2,
            bin_selection = "random",
            standardise = TRUE,
            rand = 4,
            use_parallel = .x,
            silent = TRUE
          )
        }
      )

    purrr::walk(
      .x = 2:3,
      .f = ~ testthat::expect_identical(
        purrr::chuck(list_res, .x),
        purrr::chuck(list_res, 1)
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() parallel result does not depend on silent",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    data_community <-
      purrr::chuck(RRatepol::example_data, "pollen_data", 1)

    data_age <-
      purrr::chuck(RRatepol::example_data, "sample_age", 1)

    list_res <-
      purrr::map(
        .x = list(TRUE, FALSE),
        .f = ~ {
          base::set.seed(900723)

          # silent = FALSE prints progress and warns about the low number
          #    of runs; neither is checked here
          output_console <-
            utils::capture.output(
              res_run <-
                base::suppressWarnings(
                  base::suppressMessages(
                    estimate_roc(
                      data_source_community = data_community,
                      data_source_age = data_age,
                      smooth_method = "none",
                      working_units = "MW",
                      bin_size = 500,
                      number_of_shifts = 5,
                      bin_selection = "random",
                      standardise = TRUE,
                      n_individuals = 150,
                      rand = 20,
                      use_parallel = 2,
                      silent = .x
                    )
                  )
                )
            )

          res_run
        }
      )

    testthat::expect_identical(
      purrr::chuck(list_res, 1),
      purrr::chuck(list_res, 2)
    )
  }
)

# Opt-in timing test. Elapsed time depends on the load of the machine, and
#    starting the workers costs about a second, so a speed-up shows only
#    with enough runs. The test takes about 25 s and runs only when
#    the environment variable RRATEPOL_TEST_TIMING is "true":
#    Sys.setenv(RRATEPOL_TEST_TIMING = "true")
testthat::test_that(
  "estimate_roc() runs faster on 2 cores than on one",
  {
    testthat::skip_if_not(
      base::identical(base::Sys.getenv("RRATEPOL_TEST_TIMING"), "true"),
      message = "Set RRATEPOL_TEST_TIMING=true to run the timing test"
    )
    testthat::skip_on_cran()
    testthat::skip_on_ci()
    skip_if_rratepol_not_installed()

    n_cores <-
      parallel::detectCores()

    testthat::skip_if(
      base::is.na(n_cores) || n_cores < 2,
      message = "Fewer than 2 cores detected"
    )

    vec_elapsed <-
      purrr::map_dbl(
        .x = list(FALSE, 2),
        .f = ~ {
          base::set.seed(900723)

          time_run <-
            base::system.time(
              estimate_roc(
                data_source_community =
                  purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                data_source_age =
                  purrr::chuck(RRatepol::example_data, "sample_age", 1),
                age_uncertainty =
                  purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
                smooth_method = "shep",
                working_units = "MW",
                bin_size = 500,
                number_of_shifts = 5,
                standardise = TRUE,
                rand = 100,
                use_parallel = .x,
                silent = TRUE
              )
            )

          purrr::chuck(time_run, "elapsed")
        }
      )

    testthat::expect_lt(
      purrr::chuck(vec_elapsed, 2),
      0.8 * purrr::chuck(vec_elapsed, 1)
    )
  }
)

# ================================================================ #
# 6. Session settings                                              #
# ================================================================ #

testthat::test_that(
  "estimate_roc() keeps the user's progress-bar setting",
  {
    list_pb_before <-
      pbapply::pboptions(type = "txt")

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "levels",
        rand = NULL,
        use_parallel = FALSE,
        silent = TRUE
      )

    type_after <-
      purrr::chuck(pbapply::pboptions(), "type")

    pbapply::pboptions(list_pb_before)

    testthat::expect_identical(type_after, "txt")
  }
)

testthat::test_that(
  "estimate_roc() restores the progress-bar setting after an error",
  {
    testthat::local_mocked_bindings(
      run_iteration = function(...) {
        base::stop("mocked run failure")
      }
    )

    list_pb_before <-
      pbapply::pboptions(type = "txt")

    testthat::expect_error(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        smooth_method = "none",
        working_units = "levels",
        rand = NULL,
        use_parallel = FALSE,
        silent = TRUE
      ),
      "mocked run failure"
    )

    type_after <-
      purrr::chuck(pbapply::pboptions(), "type")

    pbapply::pboptions(list_pb_before)

    testthat::expect_identical(type_after, "txt")
  }
)

# The runs record the progress-bar type they see and then stop, so that
#    the type inside a run is checked without the rest of the computation.
#    "timer" is the pbapply default in interactive sessions, "none" the
#    default otherwise, and "txt" a type the user chose
testthat::test_that(
  "estimate_roc() keeps the session's progress-bar type if not silent",
  {
    vec_types_in_run <-
      c("timer", "txt", "none") %>%
      rlang::set_names() %>%
      purrr::map_chr(
        .f = ~ {
          env_record <-
            base::new.env()

          testthat::local_mocked_bindings(
            run_iteration = function(...) {
              base::assign(
                x = "type",
                value = purrr::chuck(pbapply::pboptions(), "type"),
                envir = env_record
              )
              base::stop("recorded progress-bar type")
            }
          )

          list_pb_before <-
            pbapply::pboptions(type = .x)

          output_console <-
            utils::capture.output(
              res_error <-
                base::tryCatch(
                  base::suppressMessages(
                    estimate_roc(
                      data_source_community =
                        purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                      data_source_age =
                        purrr::chuck(RRatepol::example_data, "sample_age", 1),
                      smooth_method = "none",
                      working_units = "levels",
                      rand = NULL,
                      use_parallel = FALSE,
                      silent = FALSE
                    )
                  ),
                  error = function(e) e
                )
            )

          pbapply::pboptions(list_pb_before)

          base::get(
            x = "type",
            envir = env_record
          )
        }
      )

    testthat::expect_identical(
      vec_types_in_run,
      c(timer = "timer", txt = "txt", none = "none")
    )
  }
)

testthat::test_that(
  "estimate_roc() shows no progress bar with silent = TRUE",
  {
    vec_types_in_run <-
      c("timer", "txt") %>%
      rlang::set_names() %>%
      purrr::map_chr(
        .f = ~ {
          env_record <-
            base::new.env()

          testthat::local_mocked_bindings(
            run_iteration = function(...) {
              base::assign(
                x = "type",
                value = purrr::chuck(pbapply::pboptions(), "type"),
                envir = env_record
              )
              base::stop("recorded progress-bar type")
            }
          )

          list_pb_before <-
            pbapply::pboptions(type = .x)

          res_error <-
            base::tryCatch(
              estimate_roc(
                data_source_community =
                  purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                data_source_age =
                  purrr::chuck(RRatepol::example_data, "sample_age", 1),
                smooth_method = "none",
                working_units = "levels",
                rand = NULL,
                use_parallel = FALSE,
                silent = TRUE
              ),
              error = function(e) e
            )

          pbapply::pboptions(list_pb_before)

          base::get(
            x = "type",
            envir = env_record
          )
        }
      )

    testthat::expect_identical(
      vec_types_in_run,
      c(timer = "none", txt = "none")
    )
  }
)

# Without a progress bar in the session (the pbapply default outside
#    interactive sessions), a run prints nothing to standard output; the
#    progress messages are R messages and go to standard error
testthat::test_that(
  "estimate_roc() prints no progress bar if the session has none",
  {
    list_pb_before <-
      pbapply::pboptions(type = "none")

    output_console <-
      utils::capture.output(
        res <-
          base::suppressMessages(
            estimate_roc(
              data_source_community =
                purrr::chuck(RRatepol::example_data, "pollen_data", 1),
              data_source_age =
                purrr::chuck(RRatepol::example_data, "sample_age", 1),
              smooth_method = "none",
              working_units = "levels",
              rand = NULL,
              use_parallel = FALSE,
              silent = FALSE
            )
          )
      )

    pbapply::pboptions(list_pb_before)

    testthat::expect_identical(output_console, base::character(0))
  }
)

# ================================================================ #
# 7. Single run with rand = NULL                                   #
# ================================================================ #

# rand = NULL means a single run. Settings that recommend more runs warn
#    about the low number of runs instead of failing.
testthat::test_that(
  "estimate_roc() runs a single run with rand = NULL for any setting",
  {
    list_settings <-
      list(
        list(
          age_uncertainty =
            purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
          working_units = "levels"
        ),
        list(working_units = "bins", bin_selection = "random"),
        list(working_units = "MW", bin_selection = "random"),
        list(working_units = "levels", standardise = TRUE)
      )

    purrr::walk(
      .x = list_settings,
      .f = ~ testthat::expect_s3_class(
        base::do.call(
          what = estimate_roc,
          args = base::c(
            list(
              data_source_community =
                purrr::chuck(RRatepol::example_data, "pollen_data", 1),
              data_source_age =
                purrr::chuck(RRatepol::example_data, "sample_age", 1),
              rand = NULL,
              silent = TRUE
            ),
            .x
          )
        ),
        "data.frame"
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() warns about low replication with rand = NULL",
  {
    list_settings <-
      list(
        list(working_units = "bins", bin_selection = "random"),
        list(working_units = "MW", bin_selection = "random"),
        list(working_units = "levels", standardise = TRUE)
      )

    purrr::walk(
      .x = list_settings,
      .f = ~ testthat::expect_warning(
        utils::capture.output(
          base::suppressMessages(
            base::do.call(
              what = estimate_roc,
              args = base::c(
                list(
                  data_source_community =
                    purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                  data_source_age =
                    purrr::chuck(RRatepol::example_data, "sample_age", 1),
                  rand = NULL,
                  silent = FALSE
                ),
                .x
              )
            )
          )
        ),
        "Increase `rand` to at least 100.",
        fixed = TRUE
      )
    )
  }
)

# With rand = NULL, the single run uses the point ages, so age_uncertainty
#    has no effect and the user is told so.
testthat::test_that(
  "estimate_roc() warns that age_uncertainty is unused with rand = NULL",
  {
    testthat::expect_warning(
      utils::capture.output(
        base::suppressMessages(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            age_uncertainty =
              purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
            rand = NULL,
            silent = FALSE
          )
        )
      ),
      "x `age_uncertainty` is not used with `rand = NULL`",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "estimate_roc() uses the point ages with rand = NULL",
  {
    list_res <-
      purrr::map(
        .x = list(
          purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
          NULL
        ),
        .f = ~ estimate_roc(
          data_source_community =
            purrr::chuck(RRatepol::example_data, "pollen_data", 1),
          data_source_age =
            purrr::chuck(RRatepol::example_data, "sample_age", 1),
          age_uncertainty = .x,
          working_units = "levels",
          rand = NULL,
          silent = TRUE
        )
      )

    testthat::expect_identical(
      purrr::chuck(list_res, 1),
      purrr::chuck(list_res, 2)
    )
  }
)

testthat::test_that(
  "estimate_roc() warns about low replication with age_uncertainty",
  {
    testthat::expect_warning(
      utils::capture.output(
        base::suppressMessages(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            age_uncertainty =
              purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
            rand = 4,
            silent = FALSE
          )
        )
      ),
      "`age_uncertainty` is used with only 4 runs.",
      fixed = TRUE
    )
  }
)

# ================================================================ #
# 8. Monte Carlo error                                             #
# ================================================================ #

testthat::test_that(
  "estimate_roc() returns the Monte Carlo error columns",
  {
    base::set.seed(900723)

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        working_units = "levels",
        standardise = TRUE,
        rand = 20,
        silent = TRUE
      )

    testthat::expect_named(
      res,
      c(
        "Working_Unit",
        "Age",
        "ROC",
        "ROC_up",
        "ROC_dw",
        "n_runs",
        "ROC_mc_error",
        "ROC_up_mc_error",
        "ROC_dw_mc_error"
      )
    )

    testthat::expect_identical(
      base::max(dplyr::pull(res, "n_runs")),
      20L
    )
  }
)

testthat::test_that(
  "estimate_roc() gives one run and no errors with rand = NULL",
  {
    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        working_units = "levels",
        rand = NULL,
        silent = TRUE
      )

    testthat::expect_true(base::all(dplyr::pull(res, "n_runs") == 1L))

    purrr::walk(
      .x = c("ROC_mc_error", "ROC_up_mc_error", "ROC_dw_mc_error"),
      .f = ~ testthat::expect_true(
        base::all(base::is.na(dplyr::pull(res, .x)))
      )
    )
  }
)

# The mocked runs return known RoC values for two working units, so the
#    summaries and errors can be computed directly. Working unit b has no
#    value in 30 of the 150 runs.
testthat::test_that(
  "estimate_roc() computes the Monte Carlo errors across runs",
  {
    vec_roc_a <-
      stats::qnorm(stats::ppoints(150), mean = 1, sd = 0.1)

    vec_roc_b <-
      c(base::rep(NA_real_, 30), base::seq(0.5, 1.5, length.out = 120))

    index_run <- 0

    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        index_run <<- index_run + 1

        tibble::tibble(
          label = c("a", "b"),
          res_age = c(100, 200),
          roc = c(vec_roc_a[index_run], vec_roc_b[index_run])
        )
      }
    )

    res <-
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        working_units = "levels",
        standardise = TRUE,
        rand = 150,
        silent = TRUE
      )

    testthat::expect_identical(dplyr::pull(res, "n_runs"), c(150L, 120L))

    purrr::walk2(
      .x = list(vec_roc_a, vec_roc_b),
      .y = 1:2,
      .f = ~ {
        data_row <-
          dplyr::slice(res, .y)

        # The summaries themselves are unchanged
        testthat::expect_equal(
          dplyr::pull(data_row, "ROC"),
          stats::median(.x, na.rm = TRUE),
          tolerance = 1e-8
        )

        testthat::expect_equal(
          base::unname(dplyr::pull(data_row, "ROC_up")),
          base::unname(stats::quantile(.x, 0.975, na.rm = TRUE)),
          tolerance = 1e-8
        )

        testthat::expect_equal(
          base::unname(dplyr::pull(data_row, "ROC_dw")),
          base::unname(stats::quantile(.x, 0.025, na.rm = TRUE)),
          tolerance = 1e-8
        )

        testthat::expect_equal(
          dplyr::pull(data_row, "ROC_mc_error"),
          util_estimate_quantile_se(vec_values = .x, prob = 0.5),
          tolerance = 1e-8
        )

        testthat::expect_equal(
          dplyr::pull(data_row, "ROC_up_mc_error"),
          util_estimate_quantile_se(vec_values = .x, prob = 0.975),
          tolerance = 1e-8
        )

        testthat::expect_equal(
          dplyr::pull(data_row, "ROC_dw_mc_error"),
          util_estimate_quantile_se(vec_values = .x, prob = 0.025),
          tolerance = 1e-8
        )
      }
    )
  }
)

# The tests below mock the runs (fast, known values) and, except the
#    last one, the recommendation, and collect all warnings of the call.
#    The warning compares the unrounded 90th percentile of the runs needed
#    with rand.
testthat::test_that(
  "estimate_roc() warns when more runs are recommended",
  {
    runs_needed_p90 <- 450

    rand_recommended <- 500

    list_received <- list()

    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        tibble::tibble(label = "a", res_age = 100, roc = 1)
      },
      util_recommend_rand = function(data_source, tolerance) {
        list_received <<-
          list(
            col_names = base::names(data_source),
            tolerance = tolerance
          )

        list(
          rand_recommended = rand_recommended,
          runs_needed_p90 = runs_needed_p90,
          data_mc_error = tibble::tibble()
        )
      }
    )

    # rand, the unrounded 90th percentile, and the recommendation of the
    #    mock: well above rand; just above rand within the same 100 runs
    #    (110 runs while 134 are needed); and just below the next 100
    list_settings <-
      list(
        list(rand = 100, runs_needed_p90 = 450, rand_recommended = 500),
        list(rand = 110, runs_needed_p90 = 133.1, rand_recommended = 200),
        list(rand = 150, runs_needed_p90 = 190, rand_recommended = 200)
      )

    purrr::walk(
      .x = list_settings,
      .f = ~ {
        runs_needed_p90 <<- purrr::chuck(.x, "runs_needed_p90")

        rand_recommended <<- purrr::chuck(.x, "rand_recommended")

        vec_warnings <- character(0)

        output_console <-
          utils::capture.output(
            base::withCallingHandlers(
              base::suppressMessages(
                estimate_roc(
                  data_source_community =
                    purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                  data_source_age =
                    purrr::chuck(RRatepol::example_data, "sample_age", 1),
                  working_units = "levels",
                  standardise = TRUE,
                  rand = purrr::chuck(.x, "rand"),
                  silent = FALSE
                )
              ),
              warning = function(w) {
                vec_warnings <<- c(vec_warnings, base::conditionMessage(w))
                base::invokeRestart("muffleWarning")
              }
            )
          )

        testthat::expect_true(
          base::any(
            base::grepl(
              base::paste0(
                "in at least 10 % of the assessed Working Units. i About ",
                purrr::chuck(.x, "rand_recommended"),
                " randomisation runs (`rand`) are recommended"
              ),
              squish_condition_text(vec_warnings),
              fixed = TRUE
            )
          )
        )
      }
    )

    # The recommendation is computed from the full result with the
    #    default tolerance
    testthat::expect_true(
      base::all(
        c(
          "Working_Unit",
          "ROC",
          "ROC_up",
          "ROC_dw",
          "n_runs",
          "ROC_mc_error",
          "ROC_up_mc_error",
          "ROC_dw_mc_error"
        ) %in%
          purrr::chuck(list_received, "col_names")
      )
    )

    testthat::expect_equal(purrr::chuck(list_received, "tolerance"), 0.10)
  }
)

testthat::test_that(
  "estimate_roc() gives no recommendation when not needed",
  {
    n_calls <- 0

    runs_needed_p90 <- 100

    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        tibble::tibble(label = "a", res_age = 100, roc = 1)
      },
      util_recommend_rand = function(...) {
        n_calls <<- n_calls + 1

        list(
          rand_recommended =
            base::max(100, base::ceiling(runs_needed_p90 / 100) * 100),
          runs_needed_p90 = runs_needed_p90,
          data_mc_error = tibble::tibble()
        )
      }
    )

    # rand, silent, and the unrounded 90th percentile of the mock in each
    #    call: enough runs (although the rounded recommendation is 200),
    #    exactly enough runs, no estimate, silent, and fewer than 100 runs
    list_settings <-
      list(
        list(rand = 150, silent = FALSE, runs_needed_p90 = 120),
        list(rand = 150, silent = FALSE, runs_needed_p90 = 150),
        list(rand = 150, silent = FALSE, runs_needed_p90 = NA_real_),
        list(rand = 150, silent = TRUE, runs_needed_p90 = 450),
        list(rand = 50, silent = FALSE, runs_needed_p90 = 450)
      )

    vec_n_calls_expected <- c(1, 1, 1, 0, 0)

    purrr::walk2(
      .x = list_settings,
      .y = vec_n_calls_expected,
      .f = ~ {
        n_calls <<- 0

        runs_needed_p90 <<- purrr::chuck(.x, "runs_needed_p90")

        vec_warnings <- character(0)

        output_console <-
          utils::capture.output(
            base::withCallingHandlers(
              base::suppressMessages(
                estimate_roc(
                  data_source_community =
                    purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                  data_source_age =
                    purrr::chuck(RRatepol::example_data, "sample_age", 1),
                  working_units = "levels",
                  standardise = TRUE,
                  rand = purrr::chuck(.x, "rand"),
                  silent = purrr::chuck(.x, "silent")
                )
              ),
              warning = function(w) {
                vec_warnings <<- c(vec_warnings, base::conditionMessage(w))
                base::invokeRestart("muffleWarning")
              }
            )
          )

        testthat::expect_false(
          base::any(base::grepl("are recommended", vec_warnings))
        )

        testthat::expect_equal(n_calls, .y)
      }
    )
  }
)

# With the real recommendation: a heavy-tailed working unit needs more
#    than the 150 runs used, a narrow one does not. The warning gives the
#    same number as check_rand() on the result.
testthat::test_that(
  "estimate_roc() warns with the recommendation of check_rand()",
  {
    vec_roc <- NULL

    index_run <- 0

    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        index_run <<- index_run + 1

        tibble::tibble(label = "a", res_age = 100, roc = vec_roc[index_run])
      }
    )

    list_roc <-
      list(
        stats::qlnorm(stats::ppoints(150), meanlog = 0, sdlog = 1.5),
        stats::qnorm(stats::ppoints(150), mean = 1, sd = 0.1)
      )

    purrr::walk2(
      .x = list_roc,
      .y = c(TRUE, FALSE),
      .f = ~ {
        vec_roc <<- .x

        index_run <<- 0

        vec_warnings <- character(0)

        output_console <-
          utils::capture.output(
            data_roc <-
              base::withCallingHandlers(
                base::suppressMessages(
                  estimate_roc(
                    data_source_community =
                      purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                    data_source_age =
                      purrr::chuck(RRatepol::example_data, "sample_age", 1),
                    working_units = "levels",
                    standardise = TRUE,
                    rand = 150,
                    silent = FALSE
                  )
                ),
                warning = function(w) {
                  vec_warnings <<-
                    c(vec_warnings, base::conditionMessage(w))
                  base::invokeRestart("muffleWarning")
                }
              )
          )

        rand_recommended <-
          check_rand(data_source = data_roc, silent = TRUE) %>%
          purrr::chuck("rand_recommended")

        is_warned <-
          base::any(
            base::grepl(
              base::paste0(
                "About ",
                base::format(rand_recommended, scientific = FALSE),
                " randomisation runs (`rand`) are recommended"
              ),
              squish_condition_text(vec_warnings),
              fixed = TRUE
            )
          )

        testthat::expect_identical(is_warned, .y)

        testthat::expect_identical(rand_recommended > 150, .y)
      }
    )
  }
)

# ================================================================ #
# 9. Seed                                                          #
# ================================================================ #

# Each setting of build_random_settings_fixture() has one source of
#    random draws: age sequences, random bin selection, or rarefaction.
#    The session generator is set to different states before calls that
#    must give the same result, so that only the seed can make them equal.
testthat::test_that(
  "estimate_roc() rejects an invalid seed",
  {
    list_args <-
      purrr::chuck(build_random_settings_fixture(), "rarefaction")

    # Class, number of values, whole number, and range
    purrr::walk2(
      .x = list(
        "900723",
        TRUE,
        NA,
        base::numeric(0),
        c(1, 2),
        NA_real_,
        1.5,
        Inf,
        2^31,
        -2^31
      ),
      .y = base::c(
        "^`seed` must be of class <NULL>, <numeric>, or <integer>, not ",
        "^`seed` must be of class <NULL>, <numeric>, or <integer>, not ",
        "^`seed` must be of class <NULL>, <numeric>, or <integer>, not ",
        "^`seed` must be a single whole number[.]$",
        "^`seed` must be a single whole number[.]$",
        "^`seed` must be a whole number, not NA[.]$",
        "^`seed` must be a whole number, not 1.5[.]$",
        "^`seed` must be between -2147483647 and 2147483647, not Inf[.]$",
        "^`seed` must be between -2147483647 and 2147483647, not 2147483648",
        "^`seed` must be between -2147483647 and 2147483647, not -2147483648"
      ),
      .f = ~ testthat::expect_error(
        rlang::exec(
          .fn = estimate_roc,
          !!!list_args,
          seed = .x,
          silent = TRUE
        ),
        .y
      )
    )
  }
)

testthat::test_that(
  "estimate_roc() accepts an integer and a negative seed",
  {
    list_args <-
      purrr::chuck(build_random_settings_fixture(), "rarefaction")

    base::set.seed(1)

    res_numeric <-
      rlang::exec(
        .fn = estimate_roc,
        !!!list_args,
        seed = 900723,
        silent = TRUE
      )

    base::set.seed(2)

    res_integer <-
      rlang::exec(
        .fn = estimate_roc,
        !!!list_args,
        seed = 900723L,
        silent = TRUE
      )

    res_negative <-
      rlang::exec(
        .fn = estimate_roc,
        !!!list_args,
        seed = -purrr::chuck(base::.Machine, "integer.max"),
        silent = TRUE
      )

    testthat::expect_identical(res_integer, res_numeric)

    testthat::expect_s3_class(res_negative, "tbl_df")
  }
)

testthat::test_that(
  "estimate_roc() gives the same result for the same seed",
  {
    purrr::walk(
      .x = build_random_settings_fixture(),
      .f = ~ {
        base::set.seed(1)

        res_first <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 900723,
            silent = TRUE
          )

        base::set.seed(2)

        vec_draws <-
          stats::runif(n = 3)

        res_second <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 900723,
            silent = TRUE
          )

        testthat::expect_identical(res_second, res_first)
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() gives different results for different seeds",
  {
    purrr::walk(
      .x = build_random_settings_fixture(),
      .f = ~ {
        base::set.seed(1)

        res_seed_1 <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 1,
            silent = TRUE
          )

        base::set.seed(1)

        res_seed_2 <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 2,
            silent = TRUE
          )

        testthat::expect_false(base::identical(res_seed_1, res_seed_2))
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() seed result does not depend on the generator kind",
  {
    vec_kind_session <-
      base::RNGkind()

    list_settings <-
      build_random_settings_fixture()

    list_res_default <-
      purrr::map(
        .x = list_settings,
        .f = ~ {
          base::set.seed(
            seed = 1,
            kind = "Mersenne-Twister",
            normal.kind = "Inversion",
            sample.kind = "Rejection"
          )

          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 900723,
            silent = TRUE
          )
        }
      )

    list_res_other_kind <-
      purrr::map(
        .x = list_settings,
        .f = ~ {
          base::suppressWarnings(
            base::set.seed(
              seed = 1,
              kind = "Wichmann-Hill",
              normal.kind = "Box-Muller",
              sample.kind = "Rounding"
            )
          )

          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 900723,
            silent = TRUE
          )
        }
      )

    # Restore the generator kind of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    testthat::expect_identical(list_res_other_kind, list_res_default)
  }
)

# With R's default generator, seed = x and set.seed(x) before a call with
#    seed = NULL draw the same random numbers
testthat::test_that(
  "estimate_roc() seed gives the same result as set.seed()",
  {
    vec_kind_session <-
      base::RNGkind()

    list_settings <-
      build_random_settings_fixture()

    list_res_set_seed <-
      purrr::map(
        .x = list_settings,
        .f = ~ {
          base::set.seed(
            seed = 900723,
            kind = "Mersenne-Twister",
            normal.kind = "Inversion",
            sample.kind = "Rejection"
          )

          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = NULL,
            silent = TRUE
          )
        }
      )

    list_res_seed <-
      purrr::map(
        .x = list_settings,
        .f = ~ {
          base::set.seed(1)

          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            seed = 900723,
            silent = TRUE
          )
        }
      )

    # Restore the generator kind of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    testthat::expect_identical(list_res_seed, list_res_set_seed)
  }
)

testthat::test_that(
  "estimate_roc() seed result does not depend on silent",
  {
    purrr::walk(
      .x = build_random_settings_fixture(),
      .f = ~ {
        list_args <- .x

        base::set.seed(1)

        res_silent <-
          rlang::exec(
            .fn = estimate_roc,
            !!!list_args,
            seed = 900723,
            silent = TRUE
          )

        base::set.seed(2)

        # silent = FALSE prints progress and warns about the low number of
        #    runs; neither is checked here
        output_console <-
          utils::capture.output(
            res_verbose <-
              base::suppressWarnings(
                base::suppressMessages(
                  rlang::exec(
                    .fn = estimate_roc,
                    !!!list_args,
                    seed = 900723,
                    silent = FALSE
                  )
                )
              )
          )

        testthat::expect_identical(res_verbose, res_silent)
      }
    )
  }
)

# Workers load the installed RRatepol. R CMD check allows at most two
#    cores.
testthat::test_that(
  "estimate_roc() seed result does not depend on the number of cores",
  {
    testthat::skip_on_cran()
    skip_if_rratepol_not_installed()

    purrr::walk(
      .x = build_random_settings_fixture(),
      .f = ~ {
        base::set.seed(1)

        res_single_core <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            use_parallel = FALSE,
            seed = 900723,
            silent = TRUE
          )

        base::set.seed(2)

        res_two_cores <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            use_parallel = 2,
            seed = 900723,
            silent = TRUE
          )

        testthat::expect_identical(res_two_cores, res_single_core)
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() with a seed leaves the session generator unchanged",
  {
    purrr::walk(
      .x = build_random_settings_fixture(),
      .f = ~ {
        base::set.seed(900723)

        vec_kind_before <-
          base::RNGkind()

        vec_seed_before <-
          base::get(".Random.seed", envir = base::globalenv())

        res <-
          rlang::exec(
            .fn = estimate_roc,
            !!!.x,
            use_parallel = FALSE,
            seed = 1,
            silent = TRUE
          )

        testthat::expect_identical(base::RNGkind(), vec_kind_before)

        testthat::expect_identical(
          base::get(".Random.seed", envir = base::globalenv()),
          vec_seed_before
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() with a seed keeps a non-default generator kind",
  {
    vec_kind_session <-
      base::RNGkind()

    base::suppressWarnings(
      base::set.seed(
        seed = 900723,
        kind = "Wichmann-Hill",
        normal.kind = "Box-Muller",
        sample.kind = "Rounding"
      )
    )

    vec_kind_before <-
      base::RNGkind()

    vec_seed_before <-
      base::get(".Random.seed", envir = base::globalenv())

    res <-
      rlang::exec(
        .fn = estimate_roc,
        !!!purrr::chuck(build_random_settings_fixture(), "bin_selection"),
        use_parallel = FALSE,
        seed = 1,
        silent = TRUE
      )

    vec_kind_after <-
      base::RNGkind()

    vec_seed_after <-
      base::get(".Random.seed", envir = base::globalenv())

    # Restore the generator kind of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    testthat::expect_identical(vec_kind_after, vec_kind_before)

    testthat::expect_identical(vec_seed_after, vec_seed_before)
  }
)

# A fresh R session has no .Random.seed until the first random draw. A call
#    with a seed must then leave none behind and keep the generator kind.
testthat::test_that(
  "estimate_roc() with a seed leaves no seed behind when there was none",
  {
    vec_kind_session <-
      base::RNGkind()

    vec_seed_session <-
      base::get(".Random.seed", envir = base::globalenv())

    list_flag_seed_after <-
      purrr::map(
        .x = build_random_settings_fixture(),
        .f = ~ {
          base::set.seed(
            seed = 900723,
            kind = "Mersenne-Twister",
            normal.kind = "Inversion",
            sample.kind = "Rejection"
          )

          base::rm(".Random.seed", envir = base::globalenv())

          res <-
            rlang::exec(
              .fn = estimate_roc,
              !!!.x,
              use_parallel = FALSE,
              seed = 1,
              silent = TRUE
            )

          base::exists(
            x = ".Random.seed",
            envir = base::globalenv(),
            inherits = FALSE
          )
        }
      )

    vec_kind_after <-
      base::RNGkind()

    # Restore the generator of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    base::assign(
      x = ".Random.seed",
      value = vec_seed_session,
      envir = base::globalenv()
    )

    purrr::walk(
      .x = list_flag_seed_after,
      .f = ~ testthat::expect_false(.x)
    )

    testthat::expect_identical(
      vec_kind_after,
      c("Mersenne-Twister", "Inversion", "Rejection")
    )
  }
)

testthat::test_that(
  "estimate_roc() with a seed restores the generator after an error",
  {
    # The mocked run switches to its stream before failing, as a real run
    #    that fails after its first random draw would
    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        util_set_rng_stream(purrr::chuck(data_source_run, "rng_stream"))

        base::stop("mocked run failure")
      }
    )

    base::set.seed(900723)

    vec_kind_before <-
      base::RNGkind()

    vec_seed_before <-
      base::get(".Random.seed", envir = base::globalenv())

    testthat::expect_error(
      rlang::exec(
        .fn = estimate_roc,
        !!!purrr::chuck(build_random_settings_fixture(), "bin_selection"),
        use_parallel = FALSE,
        seed = 1,
        silent = TRUE
      ),
      "mocked run failure"
    )

    testthat::expect_identical(base::RNGkind(), vec_kind_before)

    testthat::expect_identical(
      base::get(".Random.seed", envir = base::globalenv()),
      vec_seed_before
    )
  }
)

testthat::test_that(
  "estimate_roc() with a seed keeps a non-default kind after an error",
  {
    # The mocked run switches to its stream before failing, as a real run
    #    that fails after its first random draw would
    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        util_set_rng_stream(purrr::chuck(data_source_run, "rng_stream"))

        base::stop("mocked run failure")
      }
    )

    vec_kind_session <-
      base::RNGkind()

    base::suppressWarnings(
      base::set.seed(
        seed = 900723,
        kind = "Wichmann-Hill",
        normal.kind = "Box-Muller",
        sample.kind = "Rounding"
      )
    )

    vec_kind_before <-
      base::RNGkind()

    vec_seed_before <-
      base::get(".Random.seed", envir = base::globalenv())

    testthat::expect_error(
      rlang::exec(
        .fn = estimate_roc,
        !!!purrr::chuck(build_random_settings_fixture(), "bin_selection"),
        use_parallel = FALSE,
        seed = 1,
        silent = TRUE
      ),
      "mocked run failure"
    )

    vec_kind_after <-
      base::RNGkind()

    vec_seed_after <-
      base::get(".Random.seed", envir = base::globalenv())

    # Restore the generator kind of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    testthat::expect_identical(vec_kind_after, vec_kind_before)

    testthat::expect_identical(vec_seed_after, vec_seed_before)
  }
)

# Without .Random.seed before the call (a fresh R session), a call with a
#    seed that errors must leave none behind and keep the generator kind
testthat::test_that(
  "estimate_roc() with a seed leaves no seed behind after an error",
  {
    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        util_set_rng_stream(purrr::chuck(data_source_run, "rng_stream"))

        base::stop("mocked run failure")
      }
    )

    vec_kind_session <-
      base::RNGkind()

    vec_seed_session <-
      base::get(".Random.seed", envir = base::globalenv())

    base::suppressWarnings(
      base::set.seed(
        seed = 900723,
        kind = "Wichmann-Hill",
        normal.kind = "Box-Muller",
        sample.kind = "Rounding"
      )
    )

    base::rm(".Random.seed", envir = base::globalenv())

    testthat::expect_error(
      rlang::exec(
        .fn = estimate_roc,
        !!!purrr::chuck(build_random_settings_fixture(), "bin_selection"),
        use_parallel = FALSE,
        seed = 1,
        silent = TRUE
      ),
      "mocked run failure"
    )

    flag_seed_after <-
      base::exists(
        x = ".Random.seed",
        envir = base::globalenv(),
        inherits = FALSE
      )

    vec_kind_after <-
      base::RNGkind()

    # Restore the generator of the test session
    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind_session, 1),
        normal.kind = purrr::chuck(vec_kind_session, 2),
        sample.kind = purrr::chuck(vec_kind_session, 3)
      )
    )

    base::assign(
      x = ".Random.seed",
      value = vec_seed_session,
      envir = base::globalenv()
    )

    testthat::expect_false(flag_seed_after)

    testthat::expect_identical(
      vec_kind_after,
      c("Wichmann-Hill", "Box-Muller", "Rounding")
    )
  }
)

# ================================================================ #
# 10. Console output                                               #
# ================================================================ #

# Time stamps and the run time are scrubbed, because they change from run
#    to run. The progress bar is switched off, because its default depends
#    on whether the session is interactive
testthat::test_that(
  "estimate_roc() reports its settings and warnings",
  {
    list_pb_before <-
      pbapply::pboptions(type = "none")

    testthat::expect_snapshot(
      base::invisible(
        estimate_roc(
          data_source_community =
            purrr::chuck(RRatepol::example_data, "pollen_data", 1),
          data_source_age =
            purrr::chuck(RRatepol::example_data, "sample_age", 1),
          working_units = "MW",
          bin_selection = "random",
          standardise = TRUE,
          n_individuals = 150,
          time_standardisation = 250,
          rand = 10,
          use_parallel = FALSE,
          seed = 900723
        )
      ),
      transform = scrub_console_output
    )

    pbapply::pboptions(list_pb_before)
  }
)

testthat::test_that(
  "estimate_roc() with verbose = TRUE reports each step",
  {
    list_pb_before <-
      pbapply::pboptions(type = "none")

    testthat::expect_snapshot(
      base::invisible(
        estimate_roc(
          data_source_community =
            purrr::chuck(RRatepol::example_data, "pollen_data", 1),
          data_source_age =
            purrr::chuck(RRatepol::example_data, "sample_age", 1),
          smooth_method = "grim",
          working_units = "levels",
          rand = NULL,
          use_parallel = FALSE,
          verbose = TRUE
        )
      ),
      transform = scrub_console_output
    )

    pbapply::pboptions(list_pb_before)
  }
)

testthat::test_that(
  "estimate_roc() reports the first sample of each bin",
  {
    text_messages <-
      testthat::capture_messages(
        utils::capture.output(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            working_units = "bins",
            bin_selection = "first",
            use_parallel = FALSE
          )
        )
      ) %>%
      squish_condition_text()

    testthat::expect_match(
      text_messages,
      "Bin selection: the first sample in each bin.",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "estimate_roc() with verbose = TRUE says when rand is not needed",
  {
    text_messages <-
      testthat::capture_messages(
        utils::capture.output(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            working_units = "levels",
            rand = 10,
            use_parallel = FALSE,
            verbose = TRUE
          )
        )
      ) %>%
      squish_condition_text()

    testthat::expect_match(
      text_messages,
      base::paste(
        "Randomisation is not needed with these settings; `rand` was set",
        "to `NULL`."
      ),
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "estimate_roc() warns that proportions are not used for one taxon",
  {
    data_one_taxon <-
      purrr::chuck(RRatepol::example_data, "pollen_data", 1) %>%
      dplyr::select(1:2)

    text_warnings <-
      testthat::capture_warnings(
        utils::capture.output(
          base::suppressMessages(
            estimate_roc(
              data_source_community = data_one_taxon,
              data_source_age =
                purrr::chuck(RRatepol::example_data, "sample_age", 1),
              working_units = "levels",
              use_parallel = FALSE
            )
          )
        )
      ) %>%
      squish_condition_text()

    testthat::expect_match(
      text_warnings,
      base::paste(
        "x The community data contain only one taxon, so proportions would",
        "give RoC values of zero. i `tranform_to_proportions` was set to",
        "`FALSE`."
      ),
      fixed = TRUE
    )
  }
)

# With silent = FALSE and verbose = TRUE, the three settings together
#    give every message and warning of estimate_roc() and extract_data(),
#    except the Monte Carlo warning, which the next test covers
testthat::test_that(
  "estimate_roc() with silent = TRUE prints nothing",
  {
    data_community_renamed <-
      purrr::chuck(RRatepol::example_data, "pollen_data", 1) %>%
      dplyr::rename(sample.id = "sample_id")

    data_community_renamed[2, 3] <- NA

    data_age_renamed <-
      purrr::chuck(RRatepol::example_data, "sample_age", 1) %>%
      dplyr::rename(sample.id = "sample_id")

    data_age_renamed[4, "age"] <- NA

    testthat::expect_silent(
      estimate_roc(
        data_source_community = data_community_renamed,
        data_source_age = data_age_renamed,
        age_uncertainty =
          purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
        smooth_method = "grim",
        working_units = "MW",
        bin_selection = "random",
        standardise = TRUE,
        n_individuals = 150,
        time_standardisation = 250,
        rand = 10,
        use_parallel = FALSE,
        seed = 900723,
        verbose = TRUE,
        silent = TRUE
      )
    )

    # One taxon, and age uncertainty that a single run does not use
    data_one_taxon <-
      purrr::chuck(RRatepol::example_data, "pollen_data", 1) %>%
      dplyr::select(1:2)

    testthat::expect_silent(
      estimate_roc(
        data_source_community = data_one_taxon,
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        age_uncertainty =
          purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
        working_units = "levels",
        rand = NULL,
        use_parallel = FALSE,
        verbose = TRUE,
        silent = TRUE
      )
    )

    # Selective binning with the first sample, which needs no randomisation
    testthat::expect_silent(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        working_units = "bins",
        bin_selection = "first",
        rand = 10,
        use_parallel = FALSE,
        verbose = TRUE,
        silent = TRUE
      )
    )
  }
)

# The mocked runs are those that give the Monte Carlo warning in
#    "estimate_roc() warns with the recommendation of check_rand()"
testthat::test_that(
  "estimate_roc() with silent = TRUE hides the Monte Carlo warning",
  {
    vec_roc <-
      stats::qlnorm(
        p = stats::ppoints(n = 150),
        meanlog = 0,
        sdlog = 1.5
      )

    index_run <- 0

    testthat::local_mocked_bindings(
      run_iteration = function(data_source_run, ...) {
        index_run <<- index_run + 1

        tibble::tibble(
          label = "a",
          res_age = 100,
          roc = vec_roc[index_run]
        )
      }
    )

    testthat::expect_silent(
      estimate_roc(
        data_source_community =
          purrr::chuck(RRatepol::example_data, "pollen_data", 1),
        data_source_age =
          purrr::chuck(RRatepol::example_data, "sample_age", 1),
        working_units = "levels",
        standardise = TRUE,
        rand = 150,
        silent = TRUE
      )
    )
  }
)

# With several runs, the settings of the runs are named once, before the
#    progress bar, not in each run
testthat::test_that(
  "estimate_roc() with verbose = TRUE names the run settings once",
  {
    list_expected <-
      base::list(
        "euc" = "Euclidean distance",
        "euc.sd" = "standardised Euclidean distance",
        "chord" = "chord distance",
        "chisq" = "chi-squared coefficient",
        "gower" = "Gower's distance",
        "bray" = "Bray-Curtis dissimilarity"
      )

    purrr::iwalk(
      .x = list_expected,
      .f = ~ {
        sel_name <- .x
        sel_coefficient <- .y

        vec_messages <-
          testthat::capture_messages(
            utils::capture.output(
              base::suppressWarnings(
                estimate_roc(
                  data_source_community =
                    purrr::chuck(RRatepol::example_data, "pollen_data", 1),
                  data_source_age =
                    purrr::chuck(RRatepol::example_data, "sample_age", 1),
                  working_units = "MW",
                  dissimilarity_coefficient = sel_coefficient,
                  rand = 2,
                  use_parallel = FALSE,
                  seed = 900723,
                  verbose = TRUE
                )
              )
            )
          )

        testthat::expect_identical(
          base::sum(
            base::grepl(
              pattern = base::paste0(
                "Dissimilarity coefficient: ",
                sel_name,
                "."
              ),
              x = vec_messages,
              fixed = TRUE
            )
          ),
          1L
        )

        testthat::expect_identical(
          base::sum(
            base::grepl(
              pattern = "Converting the community data to proportions.",
              x = vec_messages,
              fixed = TRUE
            )
          ),
          1L
        )
      }
    )
  }
)

testthat::test_that(
  "estimate_roc() with verbose = TRUE mentions proportions only if used",
  {
    vec_messages <-
      testthat::capture_messages(
        utils::capture.output(
          estimate_roc(
            data_source_community =
              purrr::chuck(RRatepol::example_data, "pollen_data", 1),
            data_source_age =
              purrr::chuck(RRatepol::example_data, "sample_age", 1),
            working_units = "levels",
            tranform_to_proportions = FALSE,
            use_parallel = FALSE,
            verbose = TRUE
          )
        )
      )

    testthat::expect_false(
      base::any(
        base::grepl(
          pattern = "proportions",
          x = vec_messages,
          fixed = TRUE
        )
      )
    )
  }
)
