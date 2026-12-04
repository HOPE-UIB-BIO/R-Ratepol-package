# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_vector_values() returns TRUE for an allowed value",
  {
    sel_method <- "bins"

    testthat::expect_true(
      util_check_vector_values(
        x = sel_method,
        var_list = base::c("levels", "bins", "MW")
      )
    )
  }
)

# ================================================================ #
# 2. Invalid input                                                 #
# ================================================================ #

testthat::test_that(
  "util_check_vector_values() names the object and the allowed values",
  {
    sel_method <- "binning"

    testthat::expect_error(
      util_check_vector_values(
        x = sel_method,
        var_list = base::c("levels", "bins", "MW")
      ),
      base::paste0(
        "^`sel_method` must be one of \"levels\", \"bins\", or \"MW\", ",
        "not \"binning\"[.]$"
      ),
      class = "rlang_error"
    )
  }
)

testthat::test_that(
  "util_check_vector_values() names a single allowed value",
  {
    sel_method <- "bins"

    testthat::expect_error(
      util_check_vector_values(
        x = sel_method,
        var_list = "levels"
      ),
      "^`sel_method` must be \"levels\", not \"bins\"[.]$"
    )
  }
)

testthat::test_that(
  "util_check_vector_values() shows no value for several values",
  {
    vec_methods <-
      base::c("binning", "windows")

    testthat::expect_error(
      util_check_vector_values(
        x = vec_methods,
        var_list = base::c("levels", "bins", "MW")
      ),
      "^`vec_methods` must be one of \"levels\", \"bins\", or \"MW\"[.]$"
    )
  }
)

testthat::test_that(
  "util_check_vector_values() names the calling function in the error",
  {
    check_method <- function(method) {
      util_check_vector_values(
        x = method,
        var_list = base::c("a", "b")
      )
    }

    cnd_error <-
      rlang::catch_cnd(
        check_method(method = "c")
      )

    testthat::expect_identical(
      base::deparse(purrr::chuck(cnd_error, "call")),
      "check_method(method = \"c\")"
    )
  }
)
