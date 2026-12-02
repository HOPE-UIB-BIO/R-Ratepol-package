# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_class() returns TRUE when the class is allowed",
  {
    my_value <- 1

    testthat::expect_true(
      util_check_class(
        x = my_value,
        sel_class = base::c("NULL", "numeric")
      )
    )
  }
)

testthat::test_that(
  "util_check_class() accepts any of several classes of the object",
  {
    data_example <-
      tibble::tibble(ROC = 0.1)

    testthat::expect_true(
      util_check_class(
        x = data_example,
        sel_class = "data.frame"
      )
    )
  }
)

# ================================================================ #
# 2. Invalid input                                                 #
# ================================================================ #

testthat::test_that(
  "util_check_class() names the object and the allowed classes",
  {
    my_value <- "a"

    testthat::expect_error(
      util_check_class(
        x = my_value,
        sel_class = base::c("NULL", "numeric")
      ),
      "^`my_value` must be of class <NULL> or <numeric>, not <character>[.]$",
      class = "rlang_error"
    )
  }
)

testthat::test_that(
  "util_check_class() shows all classes of the object",
  {
    data_example <-
      tibble::tibble(ROC = 0.1)

    testthat::expect_error(
      util_check_class(
        x = data_example,
        sel_class = "matrix"
      ),
      base::paste0(
        "^`data_example` must be of class <matrix>, ",
        "not <tbl_df/tbl/data[.]frame>[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_check_class() names the calling function in the error",
  {
    check_numeric <- function(value) {
      util_check_class(
        x = value,
        sel_class = "numeric"
      )
    }

    cnd_error <-
      rlang::catch_cnd(
        check_numeric(value = "a")
      )

    testthat::expect_identical(
      base::deparse(purrr::chuck(cnd_error, "call")),
      "check_numeric(value = \"a\")"
    )
  }
)
