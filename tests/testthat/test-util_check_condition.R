# ================================================================ #
# 1. Valid input                                                   #
# ================================================================ #

testthat::test_that(
  "util_check_condition() returns TRUE invisibly when the check passes",
  {
    testthat::expect_invisible(
      util_check_condition(
        condition = TRUE,
        msg = "Not shown."
      )
    )

    testthat::expect_true(
      util_check_condition(
        condition = 1 < 2,
        msg = "Not shown."
      )
    )
  }
)

# ================================================================ #
# 2. Errors                                                        #
# ================================================================ #

testthat::test_that(
  "util_check_condition() stops unless the condition is a single TRUE",
  {
    purrr::walk(
      .x = base::list(FALSE, NA, base::c(TRUE, TRUE), base::logical(0)),
      .f = ~ testthat::expect_error(
        util_check_condition(
          condition = .x,
          msg = "The check failed."
        ),
        "^The check failed[.]$",
        class = "rlang_error"
      )
    )
  }
)

testthat::test_that(
  "util_check_condition() evaluates the markup in the calling function",
  {
    n_points <- 4

    testthat::expect_error(
      util_check_condition(
        condition = n_points %% 2 == 1,
        msg = "{.arg smooth_n_points} must be odd, not {.val {n_points}}."
      ),
      "^`smooth_n_points` must be odd, not 4[.]$"
    )
  }
)

testthat::test_that(
  "util_check_condition() turns named elements into bullets",
  {
    testthat::expect_error(
      util_check_condition(
        condition = FALSE,
        msg = base::c(
          "Main text.",
          "i" = "Information.",
          "x" = "Problem."
        )
      ),
      "^Main text[.]\ni Information[.]\nx Problem[.]$"
    )
  }
)

testthat::test_that(
  "util_check_condition() names the calling function in the error",
  {
    check_positive <- function(value) {
      util_check_condition(
        condition = value > 0,
        msg = "{.arg value} must be above zero."
      )
    }

    cnd_error <-
      rlang::catch_cnd(
        check_positive(value = -1)
      )

    testthat::expect_identical(
      base::deparse(purrr::chuck(cnd_error, "call")),
      "check_positive(value = -1)"
    )
  }
)

testthat::test_that(
  "util_check_condition() checks its own arguments",
  {
    testthat::expect_error(
      util_check_condition(
        condition = FALSE,
        msg = 1
      ),
      "^`msg` must be a character vector with at least one value[.]$"
    )

    testthat::expect_error(
      util_check_condition(
        condition = FALSE,
        msg = "Not shown.",
        env = "global"
      ),
      "^`env` must be an environment[.]$"
    )
  }
)
