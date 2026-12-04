# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_output_comment() errors when msg is not a single text",
  {
    purrr::walk(
      .x = base::list(NULL, 1, base::c("a", "b")),
      .f = ~ testthat::expect_error(
        util_output_comment(msg = .x),
        "^`msg` must be a single character value[.]$"
      )
    )
  }
)

testthat::test_that(
  "util_output_comment() errors on an unknown type",
  {
    testthat::expect_error(
      util_output_comment(
        msg = "Text",
        type = "note"
      ),
      "should be one of"
    )
  }
)

testthat::test_that(
  "util_output_comment() errors when env is not an environment",
  {
    testthat::expect_error(
      util_output_comment(
        msg = "Text",
        env = "global"
      ),
      "^`env` must be an environment[.]$"
    )
  }
)

# ================================================================ #
# 2. Output                                                        #
# ================================================================ #

testthat::test_that(
  "util_output_comment() prints an information message",
  {
    vec_messages <-
      testthat::capture_messages(
        util_output_comment(msg = "Smoothing the data")
      )

    testthat::expect_length(vec_messages, 1)

    testthat::expect_match(vec_messages, "^i Smoothing the data\n$")
  }
)

testthat::test_that(
  "util_output_comment() marks a finished step with type = success",
  {
    vec_messages <-
      testthat::capture_messages(
        util_output_comment(
          msg = "Finished",
          type = "success"
        )
      )

    testthat::expect_match(vec_messages, "^v Finished\n$")
  }
)

testthat::test_that(
  "util_output_comment() evaluates markup in the calling environment",
  {
    n_units <- 3

    testthat::expect_message(
      util_output_comment(msg = "Using {n_units} Working Unit{?s}"),
      "Using 3 Working Units"
    )

    n_units <- 1

    testthat::expect_message(
      util_output_comment(msg = "Using {n_units} Working Unit{?s}"),
      "Using 1 Working Unit\n"
    )
  }
)

testthat::test_that(
  "util_output_comment() evaluates markup in the given env",
  {
    env_values <-
      base::new.env()

    base::assign(
      x = "n_runs",
      value = 400,
      envir = env_values
    )

    testthat::expect_message(
      util_output_comment(
        msg = "{n_runs} runs",
        env = env_values
      ),
      "400 runs"
    )
  }
)

testthat::test_that(
  "util_output_comment() keeps braces in inserted values",
  {
    taxon_name <- "Pinus {sylvestris}"

    testthat::expect_message(
      util_output_comment(msg = "Taxon {taxon_name}"),
      "Taxon Pinus \\{sylvestris\\}"
    )
  }
)

testthat::test_that(
  "util_output_comment() wraps long text at the console width",
  {
    text_long <-
      base::paste(
        base::rep(
          x = "Working Unit",
          times = 20
        ),
        collapse = " "
      )

    vec_lines <-
      testthat::capture_messages(
        util_output_comment(msg = text_long)
      ) %>%
      base::strsplit(split = "\n") %>%
      purrr::chuck(1)

    testthat::expect_gt(base::length(vec_lines), 1)

    testthat::expect_true(
      base::all(base::nchar(vec_lines) <= cli::console_width())
    )
  }
)

testthat::test_that(
  "util_output_comment() returns NULL invisibly",
  {
    testthat::expect_invisible(
      base::suppressMessages(
        util_output_comment(msg = "Text")
      )
    )

    res <-
      base::suppressMessages(
        util_output_comment(msg = "Text")
      )

    testthat::expect_null(res)
  }
)
