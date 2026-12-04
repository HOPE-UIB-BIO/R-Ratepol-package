# ================================================================ #
# 1. Input validation                                              #
# ================================================================ #

testthat::test_that(
  "util_make_rng_streams() errors on invalid n_streams",
  {
    purrr::walk2(
      .x = base::list("two", 0, -1, 1.5, base::c(1, 2), NA_real_),
      .y = c(
        "^`n_streams` must be of class <numeric> or <integer>, not <char",
        "^`n_streams` must be at least 1, not 0[.]$",
        "^`n_streams` must be at least 1, not -1[.]$",
        "^`n_streams` must be a whole number, not 1.5[.]$",
        "^`n_streams` must be a single whole number[.]$",
        "^`n_streams` must be a whole number, not NA[.]$"
      ),
      .f = ~ testthat::expect_error(
        util_make_rng_streams(
          n_streams = .x,
          seed = 900723
        ),
        .y
      )
    )
  }
)

testthat::test_that(
  "util_make_rng_streams() errors on invalid seed",
  {
    purrr::walk2(
      .x = list("seed", NA_real_, 1.5, c(1, 2)),
      .y = c(
        "^`seed` must be of class <numeric> or <integer>, not <character>",
        "^`seed` must be a whole number, not NA[.]$",
        "^`seed` must be a whole number, not 1.5[.]$",
        "^`seed` must be a single whole number[.]$"
      ),
      .f = ~ testthat::expect_error(
        util_make_rng_streams(
          n_streams = 2,
          seed = .x
        ),
        .y
      )
    )
  }
)

# ================================================================ #
# 2. Output structure                                              #
# ================================================================ #

testthat::test_that(
  "util_make_rng_streams() returns one L'Ecuyer state per stream",
  {
    list_streams <-
      util_make_rng_streams(
        n_streams = 5,
        seed = 900723
      )

    testthat::expect_type(list_streams, "list")

    testthat::expect_length(list_streams, 5)

    purrr::walk(
      .x = list_streams,
      .f = ~ {
        testthat::expect_type(.x, "integer")

        testthat::expect_length(.x, 7)

        # The last two digits of the first element code the generator
        #    kind; 7 is "L'Ecuyer-CMRG"
        testthat::expect_identical(
          purrr::chuck(.x, 1) %% 100L,
          7L
        )
      }
    )
  }
)

# ================================================================ #
# 3. Correctness                                                   #
# ================================================================ #

testthat::test_that(
  "util_make_rng_streams() chains streams with nextRNGStream()",
  {
    list_streams <-
      util_make_rng_streams(
        n_streams = 4,
        seed = 900723
      )

    purrr::walk(
      .x = 1:3,
      .f = ~ testthat::expect_identical(
        purrr::chuck(list_streams, .x + 1),
        parallel::nextRNGStream(purrr::chuck(list_streams, .x))
      )
    )
  }
)

testthat::test_that(
  "util_make_rng_streams() is reproducible and depends on the seed",
  {
    list_streams_a <-
      util_make_rng_streams(
        n_streams = 3,
        seed = 900723
      )

    list_streams_b <-
      util_make_rng_streams(
        n_streams = 3,
        seed = 900723
      )

    list_streams_c <-
      util_make_rng_streams(
        n_streams = 3,
        seed = 123
      )

    testthat::expect_identical(list_streams_a, list_streams_b)

    testthat::expect_false(
      base::identical(list_streams_a, list_streams_c)
    )

    testthat::expect_length(
      base::unique(list_streams_a),
      3
    )
  }
)

testthat::test_that(
  "util_make_rng_streams() leaves the caller's generator unchanged",
  {
    base::set.seed(900723)

    vec_kind_before <-
      base::RNGkind()

    vec_seed_before <-
      base::get(".Random.seed", envir = base::globalenv())

    list_streams <-
      util_make_rng_streams(
        n_streams = 3,
        seed = 900723
      )

    testthat::expect_identical(base::RNGkind(), vec_kind_before)

    testthat::expect_identical(
      base::get(".Random.seed", envir = base::globalenv()),
      vec_seed_before
    )
  }
)

# A fresh R session has no .Random.seed until the first random draw. The
#    helper must then leave none behind and keep the caller's generator
#    kind.
testthat::test_that(
  "util_make_rng_streams() leaves no seed behind when there was none",
  {
    vec_kind_session <-
      base::RNGkind()

    vec_seed_session <-
      base::get(".Random.seed", envir = base::globalenv())

    base::set.seed(900723, kind = "Mersenne-Twister")

    vec_kind_before <-
      base::RNGkind()

    base::rm(".Random.seed", envir = base::globalenv())

    list_streams <-
      util_make_rng_streams(
        n_streams = 3,
        seed = 900723
      )

    flag_seed_after <-
      base::exists(
        x = ".Random.seed",
        envir = base::globalenv(),
        inherits = FALSE
      )

    vec_kind_after <-
      base::RNGkind()

    list_streams_with_seed <-
      util_make_rng_streams(
        n_streams = 3,
        seed = 900723
      )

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

    testthat::expect_identical(vec_kind_after, vec_kind_before)

    testthat::expect_identical(list_streams, list_streams_with_seed)
  }
)
