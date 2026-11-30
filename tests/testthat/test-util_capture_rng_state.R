testthat::test_that(
  "util_capture_rng_state() returns the seed and kind of the session",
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

    list_state <-
      util_capture_rng_state()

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

    testthat::expect_type(list_state, "list")

    testthat::expect_named(
      list_state,
      c("seed_exists", "random_seed", "kind")
    )

    testthat::expect_true(purrr::chuck(list_state, "seed_exists"))

    testthat::expect_identical(
      purrr::chuck(list_state, "random_seed"),
      vec_seed_before
    )

    testthat::expect_identical(
      purrr::chuck(list_state, "kind"),
      c("Wichmann-Hill", "Box-Muller", "Rounding")
    )

    testthat::expect_identical(vec_kind_after, vec_kind_before)

    testthat::expect_identical(vec_seed_after, vec_seed_before)
  }
)

# A fresh R session has no .Random.seed until the first random draw.
#    Capturing the state must not create one.
testthat::test_that(
  "util_capture_rng_state() records a missing seed without creating one",
  {
    vec_kind_session <-
      base::RNGkind()

    vec_seed_session <-
      base::get(".Random.seed", envir = base::globalenv())

    base::set.seed(
      seed = 900723,
      kind = "L'Ecuyer-CMRG",
      normal.kind = "Inversion",
      sample.kind = "Rejection"
    )

    base::rm(".Random.seed", envir = base::globalenv())

    list_state <-
      util_capture_rng_state()

    flag_seed_after <-
      base::exists(
        x = ".Random.seed",
        envir = base::globalenv(),
        inherits = FALSE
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

    testthat::expect_type(list_state, "list")

    testthat::expect_false(purrr::chuck(list_state, "seed_exists"))

    testthat::expect_null(list_state[["random_seed"]])

    testthat::expect_identical(
      purrr::chuck(list_state, "kind"),
      c("L'Ecuyer-CMRG", "Inversion", "Rejection")
    )

    testthat::expect_false(flag_seed_after)
  }
)
