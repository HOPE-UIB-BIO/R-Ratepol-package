testthat::test_that(
  "util_restore_rng_state() errors on an invalid rng_state",
  {
    testthat::expect_error(
      util_restore_rng_state(rng_state = "state"),
      "^`rng_state` must be of class <list>, not <character>[.]$"
    )

    # cli wraps long texts, so the white space is squished before matching
    cnd_empty <-
      rlang::catch_cnd(
        util_restore_rng_state(rng_state = base::list()),
        classes = "error"
      )

    testthat::expect_identical(
      squish_condition_text(
        vec_text = base::conditionMessage(cnd_empty)
      ),
      base::paste(
        "`rng_state` must be a list with the elements seed_exists,",
        "random_seed, and kind. x seed_exists, random_seed, and kind are",
        "missing."
      )
    )

    cnd_partial <-
      rlang::catch_cnd(
        util_restore_rng_state(
          rng_state = base::list(seed_exists = TRUE, kind = "Mersenne-Twister")
        ),
        classes = "error"
      )

    testthat::expect_identical(
      squish_condition_text(
        vec_text = base::conditionMessage(cnd_partial)
      ),
      base::paste(
        "`rng_state` must be a list with the elements seed_exists,",
        "random_seed, and kind. x random_seed is missing."
      )
    )
  }
)

testthat::test_that(
  "util_restore_rng_state() puts back the seed and kind",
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

    list_state <-
      list(
        seed_exists = TRUE,
        random_seed = base::get(".Random.seed", envir = base::globalenv()),
        kind = base::RNGkind()
      )

    # Change the state and the kind before restoring them
    base::set.seed(
      seed = 1,
      kind = "L'Ecuyer-CMRG",
      normal.kind = "Inversion",
      sample.kind = "Rejection"
    )

    util_restore_rng_state(rng_state = list_state)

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

    testthat::expect_identical(
      vec_kind_after,
      purrr::chuck(list_state, "kind")
    )

    testthat::expect_identical(
      vec_seed_after,
      purrr::chuck(list_state, "random_seed")
    )
  }
)

# A fresh R session has no .Random.seed until the first random draw. The
#    restored session must again have none, with the captured kind.
testthat::test_that(
  "util_restore_rng_state() removes a seed that did not exist",
  {
    vec_kind_session <-
      base::RNGkind()

    vec_seed_session <-
      base::get(".Random.seed", envir = base::globalenv())

    list_state <-
      list(
        seed_exists = FALSE,
        random_seed = NULL,
        kind = c("Wichmann-Hill", "Box-Muller", "Rounding")
      )

    base::set.seed(
      seed = 1,
      kind = "L'Ecuyer-CMRG",
      normal.kind = "Inversion",
      sample.kind = "Rejection"
    )

    util_restore_rng_state(rng_state = list_state)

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

testthat::test_that(
  "util_restore_rng_state() restores what util_capture_rng_state() saw",
  {
    base::set.seed(900723)

    vec_kind_before <-
      base::RNGkind()

    vec_seed_before <-
      base::get(".Random.seed", envir = base::globalenv())

    list_state <-
      util_capture_rng_state()

    vec_draws <-
      stats::runif(n = 5)

    util_restore_rng_state(rng_state = list_state)

    testthat::expect_identical(base::RNGkind(), vec_kind_before)

    testthat::expect_identical(
      base::get(".Random.seed", envir = base::globalenv()),
      vec_seed_before
    )
  }
)
