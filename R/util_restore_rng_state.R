#' @title Restore the state of the random-number generator
#' @description
#' Put back the state and kind of the random-number generator of the R
#' session, as captured by [util_capture_rng_state()].
#' @param rng_state
#' `list`. Output of [util_capture_rng_state()], with elements
#' `seed_exists`, `random_seed`, and `kind`.
#' @return
#' `NULL`, invisibly. Called for its side effect on `.Random.seed` and the
#' generator kind.
#' @details
#' If `.Random.seed` existed, its captured value is assigned back to the
#' global environment. Its first element encodes the generator, normal, and
#' sample kinds, so these are restored too. If it did not exist, the kinds
#' are set with [RNGkind()] and `.Random.seed` is removed, so that the next
#' random draw seeds the generator from the clock, as it would have without
#' the code in between. Warnings of [RNGkind()] about the non-uniform
#' `"Rounding"` sampler are suppressed.
#' @seealso [util_capture_rng_state()], [util_make_rng_streams()],
#' [estimate_roc()]
#' @keywords internal
util_restore_rng_state <- function(rng_state) {
  util_check_class(rng_state, "list")

  vec_required <-
    c("seed_exists", "random_seed", "kind")

  vec_missing <-
    base::setdiff(
      x = vec_required,
      y = base::names(rng_state)
    )

  util_check_condition(
    condition = base::length(vec_missing) == 0,
    msg = c(
      paste(
        "{.arg rng_state} must be a list with the elements",
        "{.field {vec_required}}."
      ),
      "x" = "{.field {vec_missing}} {?is/are} missing."
    )
  )

  flag_seed_exists <-
    purrr::chuck(rng_state, "seed_exists")

  if (
    isTRUE(flag_seed_exists)
  ) {
    base::assign(
      x = ".Random.seed",
      value = purrr::chuck(rng_state, "random_seed"),
      envir = base::globalenv()
    )
  } else {
    vec_kind <-
      purrr::chuck(rng_state, "kind")

    base::suppressWarnings(
      base::RNGkind(
        kind = purrr::chuck(vec_kind, 1),
        normal.kind = purrr::chuck(vec_kind, 2),
        sample.kind = purrr::chuck(vec_kind, 3)
      )
    )

    # RNGkind() above seeds the generator and creates .Random.seed
    if (
      base::exists(
        x = ".Random.seed",
        envir = base::globalenv(),
        inherits = FALSE
      )
    ) {
      base::rm(".Random.seed", envir = base::globalenv())
    }
  }

  return(invisible(NULL))
}
