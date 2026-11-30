#' @title Capture the state of the random-number generator
#' @description
#' Capture the state and kind of the random-number generator of the R
#' session, so that [util_restore_rng_state()] can put them back after code
#' that seeds or changes the generator.
#' @return
#' A `list` with elements:
#' \itemize{
#' \item `seed_exists` - `logical`. `TRUE` if `.Random.seed` exists in the
#' global environment.
#' \item `random_seed` - `integer` vector, the value of `.Random.seed`, or
#' `NULL` if it does not exist.
#' \item `kind` - `character` vector of length 3, the value of [RNGkind()]:
#' the generator, normal, and sample kinds.
#' }
#' @details
#' The generator is not changed: no random number is drawn, and no
#' `.Random.seed` is created when there is none.
#' @seealso [util_restore_rng_state()], [util_make_rng_streams()],
#' [estimate_roc()]
#' @keywords internal
util_capture_rng_state <- function() {
  flag_seed_exists <-
    base::exists(
      x = ".Random.seed",
      envir = base::globalenv(),
      inherits = FALSE
    )

  vec_kind <-
    base::RNGkind()

  vec_random_seed <- NULL

  if (
    isTRUE(flag_seed_exists)
  ) {
    vec_random_seed <-
      base::get(".Random.seed", envir = base::globalenv())
  }

  res <-
    list(
      seed_exists = flag_seed_exists,
      random_seed = vec_random_seed,
      kind = vec_kind
    )

  return(res)
}
