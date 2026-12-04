#' @title Stop with an error unless a condition is TRUE
#' @description
#' Check a condition and stop with a cli error when it is not a single
#' `TRUE`. Use it for argument checks that the typed helpers
#' ([util_check_class()], [util_check_col_names()],
#' [util_check_vector_values()], [util_check_if_integer()],
#' [util_check_flag()]) do not cover.
#' @param condition
#' `logical`. The check passes only when it is a single `TRUE`; `FALSE`,
#' `NA`, and a value of any other length give the error.
#' @param msg
#' `character`. The error text, with optional cli inline markup, which is
#' evaluated in `env`. The first element is the main text; further named
#' elements become bullets: `"i"` for information, `"x"` for a problem.
#' @param env
#' `environment` in which the markup is evaluated, and whose function the
#' error names (default = the environment of the calling function).
#' @return
#' `TRUE`, invisibly, when the check passes.
#' @details
#' The error is an `rlang_error` signalled with [cli::cli_abort()]. Its
#' header names the function that called `util_check_condition()`.
#' @seealso [util_output_warning()]
#' @keywords internal
util_check_condition <- function(
  condition,
  msg,
  env = parent.frame()
) {
  # Evaluate the default now: parent.frame() reads the call stack when
  #    it is evaluated, which is a different frame later on
  force(env)

  # The checks of the arguments cannot call this function itself
  if (
    !is.character(msg) || length(msg) == 0
  ) {
    cli::cli_abort(
      message = paste(
        "{.arg msg} must be a character vector with at least one",
        "value."
      )
    )
  }

  if (
    !is.environment(env)
  ) {
    cli::cli_abort(
      message = "{.arg env} must be an environment."
    )
  }

  if (
    !isTRUE(condition)
  ) {
    cli::cli_abort(
      message = msg,
      call = env,
      .envir = env
    )
  }

  res <- TRUE

  return(invisible(res))
}
