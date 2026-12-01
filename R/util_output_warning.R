#' @title Signal a warning
#' @description
#' Signal a warning with the cli package. The text can use cli inline
#' markup, which is evaluated in `env` (see [util_output_comment()]), and
#' named elements become bullets: `"i"` for information, `"x"` for a
#' problem, `"!"` for a caution.
#' @param msg
#' `character`. The warning, with optional cli markup; the first element
#' is the main text and further named elements are bullets.
#' @param env
#' `environment` in which the markup is evaluated (default = the
#' environment of the calling function).
#' @return
#' `NULL`, invisibly. The warning does not show the call, as with
#' `warning(call. = FALSE)`; callers signal it only when `silent = FALSE`.
#' @seealso [util_output_comment()], [util_output_heading()]
#' @keywords internal
util_output_warning <- function(
  msg = "",
  env = parent.frame()
) {
  # Evaluate the default now: parent.frame() reads the call stack when
  #    it is evaluated, and inside assert_that() that is a different frame
  force(env)

  assertthat::assert_that(
    is.character(msg) && length(msg) > 0,
    msg = "'msg' must be a character vector with at least one value"
  )

  assertthat::assert_that(
    is.environment(env),
    msg = "'env' must be an environment"
  )

  # rlang warnings, which cli_warn() signals, carry no call by default
  cli::cli_warn(
    message = msg,
    .envir = env
  )

  return(invisible(NULL))
}
