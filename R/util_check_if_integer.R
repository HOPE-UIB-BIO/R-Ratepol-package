#' @title Stop with an error unless a number is whole
#' @description
#' Check that `x` is a single whole number (`round(x) == x`), and stop with
#' a cli error that names the argument otherwise. For a single atomic `x`,
#' the error also shows its value.
#' @param x
#' `numeric`. The value to check. The error names it as written in the
#' call.
#' @param env
#' `environment` whose function the error names (default = the
#' environment of the calling function).
#' @return
#' `TRUE`, invisibly, when `x` is a single whole number.
#' @details
#' `NA` and vectors of length other than one give the error.
#' @seealso [util_check_condition()]
#' @keywords internal
util_check_if_integer <- function(
  x,
  env = parent.frame()
) {
  force(env)

  var_name <-
    deparse1(substitute(x))

  if (
    !isTRUE(round(x) == x)
  ) {
    if (
      is.atomic(x) && length(x) == 1
    ) {
      msg_error <-
        "{.arg {var_name}} must be a whole number, not {.val {x}}."
    } else {
      msg_error <-
        "{.arg {var_name}} must be a single whole number."
    }

    cli::cli_abort(
      message = msg_error,
      call = env
    )
  }

  res <- TRUE

  return(invisible(res))
}
