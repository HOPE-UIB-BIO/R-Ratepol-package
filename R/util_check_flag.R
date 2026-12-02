#' @title Stop with an error unless a value is a single TRUE or FALSE
#' @description
#' Check a logical switch, such as `silent` or `verbose`, and stop with a
#' cli error that names the argument when it is not a single `TRUE` or
#' `FALSE`.
#' @param x
#' The value to check. The error names the argument as written in the
#' call.
#' @param env
#' `environment` whose function the error names (default = the
#' environment of the calling function).
#' @return
#' `TRUE`, invisibly, when `x` is a single `TRUE` or `FALSE`.
#' @details
#' `NA`, a vector of length other than one, and values of other classes
#' give the error. For a single atomic value, the error shows the value.
#' @seealso [util_check_condition()]
#' @keywords internal
util_check_flag <- function(
  x,
  env = parent.frame()
) {
  force(env)

  var_name <-
    deparse1(substitute(x))

  if (
    !isTRUE(x) && !isFALSE(x)
  ) {
    if (
      is.atomic(x) && length(x) == 1
    ) {
      msg_error <-
        paste(
          "{.arg {var_name}} must be {.code TRUE} or {.code FALSE},",
          "not {.val {x}}."
        )
    } else {
      msg_error <-
        "{.arg {var_name}} must be a single {.code TRUE} or {.code FALSE}."
    }

    cli::cli_abort(
      message = msg_error,
      call = env
    )
  }

  res <- TRUE

  return(invisible(res))
}
