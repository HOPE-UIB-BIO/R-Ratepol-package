#' @title Stop with an error unless a value is one of the allowed values
#' @description
#' Check that `x` contains at least one of the values in `var_list`, and
#' stop with a cli error that names the argument and the allowed values
#' otherwise. For a single atomic `x`, the error also shows its value.
#' @param x
#' The value to check, usually a single `character` value such as a
#' method name. The error names it as written in the call.
#' @param var_list
#' Atomic vector of the allowed values.
#' @param env
#' `environment` whose function the error names (default = the
#' environment of the calling function).
#' @return
#' `TRUE`, invisibly, when `x` contains an allowed value.
#' @seealso [util_check_condition()]
#' @keywords internal
util_check_vector_values <- function(
  x,
  var_list,
  env = parent.frame()
) {
  force(env)

  var_name <-
    deparse1(substitute(x))

  if (
    !any(var_list %in% x)
  ) {
    vec_values_allowed <-
      cli::cli_vec(
        x = var_list,
        style = list(
          "vec-sep2" = " or ",
          "vec-last" = ", or "
        )
      )

    if (
      is.atomic(x) && length(x) == 1
    ) {
      msg_error <-
        paste(
          "{.arg {var_name}} must be {cli::qty(length(var_list))}{?/one of}",
          "{.val {vec_values_allowed}}, not {.val {x}}."
        )
    } else {
      msg_error <-
        paste(
          "{.arg {var_name}} must be {cli::qty(length(var_list))}{?/one of}",
          "{.val {vec_values_allowed}}."
        )
    }

    cli::cli_abort(
      message = msg_error,
      call = env
    )
  }

  res <- TRUE

  return(invisible(res))
}
