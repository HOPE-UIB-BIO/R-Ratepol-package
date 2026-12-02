#' @title Stop with an error unless a table has the required columns
#' @description
#' Check that `x` has every column named in `var_list`, and stop with a cli
#' error that names the argument, the required columns, and the missing
#' ones otherwise.
#' @param x
#' `data.frame` or another object with names. The error names it as
#' written in the call.
#' @param var_list
#' `character`. The names of the required columns.
#' @param env
#' `environment` whose function the error names (default = the
#' environment of the calling function).
#' @return
#' `TRUE`, invisibly, when all columns are present.
#' @seealso [util_check_condition()]
#' @keywords internal
util_check_col_names <- function(
  x,
  var_list,
  env = parent.frame()
) {
  force(env)

  var_name <-
    deparse1(substitute(x))

  vec_missing <-
    setdiff(
      x = var_list,
      y = names(x)
    )

  if (
    length(vec_missing) > 0
  ) {
    cli::cli_abort(
      message = c(
        paste(
          "{.arg {var_name}} must contain the",
          "{cli::qty(length(var_list))}column{?s} {.field {var_list}}."
        ),
        "x" = "{.field {vec_missing}} {?is/are} missing."
      ),
      call = env
    )
  }

  res <- TRUE

  return(invisible(res))
}
