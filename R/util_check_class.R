#' @title Stop with an error unless an object has an allowed class
#' @description
#' Check that `x` has at least one of the classes in `sel_class`, and stop
#' with a cli error that names the argument, the allowed classes, and the
#' class of `x` otherwise.
#' @param x
#' The object to check. The error names it as written in the call.
#' @param sel_class
#' `character`. The allowed classes; `"NULL"` allows `NULL`.
#' @param env
#' `environment` whose function the error names (default = the
#' environment of the calling function).
#' @return
#' `TRUE`, invisibly, when `x` has an allowed class.
#' @seealso [util_check_condition()]
#' @keywords internal
util_check_class <- function(
  x,
  sel_class,
  env = parent.frame()
) {
  force(env)

  var_name <-
    deparse1(substitute(x))

  if (
    !any(class(x) %in% sel_class)
  ) {
    # Each class is marked on its own: {.cls} joins several classes with
    #    "/", which reads as the classes of one object
    vec_class_marked <-
      sel_class %>%
      purrr::map_chr(
        .f = ~ cli::format_inline("{.cls {.x}}")
      )

    vec_class_allowed <-
      cli::cli_vec(
        x = vec_class_marked,
        style = list(
          "vec-sep2" = " or ",
          "vec-last" = ", or "
        )
      )

    cli::cli_abort(
      message = paste(
        "{.arg {var_name}} must be of class {vec_class_allowed},",
        "not {.cls {class(x)}}."
      ),
      call = env
    )
  }

  res <- TRUE

  return(invisible(res))
}
