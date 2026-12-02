#' @title Print a heading
#' @description
#' Print a heading with the cli package, as a rule with the text in it.
#' The text can use cli inline markup, which is evaluated in `env` (see
#' [util_output_comment()]).
#' @param msg
#' `character`. A single text, with optional cli markup.
#' @param size
#' `character`. Level of the heading: `"h1"` (default), `"h2"`, or `"h3"`.
#' @param env
#' `environment` in which the markup is evaluated (default = the
#' environment of the calling function).
#' @return
#' `NULL`, invisibly. The heading is signalled as R messages, so
#' `suppressMessages()` removes it; callers print it only when
#' `silent = FALSE`.
#' @seealso [util_output_comment()], [util_output_warning()]
#' @keywords internal
util_output_heading <- function(
  msg = "",
  size = c("h1", "h2", "h3"),
  env = parent.frame()
) {
  # Evaluate the default now: parent.frame() reads the call stack when
  #    it is evaluated, and inside assert_that() that is a different frame
  force(env)

  assertthat::assert_that(
    is.character(msg) && length(msg) == 1,
    msg = "'msg' must be a single character value"
  )

  sel_size <-
    match.arg(arg = size)

  assertthat::assert_that(
    is.environment(env),
    msg = "'env' must be an environment"
  )

  switch(
    sel_size,
    "h1" = cli::cli_h1(
      text = msg,
      .envir = env
    ),
    "h2" = cli::cli_h2(
      text = msg,
      .envir = env
    ),
    "h3" = cli::cli_h3(
      text = msg,
      .envir = env
    )
  )

  return(invisible(NULL))
}
