#' @title Print a progress message
#' @description
#' Print an information or success message with the cli package. The text
#' can use cli inline markup, such as `{.arg rand}`, `{.val {n_runs}}`, or
#' `{n_units} Working Unit{?s}`, which is evaluated in `env`. Values are
#' inserted by the markup, never pasted into `msg`, so that braces in data
#' cannot break the message. Long texts wrap at the console width.
#' @param msg
#' `character`. A single text, with optional cli markup.
#' @param type
#' `character`. `"info"` (default) for a progress message, `"success"` for
#' a step that has finished.
#' @param env
#' `environment` in which the markup is evaluated (default = the
#' environment of the calling function).
#' @return
#' `NULL`, invisibly. The text is signalled as an R message, so
#' `suppressMessages()` removes it; callers print it only when
#' `silent = FALSE`.
#' @seealso [util_output_heading()], [util_output_warning()]
#' @keywords internal
util_output_comment <- function(
  msg = "",
  type = c("info", "success"),
  env = parent.frame()
) {
  # Evaluate the default now: parent.frame() reads the call stack when
  #    it is evaluated, which is a different frame inside the checks
  force(env)

  util_check_condition(
    condition = is.character(msg) && length(msg) == 1,
    msg = "{.arg msg} must be a single character value."
  )

  sel_type <-
    match.arg(arg = type)

  util_check_condition(
    condition = is.environment(env),
    msg = "{.arg env} must be an environment."
  )

  switch(
    sel_type,
    "info" = cli::cli_alert_info(
      text = msg,
      wrap = TRUE,
      .envir = env
    ),
    "success" = cli::cli_alert_success(
      text = msg,
      wrap = TRUE,
      .envir = env
    )
  )

  return(invisible(NULL))
}
