#' @title Signal a warning
#' @description
#' Signal a warning with the cli package. The text can use cli inline
#' markup, which is evaluated in `env` (see [util_output_comment()]), and
#' named elements become bullets: `"i"` for information, `"x"` for a
#' problem, `"!"` for a caution. The main text starts with the symbol of
#' `type`, as in [cli::cli_alert_warning()] and [cli::cli_alert_danger()],
#' but the condition stays an R warning.
#' @param msg
#' `character`. The warning, with optional cli markup; the first element
#' is the main text and further named elements are bullets. A name of the
#' first element is replaced by the symbol of `type`.
#' @param type
#' `character`. `"warning"` (default, yellow `!`) for advice or for values
#' left out, `"danger"` (red cross) when the function changed or ignored
#' part of the input, so that the results differ from what was asked for.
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
  type = c("warning", "danger"),
  env = parent.frame()
) {
  # Evaluate the default now: parent.frame() reads the call stack when
  #    it is evaluated, which is a different frame inside the checks
  force(env)

  util_check_condition(
    condition = is.character(msg) && length(msg) > 0,
    msg = paste(
      "{.arg msg} must be a character vector with at least one",
      "value."
    )
  )

  sel_type <-
    match.arg(arg = type)

  util_check_condition(
    condition = is.environment(env),
    msg = "{.arg env} must be an environment."
  )

  # Elements without a name get "", which cli prints without a bullet
  vec_names_given <-
    rlang::names2(msg)

  symbol_type <-
    switch(
      sel_type,
      "warning" = "!",
      "danger" = "x"
    )

  # The bullet name of the main text gives its symbol
  vec_names_bullet <-
    c(
      symbol_type,
      vec_names_given[-1]
    )

  msg_named <-
    stats::setNames(
      object = msg,
      nm = vec_names_bullet
    )

  # rlang warnings, which cli_warn() signals, carry no call by default
  cli::cli_warn(
    message = msg_named,
    .envir = env
  )

  return(invisible(NULL))
}
