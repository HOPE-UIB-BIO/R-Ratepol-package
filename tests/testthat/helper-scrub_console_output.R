# Make the console output of estimate_roc() comparable between runs for
#    testthat::expect_snapshot(): replace time stamps and the run time,
#    and drop the progress bar of pbapply, which shows elapsed seconds
scrub_console_output <- function(vec_lines) {
  vec_is_progress_bar <-
    base::grepl(
      pattern = "[|].*%",
      x = vec_lines
    )

  vec_lines_kept <-
    vec_lines[!vec_is_progress_bar]

  vec_lines_no_time <-
    base::gsub(
      pattern = "[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2}",
      replacement = "<time>",
      x = vec_lines_kept
    )

  # The run time is shown in brackets, such as "[9.38 secs]"
  res <-
    base::gsub(
      pattern = "[[][0-9.]+ [a-z]+[]]",
      replacement = "[<run time>]",
      x = vec_lines_no_time
    )

  return(res)
}
