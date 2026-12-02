# Join the texts of messages or warnings into one line with single spaces:
#    cli wraps long texts at the console width, so a phrase can span a
#    line break
squish_condition_text <- function(vec_text) {
  text_joined <-
    base::paste(
      vec_text,
      collapse = " "
    )

  res <-
    base::gsub(
      pattern = "[[:space:]]+",
      replacement = " ",
      x = text_joined
    )

  return(res)
}
