#' @title Check the data
#' @description
#' Output summary information about the input data to the console.
#' @param data_source_check
#' `list` with `community` (`data.frame`) and `age` (`data.frame`)
#' elements.
#' @param silent
#' `logical`. If `TRUE`, suppress all console output.
#' @return
#' `NULL` invisibly.
#' @keywords internal
check_data <- function(data_source_check, silent = FALSE) {
  util_check_class(data_source_check, "list")

  assertthat::assert_that(
    nrow(data_source_check$community) > 0,
    ncol(data_source_check$community) >= 1,
    nrow(data_source_check$age) > 0,
    ncol(data_source_check$age) == 1,
    msg = "Error: Object 'data_source_check' was supplied with empty elements: 'community' and 'age'"
  )
  ## 1. dimensions
  dims <-
    lapply(data_source_check, dim)

  if (isFALSE(silent)) {
    util_output_comment(
      msg = paste0(
        "Community data: {dims$community[1]} sample{?s} and ",
        "{dims$community[2]} tax{?on/a}."
      )
    )

    util_output_comment(
      msg = "Age data: {dims$age[1]} sample{?s}."
    )

    # The element age_un can be present but NULL
    if (is.null(data_source_check$age_un)) {
      util_output_comment(
        msg = "Age uncertainty: not provided."
      )
    } else {
      util_output_comment(
        msg = "Age uncertainty: {dims$age_un[2]} sample{?s}."
      )
    }
  }

  # 2. Missing data
  nas <-
    lapply(data_source_check, function(x) {
      sum(is.na(x))
    })

  if (isFALSE(silent)) {
    if (isFALSE(is.null(data_source_check$age_un))) {
      util_output_comment(
        msg = paste0(
          "Missing values: {nas$community} in the community data, ",
          "{nas$age} in the age data, and {nas$age_un} in the age ",
          "uncertainty."
        )
      )
    } else {
      util_output_comment(
        msg = paste0(
          "Missing values: {nas$community} in the community data and ",
          "{nas$age} in the age data."
        )
      )
    }

    # 3. Summary of data
    vec_sample_totals <-
      rowSums(data_source_check$community, na.rm = TRUE)

    util_output_comment(
      msg = paste0(
        "Sample totals in the community data: ",
        "minimum {round(min(vec_sample_totals))}, ",
        "maximum {round(max(vec_sample_totals))}, ",
        "mean {round(mean(vec_sample_totals))}, and ",
        "median {round(stats::median(vec_sample_totals))}."
      )
    )

    vec_ages <-
      data_source_check$age$age

    util_output_comment(
      msg = paste0(
        "Ages: minimum {round(min(vec_ages, na.rm = TRUE))}, ",
        "maximum {round(max(vec_ages, na.rm = TRUE))}, ",
        "mean {round(mean(vec_ages, na.rm = TRUE))}, and ",
        "median {round(stats::median(vec_ages, na.rm = TRUE))}."
      )
    )
  }
}
