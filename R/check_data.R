#' @title Check the data
#' @description
#' Output summary information about the input data to the console.
#' @param data_source_check
#' `list` with `community` (`data.frame`) and `age` (`data.frame`)
#' elements, and optionally `age_un` (`matrix` with one column per sample,
#' or `NULL`).
#' @param silent
#' `logical`. If `TRUE`, suppress all console output.
#' @return
#' `NULL` invisibly.
#' @keywords internal
check_data <- function(
  data_source_check,
  silent = FALSE
) {
  util_check_class(data_source_check, "list")

  data_community <-
    purrr::chuck(data_source_check, "community")

  data_age <-
    purrr::chuck(data_source_check, "age")

  # The element age_un is missing or NULL without age uncertainty
  mat_age_uncertainty <-
    purrr::pluck(data_source_check, "age_un")

  assertthat::assert_that(
    base::nrow(data_community) > 0,
    base::ncol(data_community) >= 1,
    base::nrow(data_age) > 0,
    base::ncol(data_age) == 1,
    msg = paste0(
      "Error: Object 'data_source_check' was supplied with empty elements: ",
      "'community' and 'age'"
    )
  )

  if (
    isFALSE(silent)
  ) {
    # 1. Dimensions and missing values
    n_samples_community <-
      base::nrow(data_community)

    n_taxa <-
      base::ncol(data_community)

    n_samples_age <-
      base::nrow(data_age)

    n_na_community <-
      base::sum(base::is.na(data_community))

    n_na_age <-
      base::sum(base::is.na(data_age))

    util_output_comment(
      msg = paste0(
        "Community data: {n_samples_community} sample{?s} and ",
        "{n_taxa} tax{?on/a}."
      )
    )

    util_output_comment(
      msg = "Age data: {n_samples_age} sample{?s}."
    )

    if (
      is.null(mat_age_uncertainty)
    ) {
      util_output_comment(
        msg = "Age uncertainty: not provided."
      )

      util_output_comment(
        msg = paste0(
          "Missing values: {n_na_community} in the community data and ",
          "{n_na_age} in the age data."
        )
      )
    } else {
      n_samples_age_uncertainty <-
        base::ncol(mat_age_uncertainty)

      n_na_age_uncertainty <-
        base::sum(base::is.na(mat_age_uncertainty))

      util_output_comment(
        msg = "Age uncertainty: {n_samples_age_uncertainty} sample{?s}."
      )

      util_output_comment(
        msg = paste0(
          "Missing values: {n_na_community} in the community data, ",
          "{n_na_age} in the age data, and {n_na_age_uncertainty} in the ",
          "age uncertainty."
        )
      )
    }

    # 2. Summary of the data
    vec_sample_totals <-
      base::rowSums(
        x = data_community,
        na.rm = TRUE
      )

    vec_ages <-
      dplyr::pull(data_age, "age")

    util_output_comment(
      msg = paste0(
        "Sample totals in the community data: ",
        "minimum {round(min(vec_sample_totals))}, ",
        "maximum {round(max(vec_sample_totals))}, ",
        "mean {round(mean(vec_sample_totals))}, and ",
        "median {round(stats::median(vec_sample_totals))}."
      )
    )

    util_output_comment(
      msg = paste0(
        "Ages: minimum {round(min(vec_ages, na.rm = TRUE))}, ",
        "maximum {round(max(vec_ages, na.rm = TRUE))}, ",
        "mean {round(mean(vec_ages, na.rm = TRUE))}, and ",
        "median {round(stats::median(vec_ages, na.rm = TRUE))}."
      )
    )
  }

  return(invisible(NULL))
}
