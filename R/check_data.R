#' @title Check the data
#' @description
#' Output summary information about the input data to the console.
#' @param data_source_check
#' `list` with `community` (`data.frame`) and `age` (`data.frame`)
#' elements, and optionally `age_un` (`data.frame` with one column per
#' sample, or `NULL`).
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
  data_age_uncertainty <-
    purrr::pluck(data_source_check, "age_un")

  n_rows_community <-
    NROW(data_community)

  n_cols_community <-
    NCOL(data_community)

  util_check_condition(
    condition = isTRUE(nrow(data_community) > 0) &&
      isTRUE(ncol(data_community) >= 1),
    msg = c(
      paste(
        "{.arg data_source_check} must have a {.field community} element",
        "with at least one row and one column."
      ),
      "x" = paste(
        "{.field community} has {.val {n_rows_community}} row{?s} and",
        "{.val {n_cols_community}} column{?s}."
      )
    )
  )

  n_rows_age <-
    NROW(data_age)

  n_cols_age <-
    NCOL(data_age)

  util_check_condition(
    condition = isTRUE(nrow(data_age) > 0) &&
      isTRUE(ncol(data_age) == 1),
    msg = c(
      paste(
        "{.arg data_source_check} must have an {.field age} element",
        "with at least one row and exactly one column."
      ),
      "x" = paste(
        "{.field age} has {.val {n_rows_age}} row{?s} and",
        "{.val {n_cols_age}} column{?s}."
      )
    )
  )

  if (
    isFALSE(silent)
  ) {
    # 1. Dimensions and missing values
    n_samples_community <-
      nrow(data_community)

    n_taxa <-
      ncol(data_community)

    n_samples_age <-
      nrow(data_age)

    n_na_community <-
      sum(is.na(data_community))

    n_na_age <-
      sum(is.na(data_age))

    util_output_comment(
      msg = paste0(
        "{.strong Community data:} {.val {n_samples_community}} ",
        "sample{?s} and {.val {n_taxa}} tax{?on/a}."
      )
    )

    util_output_comment(
      msg = "{.strong Age data:} {.val {n_samples_age}} sample{?s}."
    )

    if (
      is.null(data_age_uncertainty)
    ) {
      util_output_comment(
        msg = "{.strong Age uncertainty:} not provided."
      )

      util_output_comment(
        msg = paste0(
          "{.strong Missing values:} {.val {n_na_community}} in the ",
          "community data and {.val {n_na_age}} in the age data."
        )
      )
    } else {
      n_samples_age_uncertainty <-
        ncol(data_age_uncertainty)

      n_na_age_uncertainty <-
        sum(is.na(data_age_uncertainty))

      util_output_comment(
        msg = paste(
          "{.strong Age uncertainty:} {.val {n_samples_age_uncertainty}}",
          "sample{?s}."
        )
      )

      util_output_comment(
        msg = paste0(
          "{.strong Missing values:} {.val {n_na_community}} in the ",
          "community data, {.val {n_na_age}} in the age data, and ",
          "{.val {n_na_age_uncertainty}} in the age uncertainty."
        )
      )
    }

    # 2. Summary of the data
    vec_sample_totals <-
      rowSums(
        x = data_community,
        na.rm = TRUE
      )

    vec_ages <-
      dplyr::pull(data_age, "age")

    util_output_comment(
      msg = paste0(
        "{.strong Sample totals in the community data:} ",
        "minimum {.val {round(min(vec_sample_totals))}}, ",
        "maximum {.val {round(max(vec_sample_totals))}}, ",
        "mean {.val {round(mean(vec_sample_totals))}}, and ",
        "median {.val {round(stats::median(vec_sample_totals))}}."
      )
    )

    util_output_comment(
      msg = paste0(
        "{.strong Ages:} minimum {.val {round(min(vec_ages, na.rm = TRUE))}}, ",
        "maximum {.val {round(max(vec_ages, na.rm = TRUE))}}, ",
        "mean {.val {round(mean(vec_ages, na.rm = TRUE))}}, and ",
        "median {.val {round(stats::median(vec_ages, na.rm = TRUE))}}."
      )
    )
  }

  return(invisible(NULL))
}
