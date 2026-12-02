#' @title Extract and check the data
#'
#' @param data_community_extract
#' Data.frame. Community data with species as columns and
#' levels (samples) as rows. First column should be `sample_id` (character).
#' @param data_age_extract
#' Data.frame with two columns:
#' \itemize{
#' \item `sample_id` - unique ID of each level (character)
#' \item `age` - age of level (numeric)
#' }
#' @param age_uncertainty
#' Usage of age uncertainty form Age-depth models. Either:
#' \itemize{
#' \item matrix with number of columns as number of samples. Each column is one sample,
#'  each row is one age sequence from age-depth model. Age sequence is randomly
#'  sampled from age-depth model uncertainties at the beginning of each run.
#'  \item `NULL` - Age uncertainties are not available and, therefore, will not be used.
#' }
#' @param verbose
#' `logical`. If `TRUE`, print progress messages during extraction.
#' @param silent
#' Logical. If `TRUE`, suppress all console outputs (overrides verbose). Useful for testing.
#' @description
#' Extract, validate, and align the community and age data ready for
#' RoC estimation.
#' @return
#' A named `list` with elements `community` (`data.frame`), `age`
#' (`data.frame`), and optionally `age_un` (`matrix`).
#' @keywords internal
extract_data <- function(
  data_community_extract,
  data_age_extract,
  age_uncertainty = NULL,
  verbose = FALSE,
  silent = FALSE
) {
  # 1. Initial tests -----

  # 1.1 Data types -----

  util_check_class(verbose, "logical")

  util_check_class(silent, "logical")

  if (isFALSE(silent) && isTRUE(verbose)) {
    util_output_heading(
      msg = "Data extraction",
      size = "h2"
    )
  }

  util_check_class(data_community_extract, "data.frame")

  util_check_class(data_age_extract, "data.frame")

  util_check_class(age_uncertainty, c("NULL", "matrix"))

  # 1.2. Sample id -----
  # community

  if ("sample.id" %in% names(data_community_extract)) {
    if (isFALSE(silent)) {
      util_output_warning(
        msg = base::c(
          paste(
            "Column {.field sample.id} of {.arg data_source_community} was",
            "renamed to {.field sample_id}."
          ),
          "i" = "Name the column {.field sample_id} to avoid this warning."
        )
      )
    }

    data_community_extract <-
      data_community_extract %>%
      dplyr::rename(sample_id = "sample.id")
  }

  util_check_col_names(data_community_extract, "sample_id")

  util_check_condition(
    condition = "character" %in% class(data_community_extract$sample_id),
    msg = paste(
      "Column {.field sample_id} of {.arg data_source_community} must be of",
      "class {.cls character}, not",
      "{.cls {class(data_community_extract$sample_id)}}."
    )
  )

  # age
  if ("sample.id" %in% names(data_age_extract)) {
    if (isFALSE(silent)) {
      util_output_warning(
        msg = base::c(
          paste(
            "Column {.field sample.id} of {.arg data_source_age} was renamed",
            "to {.field sample_id}."
          ),
          "i" = "Name the column {.field sample_id} to avoid this warning."
        )
      )
    }

    data_age_extract <-
      data_age_extract %>%
      dplyr::rename(sample_id = "sample.id")
  }

  util_check_col_names(data_age_extract, "sample_id")

  util_check_condition(
    condition =
      all(data_community_extract$sample_id %in% data_age_extract$sample_id) &&
        all(data_age_extract$sample_id %in% data_community_extract$sample_id),
    msg = paste(
      "{.arg data_source_community} and {.arg data_source_age} must have the",
      "same values in {.field sample_id}."
    )
  )

  # 1.3. Age test -----

  util_check_col_names(data_age_extract, "sample_id")

  util_check_condition(
    condition = "numeric" %in% class(data_age_extract$age),
    msg = paste(
      "Column {.field age} of {.arg data_source_age} must be of class",
      "{.cls numeric}, not {.cls {class(data_age_extract$age)}}."
    )
  )

  if (isTRUE(is.unsorted(data_age_extract$age))) {
    # order of the age
    data_age_extract <-
      data_age_extract %>%
      dplyr::arrange(.data$age)
  }

  util_check_condition(
    condition =
      base::nrow(data_age_extract) == 0 ||
        base::length(base::unique(data_age_extract$age)) > 1,
    msg = paste(
      "Column {.field age} of {.arg data_source_age} must contain more than",
      "one distinct value."
    )
  )

  # 1.4. Size test -----

  n_samples_com <- nrow(data_community_extract)
  n_samples_age <- nrow(data_age_extract)

  util_check_condition(
    condition = n_samples_com == n_samples_age,
    msg = c(
      paste(
        "{.arg data_source_community} and {.arg data_source_age} must have",
        "the same number of levels."
      ),
      "x" = paste(
        "{.arg data_source_community} has {.val {n_samples_com}} level{?s},",
        "{.arg data_source_age} has {.val {n_samples_age}}."
      )
    )
  )

  # 2. Processes data -----

  # 2.1 Extract data  -----

  # extract both important tables if stored as tibbles
  dat_age <-
    as.data.frame(data_age_extract)
  dat_community <-
    as.data.frame(data_community_extract)

  # select only variable 'age' and 'sample id'
  dat_age <-
    dat_age %>%
    dplyr::select("sample_id", "age")

  # 2.2 Row.names  -----

  # add row.names to commity, age, and uncertainty data
  dat_community <-
    dat_community %>%
    tibble::column_to_rownames("sample_id")

  dat_age <-
    dat_age %>%
    tibble::column_to_rownames("sample_id")

  # 2.3 Age uncertainty  -----

  # if age_uncertainty is used
  if (isFALSE(is.null(age_uncertainty))) {
    util_check_class(age_uncertainty, "matrix")

    n_samples_un <- ncol(age_uncertainty)

    util_check_condition(
      condition = n_samples_age == n_samples_un,
      msg = c(
        paste(
          "{.arg age_uncertainty} must have one column for each level of",
          "{.arg data_source_age}."
        ),
        "x" = paste(
          "It has {.val {n_samples_un}} column{?s} and",
          "{.arg data_source_age} has {.val {n_samples_age}} level{?s}."
        ),
        "i" = "Store the samples as columns of {.arg age_uncertainty}."
      )
    )

    # save as dataframe
    age_un <- data.frame(age_uncertainty)

    names(age_un) <- row.names(dat_age)

    util_check_condition(
      condition =
        base::ncol(age_un) == 0 ||
          !base::all(
            base::apply(
              age_un,
              2,
              function(x) base::length(base::unique(x)) == 1
            )
          ),
      msg = paste(
        "{.arg age_uncertainty} must have more than one distinct value in at",
        "least one column."
      )
    )
  } else {
    age_un <- NULL
  }

  # 2.4 Missing values ---
  if (any(is.na(dat_community))) {
    if (isFALSE(silent)) {
      util_output_warning(
        msg = paste(
          "{.arg data_source_community} contains missing values, which were",
          "replaced by 0."
        ),
        type = "danger"
      )
    }

    dat_community <-
      dat_community %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::everything(),
          ~ tidyr::replace_na(.x, 0)
        )
      )
  }

  if (any(is.na(dat_age$age))) {
    if (isFALSE(silent)) {
      util_output_warning(
        msg = paste(
          "{.arg data_source_age} contains missing ages; these samples were",
          "removed."
        ),
        type = "danger"
      )
    }

    dat_age <-
      dat_age %>%
      tidyr::drop_na("age")
  }

  # 2.5 Summary  ----

  # create list of 3 variables pollen, age, age_un
  dat_merge <-
    list(
      community = dat_community,
      age = dat_age,
      age_un = age_un
    )

  #  exclude redundnat rows and columns
  dat_merge <-
    reduce_data(
      data_source_reduce = dat_merge,
      check_taxa = TRUE,
      check_levels = TRUE
    )

  if (isFALSE(silent) && isTRUE(verbose)) {
    check_data(
      data_source_check = dat_merge,
      silent = silent
    )

    util_output_comment(
      msg = "Data extraction finished.",
      type = "success"
    )
  }

  return(dat_merge)
}
