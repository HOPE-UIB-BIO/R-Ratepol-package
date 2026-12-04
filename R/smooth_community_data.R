#' @title Smooth the community data
#'
#' @param data_source_smooth
#' List with `community`, and `age`
#' @param round_results
#' Logical. Should smoothed values be rounded to integers?
#' @inheritParams estimate_roc
#' @description
#' Apply one of five smoothing methods to each taxon in the community
#' data before RoC is computed.
#' @return
#' The input `list` with the `community` element replaced by the smoothed
#' values.
#' @seealso [estimate_roc()]
#' @references
#' Davis, J.C., 1986. Statistics and Data Analysis in Geology, 2nd edn.
#' J. Wiley & Sons, New York.
#'
#' Grimm, E.C., Jacobson, G.L., 1992. Fossil-pollen evidence for abrupt
#' climate changes during the past 18000 years in eastern North America.
#' Clim. Dyn. 6, 179-184.
#'
#' Wilkinson, L., 2005. The Grammar of Graphics. Springer-Verlag, New York.
#' @keywords internal
smooth_community_data <- function(
  data_source_smooth,
  smooth_method = c("m.avg", "grim", "age.w", "shep"),
  smooth_n_points = 5,
  smooth_n_max = 9,
  smooth_age_range = 500,
  round_results = FALSE,
  verbose = FALSE,
  silent =FALSE
) {
  # ----------------------------------------------
  # SETUP -----
  # ----------------------------------------------
  # Mandatory assertions for all methods:
  util_check_class(data_source_smooth, "list")

  n_samples <-
    nrow(data_source_smooth$community)

  # Assert that community is not empty
  util_check_condition(
    condition = isTRUE(n_samples > 0),
    msg = paste(
      "{.arg data_source_smooth} must have a {.field community} element",
      "with at least one row."
    )
  )

  util_check_condition(
    condition = ncol(data_source_smooth$community) > 0,
    msg = paste(
      "{.arg data_source_smooth} must have a {.field community} element",
      "with at least one column."
    )
  )

  # Assert community and age have the same rownames
  util_check_condition(
    condition = identical(
      rownames(data_source_smooth$community),
      rownames(data_source_smooth$age)
    ),
    msg = paste(
      "The {.field community} and {.field age} elements of",
      "{.arg data_source_smooth} must have identical row names."
    )
  )

  # Assert all values in community are numeric
  util_check_condition(
    condition = all(
      sapply(data_source_smooth$community, is.numeric)
    ),
    msg = paste(
      "All columns of the {.field community} element of",
      "{.arg data_source_smooth} must be numeric."
    )
  )

  # Assert that there are no NAs
  n_na_community <-
    sum(is.na(data_source_smooth$community))

  util_check_condition(
    condition = n_na_community == 0,
    msg = c(
      paste(
        "The {.field community} element of {.arg data_source_smooth}",
        "must not contain missing values."
      ),
      "x" = "It contains {.val {n_na_community}} missing value{?s}."
    )
  )

  n_na_age <-
    sum(is.na(data_source_smooth$age))

  util_check_condition(
    condition = n_na_age == 0,
    msg = c(
      paste(
        "The {.field age} element of {.arg data_source_smooth}",
        "must not contain missing values."
      ),
      "x" = "It contains {.val {n_na_age}} missing value{?s}."
    )
  )

  # Assert age is sorted
  util_check_condition(
    condition = is.unsorted(data_source_smooth$age$age) == FALSE,
    msg = paste(
      "The {.field age} column of {.arg data_source_smooth} must be sorted",
      "in increasing order."
    )
  )

  # Assert smooth_method is character and valid
  util_check_class(smooth_method, "character")

  smooth_method <-
    match.arg(
      smooth_method,
      choices = c("m.avg", "grim", "age.w", "shep")
    )

  # Assert smooth_n_points is a single number, not above the N of samples
  util_check_condition(
    condition = length(smooth_n_points) == 1,
    msg = paste(
      "{.arg smooth_n_points} must have length 1, not",
      "{.val {length(smooth_n_points)}}."
    )
  )

  util_check_condition(
    condition = is.numeric(smooth_n_points),
    msg = paste(
      "{.arg smooth_n_points} must be numeric, not",
      "{.cls {class(smooth_n_points)}}."
    )
  )

  # The window half-widths are computed from smooth_n_points without
  #    rounding, so it must be a whole number
  util_check_if_integer(smooth_n_points)

  util_check_condition(
    condition = smooth_n_points <= n_samples,
    msg = c(
      paste(
        "{.arg smooth_n_points} must not exceed the number of samples in",
        "{.field community}."
      ),
      "x" = paste(
        "{.arg smooth_n_points} is {.val {smooth_n_points}} and",
        "{.field community} has {.val {n_samples}} sample{?s}."
      )
    )
  )

  # Assert that logical parameters are logical and either TRUE or FALSE
  util_check_flag(round_results)
  util_check_flag(verbose)
  util_check_flag(silent)

  # Method-specific assertions:
  if (smooth_method == "shep") {
    # must be > 2
    util_check_condition(
      condition = smooth_n_points > 2,
      msg = paste(
        "{.arg smooth_n_points} must be greater than 2 for the",
        "{.val {smooth_method}} method, not {.val {smooth_n_points}}."
      )
    )
  }

  if (smooth_method %in% c("m.avg", "age.w", "grim")) {
    util_check_condition(
      condition = smooth_n_points > 0,
      msg = paste(
        "{.arg smooth_n_points} must be positive, not",
        "{.val {smooth_n_points}}."
      )
    )

    # must be odd
    util_check_condition(
      condition = smooth_n_points %% 2 != 0,
      msg = "{.arg smooth_n_points} must be odd, not {.val {smooth_n_points}}."
    )

    if (smooth_method %in% c("age.w", "grim")) {
      # smooth_age_range must be length 1
      util_check_condition(
        condition = length(smooth_age_range) == 1,
        msg = paste(
          "{.arg smooth_age_range} must have length 1, not",
          "{.val {length(smooth_age_range)}}."
        )
      )

      # smooth_age_range must be numeric
      util_check_condition(
        condition = is.numeric(smooth_age_range),
        msg = paste(
          "{.arg smooth_age_range} must be numeric, not",
          "{.cls {class(smooth_age_range)}}."
        )
      )

      if (smooth_method == "grim") {
        # smooth_n_max must be numeric, length 1 and odd
        util_check_condition(
          condition = is.numeric(smooth_n_max),
          msg = paste(
            "{.arg smooth_n_max} must be numeric, not",
            "{.cls {class(smooth_n_max)}}."
          )
        )

        util_check_condition(
          condition = length(smooth_n_max) == 1,
          msg = paste(
            "{.arg smooth_n_max} must have length 1, not",
            "{.val {length(smooth_n_max)}}."
          )
        )

        util_check_if_integer(smooth_n_max)

        util_check_condition(
          condition = smooth_n_max %% 2 != 0,
          msg = "{.arg smooth_n_max} must be odd, not {.val {smooth_n_max}}."
        )

        util_check_condition(
          condition = smooth_n_max <= n_samples,
          msg = c(
            paste(
              "{.arg smooth_n_max} must not exceed the number of samples in",
              "{.field community}."
            ),
            "x" = paste(
              "{.arg smooth_n_max} is {.val {smooth_n_max}} and",
              "{.field community} has {.val {n_samples}} sample{?s}."
            )
          )
        )

        # smooth_n_points must be < smooth_n_max
        util_check_condition(
          condition = smooth_n_points < smooth_n_max,
          msg = c(
            paste(
              "{.arg smooth_n_points} must be less than {.arg smooth_n_max}",
              "for the {.val {smooth_method}} method."
            ),
            "x" = paste(
              "{.arg smooth_n_points} is {.val {smooth_n_points}} and",
              "{.arg smooth_n_max} is {.val {smooth_n_max}}."
            )
          )
        )
      }
    }
  }

  # ----------------------------------------------
  # Additional information -----
  # ----------------------------------------------

  if (isFALSE(silent) && isTRUE(verbose)) {
    switch(
      smooth_method,
      "m.avg" = {
        util_output_comment(
          msg = paste(
            "{.strong Smoothing:} moving average over",
            "{.val {smooth_n_points}} samples."
          )
        )
      },
      "grim" = {
        util_output_comment(
          msg = paste(
            "{.strong Smoothing:} Grimm's method with {.val {smooth_n_points}}",
            "to {.val {smooth_n_max}} samples and a maximum age range of",
            "{.val {smooth_age_range}} years."
          )
        )
      },
      "age.w" = {
        util_output_comment(
          msg = paste(
            "{.strong Smoothing:} age-weighted average over",
            "{.val {smooth_n_points}} samples with an age threshold of",
            "{.val {smooth_age_range}} years."
          )
        )
      },
      "shep" = {
        util_output_comment(
          msg = "{.strong Smoothing:} Shepard's 5-term filter."
        )
      }
    )
  }

  # ----------------------------------------------
  # CALCULATION -----
  # ----------------------------------------------

  # split data into 2 datasets
  dat_community <- as.data.frame(data_source_smooth$community)
  dat_age <- as.data.frame(data_source_smooth$age)

  # pre-allocate some space
  focus_par <- matrix(data = NA, nrow = nrow(dat_age), ncol = 2)

  # Number of samples on each side of a sample in its starting window, so
  #    that the window holds smooth_n_points samples (both are odd). For
  #    "grim", the windows of the first n_half_window_max samples start at
  #    the first sample; the other methods ignore smooth_n_max
  n_half_window <-
    (smooth_n_points - 1) / 2

  if (
    smooth_method == "grim"
  ) {
    n_half_window_max <-
      (smooth_n_max - 1) / 2
  }

  # Shepard's filter always uses two samples on each side; smooth_n_points
  #    only sets how many samples at each end are left unsmoothed. round()
  #    rounds halves to the even number, so 3 and 5 give 2, 7 and 9 give 4
  n_shep_unsmoothed <-
    round(0.5 * smooth_n_points)

  # for every species
  for (j in 1:ncol(dat_community)) {
    # select the species
    col_work <- .subset2(dat_community, j)

    # create empty vector of same lengt for values to be saved
    col_res <- rep(0, length(col_work))

    for (i in 1:nrow(dat_community)) {
      # for each sample

      # ----------------------------------------------
      # MOVING AVERAGE SMOOTHING -----
      # ----------------------------------------------
      if (smooth_method == "m.avg") {
        # Samples near beginning (moving window truncated)
        if (i < n_half_window + 1) {
          focus_par[i, ] <- c(1, (i + n_half_window))
        } else {
          # Samples near end
          if (i > nrow(dat_age) - n_half_window) {
            focus_par[i, ] <-
              c(
                (i - n_half_window),
                nrow(dat_age)
              )
          } else {
            focus_par[i, ] <-
              c(
                (i - n_half_window),
                (i + n_half_window)
              )
          }
        }
        col_res[i] <-
          mean(col_work[focus_par[i, 1]:focus_par[i, 2]])
      }

      # ----------------------------------------------
      # GRIMMM SMOOTHING -----
      # ----------------------------------------------
      if (smooth_method == "grim") {
        # Samples near beginning (moving window truncated)
        if (i < n_half_window_max + 1) {
          focus_par[i, 1] <- 1

          focus_par[i, 2] <-
            (i + n_half_window)

          focus_par[i, ] <-
            util_search_parameter(
              focus_par[i, 1],
              focus_par[i, 2],
              smooth_age_range,
              smooth_n_max,
              smooth_n_points,
              dat_age,
              dat_community
            )
        } else {
          # Samples near end
          if (i > nrow(dat_age) - n_half_window) {
            focus_par[i, 1] <-
              (i - n_half_window)

            focus_par[i, 2] <-
              nrow(dat_age)

            focus_par[i, ] <-
              util_search_parameter(
                focus_par[i, 1],
                focus_par[i, 2],
                smooth_age_range,
                smooth_n_max,
                smooth_n_points,
                dat_age,
                dat_community
              )
          } else {
            focus_par[i, 1] <-
              (i - n_half_window)

            focus_par[i, 2] <-
              (i + n_half_window)

            focus_par[i, ] <-
              util_search_parameter(
                focus_par[i, 1],
                focus_par[i, 2],
                smooth_age_range,
                smooth_n_max,
                smooth_n_points,
                dat_age,
                dat_community
              )
          }
        }
        col_res[i] <-
          mean(col_work[focus_par[i, 1]:focus_par[i, 2]])
      }

      # ----------------------------------------------
      # AGE-WEIGHTED SMOOTHING -----
      # ----------------------------------------------
      if (smooth_method == "age.w") {
        # Samples near beginning (moving window truncated)
        if (i < n_half_window + 1) {
          focus_par[i, ] <-
            c(
              1,
              (i + n_half_window)
            )
        } else {
          # Samples near end
          if (i > nrow(dat_age) - n_half_window) {
            focus_par[i, ] <-
              c(
                (i - n_half_window),
                nrow(dat_age)
              )
          } else {
            focus_par[i, ] <-
              c(
                (i - n_half_window),
                (i + n_half_window)
              )
          }
        }

        # create small df with values around observed sample
        #   (in range of offset)
        df_work <-
          data.frame(
            values = col_work[focus_par[i, 1]:focus_par[i, 2]],
            age = dat_age$age[focus_par[i, 1]:focus_par[i, 2]],
            weight = 1
          )

        # Weith of points is calculated as smooth_age_range / distance
        #   bewtween oldest and youngest points.
        # If cannot be smaller than 1. Values very far away from the point
        F_age_dist <- abs(df_work$age - dat_age$age[i])

        const <- smooth_age_range / F_age_dist

        const[const > 1] <- 1

        df_work$weight <- const

        col_res[i] <-
          stats::weighted.mean(df_work$values, df_work$weight)
      }

      # ----------------------------------------------
      # Shepard's 5-term filter -----
      # ----------------------------------------------
      if (smooth_method == "shep") {
        if (i < n_shep_unsmoothed + 1) {
          col_res[i] <- col_work[i]
        } else {
          if (i > nrow(dat_age) - n_shep_unsmoothed) {
            col_res[i] <- col_work[i]
          } else {
            w.value <-
              (17 *
                .subset(col_work, i) +
                12 * (.subset(col_work, i + 1) + .subset(col_work, i - 1)) -
                3 * (.subset(col_work, i + 2) + .subset(col_work, i - 2))) /
              35
            if (w.value < 0) {
              w.value <- 0
            }
            col_res[i] <- w.value
          }
        }
      }
    }
    dat_community[, j] <- col_res
  }

  if (isTRUE(round_results)) {
    dat_community <- round(dat_community)
  }

  final_list <-
    list(
      community = dat_community,
      age = dat_age,
      age_un = data_source_smooth$age_un
    )

  return(final_list)
}
