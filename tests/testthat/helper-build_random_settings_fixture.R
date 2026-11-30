# Arguments of estimate_roc() for the first record of example_data, one
#    list per source of random draws: age sequences drawn from
#    age_uncertainty, random bin selection, and rarefaction. Each setting
#    has only that one source of random draws.
build_random_settings_fixture <- function() {
  data_community <-
    purrr::chuck(RRatepol::example_data, "pollen_data", 1)

  data_age <-
    purrr::chuck(RRatepol::example_data, "sample_age", 1)

  res <-
    list(
      age_uncertainty = list(
        data_source_community = data_community,
        data_source_age = data_age,
        age_uncertainty =
          purrr::chuck(RRatepol::example_data, "age_uncertainty", 1),
        working_units = "levels",
        rand = 4
      ),
      bin_selection = list(
        data_source_community = data_community,
        data_source_age = data_age,
        working_units = "MW",
        bin_size = 500,
        number_of_shifts = 2,
        bin_selection = "random",
        rand = 4
      ),
      rarefaction = list(
        data_source_community = data_community,
        data_source_age = data_age,
        working_units = "levels",
        standardise = TRUE,
        n_individuals = 150,
        rand = 4
      )
    )

  return(res)
}
