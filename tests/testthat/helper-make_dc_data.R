# Build pre-processed community data suitable as input to
# estimate_dissimilarity_coefficient().
make_dc_data <- function(sel_method = "proportions") {
  data_extracted <-
    suppressWarnings(
      extract_data(
        data_community_extract =
          RRatepol::example_data$pollen_data[[1]],
        data_age_extract =
          RRatepol::example_data$sample_age[[1]],
        age_uncertainty =
          RRatepol::example_data$age_uncertainty[[1]],
        silent = TRUE
      )
    )

  data_smooth <-
    suppressWarnings(
      smooth_community_data(
        data_source_smooth = data_extracted,
        smooth_method = "shep"
      )
    )

  data_reduced <-
    reduce_data(
      data_source_reduce = data_smooth,
      check_taxa = TRUE,
      check_levels = TRUE
    )

  data_prepared <-
    suppressWarnings(
      prepare_data(
        data_source_prep = data_reduced,
        working_units = "bins",
        bin_size = 500,
        rand = 1
      )
    )

  data_flat <-
    purrr::chuck(
      util_flatten_list_by_one(data_prepared),
      1
    )

  data_subset <-
    subset_samples(
      data_source_subset = purrr::chuck(data_flat, "data"),
      data_source_bins = purrr::chuck(data_flat, "bins"),
      bin_selection = "first"
    ) |>
    (\(x) reduce_data_simple(data_source_reduce = x))()

  n_individuals <-
    min(
      c(
        rowSums(
          subset_community(data_subset),
          na.rm = TRUE
        ),
        150
      )
    )

  data_subset <-
    reduce_data_simple(
      data_source_reduce =
        data_subset[
          rowSums(
            subset_community(data_subset),
            na.rm = TRUE
          ) >= n_individuals,
        ]
    )

  base::set.seed(123)
  standardise_community_data(
    data_source_standard = data_subset,
    n_individuals = n_individuals
  ) |>
    (\(x) reduce_data_simple(data_source_reduce = x))() |>
    transform_into_proportions(
      sel_method = sel_method
    )
}
