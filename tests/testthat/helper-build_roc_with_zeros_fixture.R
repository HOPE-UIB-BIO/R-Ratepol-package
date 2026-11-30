# RoC of the first example record smoothed by the Grimm method, which
#    gives RoC values of zero between Working Units with identical
#    composition
build_roc_with_zeros_fixture <- function() {
  res <-
    estimate_roc(
      data_source_community = RRatepol::example_data$pollen_data[[1]],
      data_source_age = RRatepol::example_data$sample_age[[1]],
      smooth_method = "grim",
      smooth_n_points = 5,
      working_units = "levels",
      bin_selection = "first",
      standardise = FALSE,
      dissimilarity_coefficient = "euc",
      rand = 1,
      use_parallel = FALSE,
      silent = TRUE
    )

  return(res)
}
