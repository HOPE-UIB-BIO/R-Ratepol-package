# Build a minimal estimate_roc() result for detect_peak_points /
# detect_sni tests. Runs once per test session (results are
# reproducible because rand = 1 and a fixed seed is used).
make_roc_data <- function() {
  estimate_roc(
    data_source_community =
      RRatepol::example_data$pollen_data[[1]],
    data_source_age =
      RRatepol::example_data$sample_age[[1]],
    smooth_method = "shep",
    smooth_n_points = 5,
    working_units = "levels",
    bin_size = 500,
    number_of_shifts = 1,
    bin_selection = "first",
    standardise = FALSE,
    n_individuals = 150,
    dissimilarity_coefficient = "euc",
    tranform_to_proportions = TRUE,
    rand = 1,
    use_parallel = FALSE,
    silent = TRUE
  )
}
