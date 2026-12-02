# Build minimal extracted data (output of extract_data)
make_extracted_data <- function() {
  suppressWarnings(
    extract_data(
      data_community_extract =
        RRatepol::example_data$pollen_data[[1]],
      data_age_extract =
        RRatepol::example_data$sample_age[[1]],
      silent = TRUE
    )
  )
}
