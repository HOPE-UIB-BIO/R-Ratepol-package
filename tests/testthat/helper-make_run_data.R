# Build data_run[[1]] - list with $data and $bins
# for use in subset_samples, run_iteration, and related tests
make_run_data <- function() {
  data_prepared <-
    suppressWarnings(
      prepare_data(
        data_source_prep = make_extracted_data(),
        working_units = "bins",
        bin_size = 500,
        rand = 1
      )
    )

  purrr::chuck(
    util_flatten_list_by_one(data_prepared),
    1
  )
}
