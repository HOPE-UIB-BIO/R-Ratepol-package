# estimate_roc() reports its settings and warnings

    Code
      base::invisible(estimate_roc(data_source_community = purrr::chuck(RRatepol::example_data,
      "pollen_data", 1), data_source_age = purrr::chuck(RRatepol::example_data,
      "sample_age", 1), working_units = "MW", bin_selection = "random", standardise = TRUE,
      n_individuals = 150, time_standardisation = 250, rand = 10, use_parallel = FALSE,
      seed = 900723))
    Message
      
      -- RRatepol started <time> ----------------------------------------
      i Working Units: moving-window binning with 500-year bins and 5 shifts of the
      window.
      i Bin selection: one sample at random in each bin.
    Condition
      Warning:
      `bin_selection` is "random" with only 10 runs.
      i Increase `rand` to at least 100.
    Message
      i Time standardisation: RoC is reported as dissimilarity per 250 years.
      i `time_standardisation` differs from `bin_size`, so RoC is reported per a
      different time span than the bin size; keeping the two equal is recommended.
      i Standardisation: each Working Unit is rarefied to 150 individuals, or to the
      smallest count in the data if that is lower.
    Condition
      Warning:
      `standardise = TRUE` is used with only 10 runs.
      i Increase `rand` to at least 100.
    Output
    Message
      v RRatepol finished <time>, after <run time>.

# estimate_roc() with verbose = TRUE reports each step

    Code
      base::invisible(estimate_roc(data_source_community = purrr::chuck(RRatepol::example_data,
      "pollen_data", 1), data_source_age = purrr::chuck(RRatepol::example_data,
      "sample_age", 1), smooth_method = "grim", working_units = "levels", rand = NULL,
      use_parallel = FALSE, verbose = TRUE))
    Message
      
      -- RRatepol started <time> ----------------------------------------
      i Working Units: individual levels.
      i Time standardisation: RoC is reported as dissimilarity per 500 years.
      
      -- Data extraction --
      
      i Community data: 63 samples and 47 taxa.
      i Age data: 63 samples.
      i Age uncertainty: not provided.
      i Missing values: 0 in the community data and 0 in the age data.
      i Sample totals in the community data: minimum 362, maximum 691, mean 506, and
      median 505.
      i Ages: minimum -21, maximum 8402, mean 4426, and median 4628.
      v Data extraction finished.
      i Smoothing: Grimm's method with 5 to 9 samples and a maximum age range of 500
      years.
      i Community data: 63 samples and 47 taxa.
      i Age data: 63 samples.
      i Age uncertainty: not provided.
      i Missing values: 0 in the community data and 0 in the age data.
      i Sample totals in the community data: minimum 427, maximum 570, mean 506, and
      median 509.
      i Ages: minimum -21, maximum 8402, mean 4426, and median 4628.
      
      -- Estimation --
      
      i Number of estimations (runs times window shifts): 1.
    Output
    Message
      i Converting the community data to proportions.
      i Dissimilarity coefficient: Euclidean distance.
    Output
    Message
      v RRatepol finished <time>, after <run time>.

