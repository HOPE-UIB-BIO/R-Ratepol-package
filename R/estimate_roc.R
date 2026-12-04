#' @title Estimate rate of change
#' @description
#' Estimate the Rate of Change (RoC) in community composition along a
#' temporal sequence. RoC is defined as the dissimilarity between consecutive
#' Working Units (WUs), standardised by the age difference between them.
#' @param data_source_community
#' `data.frame`. Community data with taxa as columns and samples as rows.
#' The first column must be named `sample_id` (`character`).
#' @param data_source_age
#' `data.frame` with two columns:
#' \itemize{
#' \item `sample_id` - unique identifier of each level (`character`)
#' \item `age` - age of the level (`numeric`)
#' }
#' @param age_uncertainty
#' Optional age-uncertainty matrix from an age-depth model. Either:
#' \itemize{
#' \item A `matrix` with one column per sample and one row per age sequence
#' drawn from a posterior age-depth model. One row is randomly selected at
#' the start of each randomisation run. Used only when `rand` is set; with
#' `rand = NULL`, the single run uses the point ages.
#' \item `NULL` (default) - age uncertainties are not used.
#' }
#' @param smooth_method
#' `character`. Smoothing method applied to each taxon before RoC is
#' computed.
#' \itemize{
#' \item `"none"` - no smoothing (default)
#' \item `"shep"` - Shepard's 5-term filter (Davis, 1986; Wilkinson, 2005)
#' \item `"m.avg"` - moving average
#' \item `"age.w"` - age-weighted average
#' \item `"grim"` - Grimm's smoothing (Grimm & Jacobson, 1992). The
#' window of each sample starts with the `smooth_n_points` samples
#' centred on it, except that the windows of the first
#' `(smooth_n_max - 1) / 2` samples start at the first sample (with the
#' defaults, the window of sample 4 starts with samples 1 to 6). It
#' widens by one sample on each side at a time, in at most
#' `smooth_n_max - smooth_n_points` steps, while it spans less than
#' `smooth_age_range` years and has at most `smooth_n_max` samples.
#' Windows near the ends of the sequence can therefore stay smaller than
#' `smooth_n_max`. The window is not always centred on its sample, and
#' neighbouring samples can end up with the same window. Their smoothed
#' values are then identical, and the RoC between them is zero.
#' }
#' @param smooth_n_points
#' `numeric`. Number of samples in the window of moving average and
#' age-weighted smoothing, and in the starting window of Grimm smoothing:
#' the sample and `(smooth_n_points - 1) / 2` samples on each side (for
#' Grimm, see the exception at the start of the sequence under
#' `smooth_method`). Near the ends of the sequence, the window is cut at
#' the first or last sample and holds fewer samples. Must be a positive,
#' odd whole number. Shepard's filter always uses the sample and two
#' samples on each side; for it, `smooth_n_points` (a whole number greater
#' than 2) only sets how many samples at each end of the sequence are left
#' unsmoothed:
#' `smooth_n_points / 2`, rounded to the nearest whole number with halves
#' rounded to the even number (2 for 3 to 5, 4 for 7 to 9).
#' @param smooth_age_range
#' `numeric`. Maximum age range (in years) for Grimm and age-weighted
#' smoothing windows.
#' @param smooth_n_max
#' `numeric`. Maximum number of samples included in a Grimm smoothing
#' window. Must be an odd whole number larger than `smooth_n_points`.
#' @param working_units
#' `character`. Strategy used to define Working Units between which
#' dissimilarity is calculated.
#' \itemize{
#' \item `"levels"` - each stratigraphical level is its own WU.
#' \item `"bins"` - one representative level is selected from each time
#' bin of width `bin_size`.
#' \item `"MW"` - moving-window binning: selective binning is repeated
#' `number_of_shifts` times, shifting the window by
#' `bin_size / number_of_shifts` years each time. All results are
#' retained and summarised together.
#' }
#' @param bin_size
#' `numeric`. Width of each time bin in years. Used when `working_units`
#' is `"bins"` or `"MW"`.
#' @param number_of_shifts
#' `numeric`. Number of window shifts in moving-window binning
#' (`working_units = "MW"`).
#' @param bin_selection
#' `character`. Rule for selecting one level from each bin.
#' \itemize{
#' \item `"random"` (default) - a level is selected at random.
#' \item `"first"` - the level closest to the start of the bin is
#' selected.
#' }
#' @param standardise
#' `logical`. If `TRUE`, assemblage counts in each WU are rarefied to
#' `n_individuals` before dissimilarity is computed.
#' @param n_individuals
#' `numeric`. Number of individuals to rarefy to when
#' `standardise = TRUE`. Automatically reduced to the smallest count in
#' the sequence if any WU has fewer individuals.
#' @param dissimilarity_coefficient
#' `character`. Dissimilarity coefficient used to compare consecutive WUs.
#' See `vegan::vegdist()` for details.
#' \itemize{
#' \item `"euc"` - Euclidean distance
#' \item `"euc.sd"` - standardised Euclidean distance
#' \item `"chord"` - Chord distance
#' \item `"chisq"` - Chi-squared coefficient
#' \item `"gower"` - Gower's distance
#' \item `"bray"` - Bray-Curtis dissimilarity
#' }
#' @param tranform_to_proportions
#' `logical`. If `TRUE` (default), community data are converted to
#' proportions before dissimilarity is computed.
#' @param rand
#' `numeric`. Number of randomisation runs. Set to `NULL` (default) for a
#' single run. The single run uses the point ages (`age_uncertainty` is
#' not used), and it is deterministic unless samples are selected at
#' random (`bin_selection = "random"` with `working_units = "bins"` or
#' `"MW"`) or counts are rarefied (`standardise = TRUE`). With these
#' settings or with `age_uncertainty`, fewer than 100 runs (including
#' `NULL`) give a warning unless `silent = TRUE`. With 100 runs or more,
#' a warning gives the recommended number of runs when the Monte Carlo
#' error is too large (see Details and [check_rand()]).
#' @param use_parallel
#' Controls parallel computation of randomisation runs.
#' \itemize{
#' \item `FALSE` (default) - single core only.
#' \item `TRUE` - all cores available to the R session, as reported by
#' [parallelly::availableCores()]. This respects the cores allocated to a
#' job by an HPC scheduler (for example SLURM), container limits, and the
#' option `mc.cores`. If only one core is available, runs on a single
#' core.
#' \item A positive `numeric` - use that many cores. `1` is the same as
#' `FALSE`.
#' }
#' When the runs draw random numbers (random bin selection or
#' `standardise = TRUE`), each run has its own random-number stream,
#' created before the runs start. Seeded results (see Details of
#' [estimate_roc()]) are therefore identical for any value of
#' `use_parallel` and `silent`.
#' @param seed
#' Seed of the random draws of the call: the age sequences drawn from
#' `age_uncertainty`, random bin selection, and rarefaction.
#' \itemize{
#' \item `NULL` (default) - the random-number generator of the R session is
#' used, so the results depend on its state. Call [set.seed()] right before
#' `estimate_roc()` for reproducible results.
#' \item A single whole `numeric` between `-.Machine$integer.max` and
#' `.Machine$integer.max` - all random draws of the call come from a
#' generator seeded with `seed`, and the generator of the R session is left
#' unchanged. The same `seed` and settings give identical results in any R
#' session, whatever random draws came before the call.
#' }
#' See Details.
#' @param interest_threshold
#' `numeric`. Optional. Samples older than this age are excluded from
#' the output.
#' @param time_standardisation
#' `numeric`. Time unit for RoC values. RoC is reported as dissimilarity
#' per `time_standardisation` years. Defaults to `bin_size` when `NULL`.
#' @param verbose
#' `logical`. If `TRUE`, print progress messages during computation.
#' @param silent
#' `logical`. If `TRUE`, suppress all console output (overrides
#' `verbose`).
#' @return
#' A `tibble` with one row per Working Unit (WU) pair, sorted by age, with
#' columns:
#' \itemize{
#' \item `Working_Unit` - label of the WU pair
#' \item `Age` - median age of the WU pair across randomisation runs
#' \item `ROC` - median RoC score across randomisation runs
#' \item `ROC_up` - 97.5 % quantile of RoC across randomisation runs,
#' the upper bound of the 95 % interval
#' \item `ROC_dw` - 2.5 % quantile of RoC across randomisation runs, the
#' lower bound of the 95 % interval
#' \item `n_runs` - number of randomisation runs with a RoC value for the
#' WU pair
#' \item `ROC_mc_error`, `ROC_up_mc_error`, `ROC_dw_mc_error` - Monte
#' Carlo standard errors of `ROC`, `ROC_up`, and `ROC_dw`: how much these
#' values vary between calls with different seeds. `NA` when there are
#' too few runs to estimate them, for example with `rand = NULL`.
#' Estimates from fewer than 100 runs are unreliable (see [check_rand()]).
#' }
#' @details
#' RoC between two consecutive WUs is computed as dissimilarity divided
#' by the age difference between the WUs, scaled by
#' `time_standardisation`. When `rand > 1`, the full computation is
#' repeated `rand` times; in each run, one age sequence is drawn at
#' random from `age_uncertainty` (if supplied) and, when
#' `standardise = TRUE`, assemblage counts are independently rarefied.
#' The final RoC value for each WU pair is the median across all runs;
#' the 2.5 % and 97.5 % quantiles are returned as the bounds of a 95 %
#' interval.
#'
#' With a finite number of runs, these summaries have Monte Carlo error,
#' which falls with the square root of the number of runs. It is
#' estimated for each WU pair as the exact bootstrap standard error of the
#' order statistic nearest to each summary (Maritz and Jarrett, 1978),
#' which is computed without resampling and draws no random numbers. With
#' 100 runs or more and `silent = FALSE`, a warning gives the recommended
#' number of runs when the error exceeds 10 % of the width of the 95 %
#' interval in at least 10 % of the assessed WU pairs. Use [check_rand()]
#' for details and other tolerances.
#'
#' Results are reproducible in two ways. With `seed`, a call gives the same
#' results whatever random draws came before it in the R session, and it
#' leaves the generator of the session unchanged. It draws with R's default
#' generator (`"Mersenne-Twister"` with the `"Inversion"` normal kind and
#' the `"Rejection"` sample kind), whatever kind the session uses, so
#' `seed = x` gives the same results as `set.seed(x)` followed by a call
#' with `seed = NULL` in a session with the default generator. With
#' `seed = NULL`, [set.seed()] right before the call also gives
#' reproducible results, but any random draw in between, for example an
#' earlier call of `estimate_roc()` in a loop over records, changes them,
#' and the call advances the generator of the session when it draws random
#' numbers.
#' @section Progress bar:
#' With `silent = FALSE`, the randomisation runs show the progress bar set
#' by `pbapply::pboptions()`: by default a timer bar in interactive
#' sessions and no bar otherwise (for example with `Rscript`, in
#' `R CMD check`, or when rendering documents). A type chosen with
#' `pbapply::pboptions(type = ...)` is used as it is. `verbose` does not
#' affect the bar. With `silent = TRUE`, no bar is shown, and the
#' progress-bar setting of the session is restored after the call.
#' @seealso
#' [check_rand()], [detect_peak_points()], [plot_roc()]
#' @references
#' Birks, H.J.B., Gordon, A.D., 1985. Numerical Methods in Quaternary
#' Pollen Analysis. Academic Press, London.
#'
#' Davis, J.C., 1986. Statistics and Data Analysis in Geology, 2nd edn.
#' J. Wiley & Sons, New York.
#'
#' Grimm, E.C., Jacobson, G.L., 1992. Fossil-pollen evidence for abrupt
#' climate changes during the past 18000 years in eastern North America.
#' Clim. Dyn. 6, 179-184.
#'
#' Maritz, J. S., Jarrett, R. G., 1978. A note on estimating the variance
#' of the sample median. Journal of the American Statistical Association
#' 73, 194-196. \doi{10.1080/01621459.1978.10480027}
#'
#' Wilkinson, L., 2005. The Grammar of Graphics. Springer-Verlag,
#' New York.
#' @export
#' @examples
#' \donttest{
#' data("example_data", package = "RRatepol")
#'
#' # Pollen counts, level ages, and age uncertainties of the first sequence
#' data_pollen <-
#'   purrr::chuck(example_data, "pollen_data", 1)
#'
#' data_age <-
#'   purrr::chuck(example_data, "sample_age", 1)
#'
#' mat_age_uncertainty <-
#'   purrr::chuck(example_data, "age_uncertainty", 1)
#'
#' # Basic use -----
#' # Each level is a Working Unit (WU), no smoothing, and a single run.
#' #    The result has one row per pair of neighbouring WUs.
#' data_roc_levels <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     dissimilarity_coefficient = "chisq"
#'   )
#'
#' data_roc_levels
#'
#' plot_roc(data_source = data_roc_levels)
#'
#' # Detailed progress messages (`verbose`) or none at all (`silent`)
#' data_roc_verbose <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     verbose = TRUE
#'   )
#'
#' data_roc_silent <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     silent = TRUE
#'   )
#'
#' # Smoothing -----
#' # Shepard's 5-term filter
#' data_roc_smooth_shep <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     smooth_method = "shep",
#'     silent = TRUE
#'   )
#'
#' # Moving average of 3 levels
#' data_roc_smooth_m_avg <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     smooth_method = "m.avg",
#'     smooth_n_points = 3,
#'     silent = TRUE
#'   )
#'
#' # Age-weighted average of 5 levels within 500 years
#' data_roc_smooth_age_w <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     smooth_method = "age.w",
#'     smooth_n_points = 5,
#'     smooth_age_range = 500,
#'     silent = TRUE
#'   )
#'
#' # Grimm's smoothing: windows of 3 to 9 levels spanning up to 500 years
#' data_roc_smooth_grim <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     smooth_method = "grim",
#'     smooth_n_points = 3,
#'     smooth_n_max = 9,
#'     smooth_age_range = 500,
#'     silent = TRUE
#'   )
#'
#' # Dissimilarity coefficients -----
#' # All coefficients, each on proportions (the default)
#' list_roc_coefficients <-
#'   c("euc", "euc.sd", "chord", "chisq", "gower", "bray") %>%
#'   purrr::set_names() %>%
#'   purrr::map(
#'     .f = ~ estimate_roc(
#'       data_source_community = data_pollen,
#'       data_source_age = data_age,
#'       dissimilarity_coefficient = .x,
#'       silent = TRUE
#'     )
#'   )
#'
#' # Euclidean distance on the raw counts
#' data_roc_counts <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     dissimilarity_coefficient = "euc",
#'     tranform_to_proportions = FALSE,
#'     silent = TRUE
#'   )
#'
#' # Binning -----
#' # One level per 500-year bin, the level closest to the start of the bin
#' data_roc_bins <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     working_units = "bins",
#'     bin_size = 500,
#'     bin_selection = "first",
#'     silent = TRUE
#'   )
#'
#' # Moving-window binning: 500-year bins shifted 5 times by 100 years.
#' #    Selecting the first level in each bin keeps a single run
#' #    deterministic.
#' data_roc_moving_window <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     working_units = "MW",
#'     bin_size = 500,
#'     number_of_shifts = 5,
#'     bin_selection = "first",
#'     silent = TRUE
#'   )
#'
#' # Output settings -----
#' # RoC per 1000 years, and only WUs younger than 8000 cal yr BP
#' data_roc_output <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     interest_threshold = 8000,
#'     time_standardisation = 1000,
#'     silent = TRUE
#'   )
#'
#' # Randomisation -----
#' # Age uncertainty, smoothing, one level selected at random in each
#' #    500-year bin, and rarefaction to 150 pollen grains. Each of the 100
#' #    runs draws a new age sequence, selection of levels, and rarefied
#' #    sample, here on 2 cores.
#' #    `seed` makes the results reproducible in any R session; calling
#' #    `set.seed(900723)` right before a call without `seed` works too.
#' #    100 runs are only a pilot, so a warning recommends more runs;
#' #    `check_rand()` gives the number of runs for a real analysis.
#' data_roc_randomised <-
#'   estimate_roc(
#'     data_source_community = data_pollen,
#'     data_source_age = data_age,
#'     age_uncertainty = mat_age_uncertainty,
#'     smooth_method = "shep",
#'     working_units = "bins",
#'     bin_size = 500,
#'     bin_selection = "random",
#'     standardise = TRUE,
#'     n_individuals = 150,
#'     dissimilarity_coefficient = "chisq",
#'     rand = 100,
#'     use_parallel = 2,
#'     seed = 900723
#'   )
#'
#' # `ROC_up` and `ROC_dw` give the 95 % interval across runs
#' plot_roc(
#'   data_source = data_roc_randomised,
#'   age_threshold = 8000
#' )
#' }
estimate_roc <- function(
  data_source_community,
  data_source_age,
  age_uncertainty = NULL,
  smooth_method = c("none", "m.avg", "grim", "age.w", "shep"),
  smooth_n_points = 5,
  smooth_age_range = 500,
  smooth_n_max = 9,
  working_units = c("levels", "bins", "MW"),
  bin_size = 500,
  number_of_shifts = 5,
  bin_selection = c("random", "first"),
  standardise = FALSE,
  n_individuals = 150,
  dissimilarity_coefficient = c(
    "euc",
    "euc.sd",
    "chord",
    "chisq",
    "gower",
    "bray"
  ),
  tranform_to_proportions = TRUE,
  rand = NULL,
  use_parallel = FALSE,
  seed = NULL,
  interest_threshold = NULL,
  time_standardisation = NULL,
  verbose = FALSE,
  silent = FALSE
) {
  # Start of the code

  #----------------------------------------------------------#
  # 0. Arguments check -----
  #----------------------------------------------------------#

  util_check_condition(
    condition = !missing(data_source_community),
    msg = paste(
      "{.arg data_source_community} must be supplied as a",
      "{.cls data.frame}."
    )
  )

  util_check_condition(
    condition = !missing(data_source_age),
    msg = "{.arg data_source_age} must be supplied as a {.cls data.frame}."
  )

  util_check_flag(silent)

  util_check_flag(verbose)

  util_check_class(data_source_community, "data.frame")

  util_check_class(data_source_age, "data.frame")

  util_check_class(age_uncertainty, c("NULL", "matrix"))

  util_check_class(working_units, "character")

  util_check_vector_values(working_units, c("levels", "bins", "MW"))

  working_units <- match.arg(working_units)

  if (is.null(time_standardisation)) {
    time_standardisation <- bin_size
  }
  util_check_class(time_standardisation, "numeric")

  util_check_if_integer(time_standardisation)

  if (working_units != "levels") {
    util_check_class(bin_size, "numeric")

    util_check_if_integer(bin_size)

    util_check_class(bin_selection, "character")

    util_check_vector_values(bin_selection, c("first", "random"))

    bin_selection <- match.arg(bin_selection)

    if (working_units == "MW") {
      util_check_class(number_of_shifts, "numeric")

      util_check_if_integer(number_of_shifts)
    }
  }

  util_check_flag(standardise)

  if (isTRUE(standardise)) {
    util_check_class(n_individuals, "numeric")

    util_check_if_integer(n_individuals)
  }

  util_check_flag(tranform_to_proportions)

  util_check_class(interest_threshold, c("NULL", "numeric"))

  if (!base::is.null(interest_threshold)) {
    util_check_condition(
      condition = base::length(interest_threshold) == 1,
      msg = c(
        "{.arg interest_threshold} must be {.code NULL} or a single number.",
        "x" = "It has length {.val {length(interest_threshold)}}."
      )
    )
  }

  util_check_class(smooth_method, "character")

  util_check_vector_values(
    smooth_method,
    c("none", "m.avg", "grim", "age.w", "shep")
  )

  smooth_method <- match.arg(smooth_method)

  if (!smooth_method %in% c("none", "shep")) {
    util_check_condition(
      condition = base::length(smooth_n_points) == 1,
      msg = c(
        "{.arg smooth_n_points} must be a single number.",
        "x" = "It has length {.val {length(smooth_n_points)}}."
      )
    )

    util_check_if_integer(smooth_n_points)

    util_check_condition(
      condition = smooth_n_points > 0,
      msg = paste(
        "{.arg smooth_n_points} must be positive,",
        "not {.val {smooth_n_points}}."
      )
    )

    util_check_condition(
      condition = smooth_n_points %% 2 != 0,
      msg = paste(
        "{.arg smooth_n_points} must be odd,",
        "not {.val {smooth_n_points}}."
      )
    )

    if (smooth_method != "m.avg") {
      util_check_class(smooth_age_range, "numeric")

      if (smooth_method == "grim") {
        util_check_condition(
          condition = base::length(smooth_n_max) == 1,
          msg = c(
            "{.arg smooth_n_max} must be a single number.",
            "x" = "It has length {.val {length(smooth_n_max)}}."
          )
        )

        util_check_if_integer(smooth_n_max)

        util_check_condition(
          condition = smooth_n_max %% 2 != 0,
          msg = paste(
            "{.arg smooth_n_max} must be odd,",
            "not {.val {smooth_n_max}}."
          )
        )

        util_check_condition(
          condition = smooth_n_points < smooth_n_max,
          msg = c(
            "{.arg smooth_n_max} must be larger than {.arg smooth_n_points}.",
            "x" = paste(
              "{.arg smooth_n_max} is {.val {smooth_n_max}} and",
              "{.arg smooth_n_points} is {.val {smooth_n_points}}."
            )
          )
        )
      }
    }
  }

  util_check_class(dissimilarity_coefficient, "character")

  util_check_vector_values(
    dissimilarity_coefficient,
    c("euc", "euc.sd", "chord", "chisq", "gower", "bray")
  )

  dissimilarity_coefficient <- match.arg(dissimilarity_coefficient)

  util_check_class(rand, c("NULL", "numeric"))

  if (isFALSE(is.null(rand))) {
    util_check_if_integer(rand)
  }

  util_check_class(use_parallel, c("logical", "numeric"))

  if (is.numeric(use_parallel)) {
    util_check_if_integer(use_parallel)

    util_check_condition(
      condition = use_parallel > 0,
      msg = paste(
        "{.arg use_parallel} must be a positive number of cores when",
        "numeric, not {.val {use_parallel}}."
      )
    )
  }

  util_check_class(seed, c("NULL", "numeric", "integer"))

  # set.seed() accepts whole numbers within the integer range
  if (
    isFALSE(is.null(seed))
  ) {
    util_check_if_integer(seed)

    n_seed_max <-
      .Machine[["integer.max"]]

    util_check_condition(
      condition = base::abs(seed) <= n_seed_max,
      msg = paste(
        "{.arg seed} must be between {.val {-n_seed_max}} and",
        "{.val {n_seed_max}}, not {.val {seed}}."
      )
    )
  }

  #--------------------------------------------------#
  # 0.1. Random-number generator -----
  #--------------------------------------------------#

  # With a seed, all random draws of the call come from a generator seeded
  #    here. The kinds are fixed, so that seed = x gives the same results
  #    as set.seed(x) in a session with R's default generator, whatever
  #    kind the session uses. The session's generator (state and kind) is
  #    restored on exit, also when the call errors.
  if (
    isFALSE(is.null(seed))
  ) {
    list_rng_state_session <-
      util_capture_rng_state()

    on.exit(
      util_restore_rng_state(rng_state = list_rng_state_session),
      add = TRUE
    )

    base::set.seed(
      seed = seed,
      kind = "Mersenne-Twister",
      normal.kind = "Inversion",
      sample.kind = "Rejection"
    )
  }

  #--------------------------------------------------#
  # 0.2. Report to user -----
  #--------------------------------------------------#

  start_time <- Sys.time()

  if (isFALSE(silent)) {
    start_time_text <-
      base::format(
        x = start_time,
        format = "%Y-%m-%d %H:%M:%S"
      )

    util_output_heading(
      msg = "RRatepol started {start_time_text}",
      size = "h1"
    )
  }

  # rand = NULL means a single run (see prepare_data()), which is below the
  #    recommended number of runs
  is_low_rand <-
    is.null(rand) || rand < 100

  n_runs <-
    ifelse(
      test = is.null(rand),
      yes = 1,
      no = rand
    )

  # A single run uses the point ages, so age_uncertainty needs rand
  if (isFALSE(is.null(age_uncertainty)) && is.null(rand)) {
    if (isFALSE(silent)) {
      util_output_warning(
        msg = base::c(
          paste(
            "{.arg age_uncertainty} is not used with {.code rand = NULL}:",
            "the single run uses the point ages."
          ),
          "i" = "Set {.arg rand} to use {.arg age_uncertainty}."
        ),
        type = "danger"
      )
    }
  }

  if (isFALSE(is.null(age_uncertainty)) && isFALSE(is.null(rand))) {
    if (isFALSE(silent)) {
      util_output_comment(
        msg = paste(
          "{.strong Age uncertainty:} each run uses one age sequence drawn",
          "from {.arg age_uncertainty}."
        )
      )
    }

    if (isTRUE(is_low_rand)) {
      if (isFALSE(silent)) {
        util_output_warning(
          msg = base::c(
            "{.arg age_uncertainty} is used with only {.val {n_runs}} run{?s}.",
            "i" = "Increase {.arg rand} to at least 100."
          )
        )
      }
    }
  }

  if (isFALSE(silent)) {
    switch(
      working_units,
      "levels" = {
        util_output_comment(
          msg = "{.strong Working Units:} individual levels."
        )
      },
      "bins" = {
        util_output_comment(
          msg = paste(
            "{.strong Working Units:} selective binning with",
            "{.val {bin_size}}-year bins."
          )
        )
      },
      "MW" = {
        util_output_comment(
          msg = paste(
            "{.strong Working Units:} moving-window binning with",
            "{.val {bin_size}}-year bins and {.val {number_of_shifts}}",
            "shift{?s} of the window."
          )
        )
      }
    )
  }

  if (working_units != "levels") {
    if (bin_selection == "random") {
      if (isFALSE(silent)) {
        util_output_comment(
          msg = "{.strong Bin selection:} one sample at random in each bin."
        )
      }

      if (isTRUE(is_low_rand)) {
        if (isFALSE(silent)) {
          util_output_warning(
            msg = base::c(
              paste(
                "{.arg bin_selection} is {.val random} with only",
                "{.val {n_runs}} run{?s}."
              ),
              "i" = "Increase {.arg rand} to at least 100."
            )
          )
        }
      }
    } else {
      if (isFALSE(silent)) {
        util_output_comment(
          msg = "{.strong Bin selection:} the first sample in each bin."
        )
      }
    }
  }

  if (isFALSE(silent)) {
    util_output_comment(
      msg = paste(
        "{.strong Time standardisation:} RoC is reported as dissimilarity",
        "per {.val {time_standardisation}} years."
      )
    )
  }

  if (working_units != "levels" && time_standardisation != bin_size) {
    if (isFALSE(silent)) {
      util_output_comment(
        msg = paste(
          "{.arg time_standardisation} differs from {.arg bin_size}, so RoC",
          "is reported per a different time span than the bin size;",
          "keeping the two equal is recommended."
        )
      )
    }
  }

  if (isTRUE(standardise)) {
    if (isFALSE(silent)) {
      util_output_comment(
        msg = paste(
          "{.strong Standardisation:} each Working Unit is rarefied to",
          "{.val {n_individuals}} individuals, or to the smallest count in the",
          "data if that is lower."
        )
      )
    }

    if (isTRUE(is_low_rand)) {
      if (isFALSE(silent)) {
        util_output_warning(
          msg = base::c(
            paste(
              "{.code standardise = TRUE} is used with only",
              "{.val {n_runs}} run{?s}."
            ),
            "i" = "Increase {.arg rand} to at least 100."
          )
        )
      }
    }
  }

  #----------------------------------------------------------#
  # 1. Data extraction -----
  #----------------------------------------------------------#

  # extract data into working format
  # already include data check
  data_extract <-
    extract_data(
      data_community_extract = data_source_community,
      data_age_extract = data_source_age,
      age_uncertainty = age_uncertainty,
      verbose = verbose,
      silent = silent
    )

  if (ncol(data_extract$community) == 1 && isTRUE(tranform_to_proportions)) {
    if (isFALSE(silent)) {
      util_output_warning(
        msg = base::c(
          paste(
            "The community data contain only one taxon, so proportions",
            "would give RoC values of zero."
          ),
          "i" = "{.arg tranform_to_proportions} was set to {.code FALSE}."
        ),
        type = "danger"
      )
    }

    tranform_to_proportions <- FALSE
  }

  #----------------------------------------------------------#
  # 2. Data smoothing -----
  #----------------------------------------------------------#

  if (smooth_method != "none") {
    # smooth data by selected smoothing type
    data_smooth <-
      smooth_community_data(
        data_source_smooth = data_extract,
        smooth_method = smooth_method,
        smooth_n_points = smooth_n_points,
        smooth_n_max = smooth_n_max,
        smooth_age_range = smooth_age_range,
        round_results = standardise,
        verbose = verbose,
        silent = silent
      )
  } else {
    data_smooth <- data_extract
  }

  # reduce data dimentions
  data_work <-
    reduce_data(
      data_source_reduce = data_smooth
    )

  if (isFALSE(silent) && isTRUE(verbose)) {
    check_data(data_work, silent = silent)
  }

  #----------------------------------------------------------#
  # 3. Crete datasets to use -----
  #----------------------------------------------------------#

  if (
    is.null(age_uncertainty) &&
      isFALSE(standardise) &&
      isFALSE(is.null(rand)) &&
      (working_units == "levels" || bin_selection == "first")
  ) {
    if (isFALSE(silent) && isTRUE(verbose)) {
      util_output_comment(
        msg = paste(
          "Randomisation is not needed with these settings;",
          "{.arg rand} was set to {.code NULL}."
        )
      )
    }

    rand <- NULL
  }

  data_prepared <-
    prepare_data(
      data_source_prep = data_work,
      working_units = working_units,
      bin_size = bin_size,
      number_of_shifts = number_of_shifts,
      rand = rand
    )

  data_to_run <-
    util_flatten_list_by_one(data_prepared)

  # Runs draw random numbers only for random bin selection and for
  #    rarefaction. Then give each run its own random-number stream,
  #    seeded from the generator of the call after the age sequences were
  #    drawn, so that a seed gives the same results on any number of
  #    cores. Runs set their stream in the main session when computed
  #    there, so the generator is restored on exit, also when a run
  #    errors. This restore runs before the restore of the session's
  #    generator registered for 'seed' (after = FALSE), so that the
  #    session's generator is the one left in place. Other calls leave the
  #    generator untouched.
  is_random_run <-
    isTRUE(standardise) ||
      (working_units != "levels" && bin_selection == "random")

  if (
    isTRUE(is_random_run)
  ) {
    seed_streams <-
      sample.int(n = .Machine$integer.max, size = 1)

    vec_seed_user <-
      base::get(".Random.seed", envir = base::globalenv())

    on.exit(
      base::assign(
        x = ".Random.seed",
        value = vec_seed_user,
        envir = base::globalenv()
      ),
      add = TRUE,
      after = FALSE
    )

    list_rng_streams <-
      util_make_rng_streams(
        n_streams = length(data_to_run),
        seed = seed_streams
      )

    data_to_run <-
      purrr::map2(
        .x = data_to_run,
        .y = list_rng_streams,
        .f = ~ c(.x, list(rng_stream = .y))
      )
  }

  #----------------------------------------------------------#
  # 4. Estimation -----
  #----------------------------------------------------------#

  if (isFALSE(silent) && isTRUE(verbose)) {
    util_output_heading(
      msg = "Estimation",
      size = "h2"
    )

    n_estimations <-
      length(data_to_run)

    util_output_comment(
      msg = paste(
        "{.strong Number of estimations (runs times window shifts):}",
        "{.val {n_estimations}}."
      )
    )

    # Printed once here, before the progress bar: inside the runs, these
    #    lines would repeat in every run and mix with the progress bar
    if (
      isTRUE(tranform_to_proportions)
    ) {
      util_output_comment(
        msg = "Converting the community data to proportions."
      )
    }

    dissimilarity_text <-
      switch(
        dissimilarity_coefficient,
        "euc" = "Euclidean distance",
        "euc.sd" = "standardised Euclidean distance",
        "chord" = "chord distance",
        "chisq" = "chi-squared coefficient",
        "gower" = "Gower's distance",
        "bray" = "Bray-Curtis dissimilarity"
      )

    util_output_comment(
      msg = "{.strong Dissimilarity coefficient:} {dissimilarity_text}."
    )
  }

  # select the preferred number of cores for parallel computation
  n_cores <-
    util_select_n_cores(use_parallel)

  if (
    isFALSE(is.null(n_cores))
  ) {
    cl <-
      parallel::makeCluster(n_cores)

    # Stop the cluster also when an iteration errors
    on.exit(
      parallel::stopCluster(cl),
      add = TRUE
    )

    parallel::clusterEvalQ(
      cl = cl,
      expr = library("RRatepol")
    )
  } else {
    cl <- NULL
  }

  # Without silent, the progress bar follows the pbapply setting of the
  #    session (a timer when interactive, none otherwise, or the user's
  #    choice). Restore the setting also when an iteration errors
  if (
    isTRUE(silent)
  ) {
    pbapply_setting <-
      pbapply::pboptions(type = "none")

    on.exit(
      pbapply::pboptions(pbapply_setting),
      add = TRUE
    )
  }

  # run the estimation with progress bar
  result_list <-
    pbapply::pblapply(
      X = data_to_run,
      FUN = run_iteration,
      cl = cl,
      bin_selection = bin_selection,
      standardise = standardise,
      n_individuals = n_individuals,
      tranform_to_proportions = tranform_to_proportions,
      dissimilarity_coefficient = dissimilarity_coefficient,
      time_standardisation = time_standardisation
    )

  gc(verbose = FALSE)

  #----------------------------------------------------------#
  # 5. Results Summary -----
  #----------------------------------------------------------#

  # create new dataframe with summary of randomisation results
  results_full <-
    purrr::map_dfr(
      .x = result_list,
      .f = as.data.frame,
      .id = "it"
    ) %>%
    dplyr::group_by(.data$label) %>%
    dplyr::summarise(
      .groups = "drop",
      Age = stats::median(.data$res_age, na.rm = TRUE),
      ROC = stats::median(.data$roc, na.rm = TRUE),
      ROC_up = stats::quantile(.data$roc, 0.975, na.rm = TRUE),
      ROC_dw = stats::quantile(.data$roc, 0.025, na.rm = TRUE),
      n_runs = base::sum(!base::is.na(.data$roc)),
      ROC_mc_error = util_estimate_quantile_se(
        vec_values = .data$roc,
        prob = 0.5
      ),
      ROC_up_mc_error = util_estimate_quantile_se(
        vec_values = .data$roc,
        prob = 0.975
      ),
      ROC_dw_mc_error = util_estimate_quantile_se(
        vec_values = .data$roc,
        prob = 0.025
      )
    ) %>%
    dplyr::select(
      Working_Unit = "label",
      "Age",
      "ROC",
      "ROC_up",
      "ROC_dw",
      "n_runs",
      "ROC_mc_error",
      "ROC_up_mc_error",
      "ROC_dw_mc_error"
    )

  # reduce results by the focus age time
  if (methods::is(interest_threshold, "numeric")) {
    results_full <-
      results_full %>%
      dplyr::filter(
        .data$Age <= interest_threshold
      )
  }

  # final tibble (sort samples by age)
  results_full_fin <-
    results_full %>%
    dplyr::arrange(.data$Age)

  # Below 100 runs, the error estimate is unreliable and the warnings
  #    before the estimation already recommend more runs. The unrounded
  #    90th percentile of the runs needed is compared with rand, so that,
  #    for example, rand = 150 warns when 190 runs are needed but not when
  #    120 are, although both round up to a recommendation of 200.
  if (
    isFALSE(silent) && isFALSE(is.null(rand)) && rand >= 100
  ) {
    list_rand <-
      util_recommend_rand(
        data_source = results_full_fin,
        tolerance = 0.10
      )

    runs_needed_p90 <-
      purrr::chuck(list_rand, "runs_needed_p90")

    if (
      isFALSE(is.na(runs_needed_p90)) && runs_needed_p90 > rand
    ) {
      # Written out in full: cli would show 1e+12 for a large number
      rand_recommended_text <-
        base::format(
          x = purrr::chuck(list_rand, "rand_recommended"),
          scientific = FALSE
        )

      util_output_warning(
        msg = base::c(
          paste(
            "The Monte Carlo error of the RoC estimates exceeds 10 % of the",
            "95 % interval width in at least 10 % of the assessed Working",
            "Units."
          ),
          "i" = paste(
            "About {.strong {rand_recommended_text}} randomisation runs",
            "({.arg rand}) are recommended; see {.fn check_rand}."
          )
        )
      )
    }
  }

  # time duration output
  end_time <- Sys.time()
  time_duration <- end_time - start_time

  if (isFALSE(silent)) {
    end_time_text <-
      base::format(
        x = end_time,
        format = "%Y-%m-%d %H:%M:%S"
      )

    time_duration_text <-
      paste(
        round(
          x = time_duration,
          digits = 2
        ),
        units(x = time_duration)
      )

    util_output_comment(
      msg = paste(
        "RRatepol finished {end_time_text}",
        "{.timestamp {time_duration_text}}"
      ),
      type = "success"
    )
  }

  return(results_full_fin)
}
# end of code
