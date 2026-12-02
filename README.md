

# RRatepol package <img src="man/figures/RRatepol_logo.png" align="right" width="200" alt="RRatepol package logo" />

<!-- badges: start -->

[![CRAN status](https://www.r-pkg.org/badges/version/RRatepol.png)](https://CRAN.R-project.org/package=RRatepol) [![R-CMD-check](https://github.com/HOPE-UIB-BIO/R-Ratepol-package/workflows/R-CMD-check/badge.svg)](https://github.com/HOPE-UIB-BIO/R-Ratepol-package/actions) [![Codecov-test-coverage](https://codecov.io/gh//HOPE-UIB-BIO/R-Ratepol-package/branch/main/graph/badge.svg)](https://app.codecov.io/gh//HOPE-UIB-BIO/R-Ratepol-package?branch=main)

<!-- badges: end -->

What is new in the package? See [NEWS](https://hope-uib-bio.github.io/R-Ratepol-package/news/index.html)

### Package logo

The original sketch for logo was done by [Vanesa Surtkova](https://www.instagram.com/vavatattoo/). Check her out!

## Description

RRatepol is an R package for estimating rate of change (RoC) from community data in time series.

RRatepol is written as an R package and includes a range of possible settings including a novel method to evaluate RoC in a single stratigraphical sequence using assemblage data and age uncertainties for each level. There are multiple built-in dissimilarity coefficients (dissimilarity_coefficient) for different types of assemblage data, and various levels of data smoothing that can be applied depending on the type and variance of the data. In addition, RRatepol can use randomisation, accompanied by use of age uncertainties of each level and taxon standardisation to detect RoC patterns in datasets with high data noise or variability (i.e. numerous rapid changes in composition or sedimentation rates).

## Installing package

``` r
devtools::install_github("HOPE-UIB-BIO/R-Ratepol-package")
```

## Cite as

``` r
citation(package = "RRatepol")
```

Ondřej Mottl, John-Arvid Grytnes, Alistair W.R. Seddon, Manuel J. Steinbauer, Kuber P. Bhatta, Vivian A. Felde, Suzette G.A. Flantua, H. John B. Birks. Rate-of-change analysis in palaeoecology revisited: a new approach Review of Palaeobotany and Palynology 293, doi: [![DOI badge](https://img.shields.io/badge/doi-10.1016/j.revpalbo.2021.104483-yellow.svg)](https://doi.org/10.1016/j.revpalbo.2021.104483)

## Package website

More detailed information can be found on [RRatepol package website](https://hope-uib-bio.github.io/R-Ratepol-package/)

This include description of the individual steps for RoC estimation [Package Description](https://hope-uib-bio.github.io/R-Ratepol-package/articles/package-description.html)

## FOSSILPOL

If you are interested in estimating rate of change for several records, please see [**FOSSILPOL**](https://hope-uib-bio.github.io/FOSSILPOL-website/), an R-based modular workflow to process multiple fossil pollen records to create a comprehensive, standardized dataset compilation, ready for multi-record and multi-proxy analyses at various spatial and temporal scales.

## Examples

### Workflow

Example of workflow showing full strength of RRatepol package, with as step by step guidance starting from downloading dataset from Neotoma, building age-depth models, to estimating rate-of-change using age uncertainty. [Example of full workflow](https://hope-uib-bio.github.io/R-Ratepol-package/articles/workflow-example.html)

### APD R-Ratepol workshop

For additional examples of RRatepol setting, see [Materials for R-Ratepol workshop with an African focus (APD data users)](https://ondrejmottl.github.io/APD_R-Ratepol_workshop/)

### OCCR R-Ratepol workshop

For examples using other data types than fosssil pollen, see [Oeschger Centre for Climate Change Research Workshop](https://ondrejmottl.github.io/OCCR_R-Ratepol_workshop/) for workflows using geochemistry and XRF data.

### Build-in example

Pollen data from four European sequences the *Neotoma database* (Goring et al., 2015) were obtained. Taxa were standardised to the taxonomically highest pollen morphotype (Level = MHVar2) using the pollen harmonisation table in Giesecke et al. (2019).

Age-depth models were developed using the pre-selected radiometric control points provided in Giesecke et al. (2014) and calibrated the radiocarbon dates using the IntCal13 Northern Hemisphere calibration curve (Reimer et al., 2013). For each sequence, an age-depth model was constructed using the *Bchron R package* (Haslett & Parnell, 2008) to generate 1000 possible age predictions (i.e. age uncertainties) for all levels. We calculated the median of all the uncertainties for each level to give the most probable age (default age) in calibrated years before present (cal yr BP, where 0 = 1950 CE).

In each sequence, we excluded all levels that contained less than 150 pollen grain counts of the terrestrial taxa, and all levels beyond a 3000-years extrapolation of the oldest chronological control point. In addition, we excluded all levels with an age older than 8500 cal yr BP to focus on the period of most substantial human impact.

``` r
library(RRatepol)
library(tidyverse)
```

``` r
example_data <-
  RRatepol::example_data

dplyr::glimpse(example_data)
#> Rows: 4
#> Columns: 7
#> $ dataset_id        <chr> "4012", "40951", "45314", "17334"
#> $ collection_handle <chr> "DALLICAN", "STEERMOS", "KILOALA", "GL"
#> $ lat               <dbl> 60.38736, 47.80567, 67.96611, 53.00735
#> $ long              <dbl> -1.096480, 8.200150, 20.460278, -6.348035
#> $ pollen_data       <list> [<tbl_df[63 x 51]>], [<tbl_df[273 x 104]>], [<tbl_df…
#> $ sample_age        <named list> [<data.frame[63 x 3]>], [<data.frame[273 x 3]>], [<d…
#> $ age_uncertainty   <named list> <<matrix[1000 x 63]>>, <<matrix[1000 x 273]>>, <<mat…
```

``` r
example_data %>%
  ggplot2::ggplot(
    ggplot2::aes(
      x = long,
      y = lat
    )
  ) +
  ggplot2::borders(
    fill = "#D7D6D7",
    colour = NA
  ) +
  ggplot2::geom_point(
    shape = 0,
    size = 2,
    colour = "#030202"
  ) +
  ggplot2::geom_point(
    shape = 20,
    size = 2,
    colour = "#CC203F"
  ) +
  ggplot2::coord_quickmap(
    xlim = c(-10, 25),
    ylim = c(47, 70)
  ) +
  ggplot2::labs(
    x = "Longitude",
    y = "Latitude"
  ) +
  ggplot2::theme_classic()
#> Warning: `borders()` was deprecated in ggplot2 4.0.0.
#> ℹ Please use `annotation_borders()` instead.
```

<img src="man/figures/README-plot_data-1.png" alt="Map showing the four European example sequences included in RRatepol::example_data." />

#### Example 1

Estimate RoC values for *Dallican Water* site using *Age-weighed smoothing* of the data and *Chord dissimilarity* coefficient. Pollen data will not standardised to a certain pollen count and age uncertainties from *Bchron* will not be used.

``` r
sequence_01 <-
  RRatepol::estimate_roc(
    data_source_community = example_data$pollen_data[[1]],
    data_source_age = example_data$sample_age[[1]],
    smooth_method = "shep",
    dissimilarity_coefficient = "chisq",
    working_units = "levels"
  )
#> 
#> ── RRatepol started 2026-12-02 15:18:09 ────────────────────────────────────────
#> ℹ Working Units: individual levels.
#> ℹ Time standardisation: RoC is reported as dissimilarity per 500 years.
#> ✔ RRatepol finished 2026-12-02 15:18:10 [0.66 secs]
```

``` r
RRatepol::plot_roc(
  data_source = sequence_01
)
```

<img src="man/figures/README-plot_1-1.png" alt="Rate of change score through time for the first example sequence using age-weighted smoothing and chi-squared dissimilarity." />

#### Example 2

Now try to standardise pollen data in each sample to a maximum of 150 pollen grains and use age uncertainties from *age-depth model*. Process will be repeated 1000 times on multiple cores using parallel computation (see [Parallel computation and HPC](https://hope-uib-bio.github.io/R-Ratepol-package/articles/parallel-computation.html) for when and how to use `use_parallel`). This will produce error *wrapper* showing 95th percent quantile.

``` r
sequence_02 <-
  RRatepol::estimate_roc(
    data_source_community = example_data$pollen_data[[1]],
    data_source_age = example_data$sample_age[[1]],
    age_uncertainty = example_data$age_uncertainty[[1]],
    smooth_method = "shep",
    dissimilarity_coefficient = "chisq",
    working_units = "levels",
    standardise = TRUE,
    n_individuals = 150,
    rand = 1000,
    use_parallel = TRUE,
    seed = 900723
  )
#> 
#> ── RRatepol started 2026-12-02 15:18:10 ────────────────────────────────────────
#> ℹ Age uncertainty: each run uses one age sequence drawn from `age_uncertainty`.
#> ℹ Working Units: individual levels.
#> ℹ Time standardisation: RoC is reported as dissimilarity per 500 years.
#> ℹ Standardisation: each Working Unit is rarefied to 150 individuals, or to the
#> smallest count in the data if that is lower.
#> ✔ RRatepol finished 2026-12-02 15:18:19 [8.91 secs]
```

``` r
RRatepol::plot_roc(
  data_source = sequence_02
)
```

<img src="man/figures/README-plot_2-1.png" alt="Rate of change score through time for the first example sequence with standardisation and age uncertainty, including uncertainty envelopes." />

#### Example 3

Use *Binning with the mowing window* approach with `bin_size` = 500 and `number_of_shifts` = 5.

``` r
sequence_03 <-
  RRatepol::estimate_roc(
    data_source_community = example_data$pollen_data[[1]],
    data_source_age = example_data$sample_age[[1]],
    age_uncertainty = example_data$age_uncertainty[[1]],
    smooth_method = "shep",
    dissimilarity_coefficient = "chisq",
    working_units = "MW",
    bin_size = 500,
    number_of_shifts = 5,
    standardise = TRUE,
    n_individuals = 150,
    rand = 1000,
    use_parallel = TRUE,
    seed = 900723
  )
#> 
#> ── RRatepol started 2026-12-02 15:18:19 ────────────────────────────────────────
#> ℹ Age uncertainty: each run uses one age sequence drawn from `age_uncertainty`.
#> ℹ Working Units: moving-window binning with 500-year bins and 5 shifts of the
#> window.
#> ℹ Bin selection: one sample at random in each bin.
#> ℹ Time standardisation: RoC is reported as dissimilarity per 500 years.
#> ℹ Standardisation: each Working Unit is rarefied to 150 individuals, or to the
#> smallest count in the data if that is lower.
#> ✔ RRatepol finished 2026-12-02 15:18:40 [20.54 secs]
```

``` r
RRatepol::plot_roc(
  data_source = sequence_03
)
```

<img src="man/figures/README-plot_3-1.png" alt="Rate of change score through time for the first example sequence using binning with a moving window." />

#### Example 4

Detect the *peak points* using *trend_non_linear* method.

``` r
sequence_03_with_peaks <-
  RRatepol::detect_peak_points(
    data_source = sequence_03,
    sel_method = "trend_non_linear"
  )

RRatepol::plot_roc(
  data_source = sequence_03_with_peaks,
  peaks = TRUE,
  trend = "trend_non_linear"
)
```

<img src="man/figures/README-plot_4-1.png" alt="Rate of change score through time with detected peak points and a non-linear trend fitted to the first example sequence." />
