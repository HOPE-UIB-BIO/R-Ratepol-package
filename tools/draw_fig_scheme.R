#----------------------------------------------------------#
#
#
#                        RRatepol
#
#             Draw the workflow scheme figure
#                 man/figures/FIG_Scheme.png
#
#                      Ondrej Mottl
#                          2026
#
#----------------------------------------------------------#

# The scheme of the RRatepol workflow is shown in the article
#    "package-description".
#
# Run from the package root in a fresh R session:
#    Rscript tools/draw_fig_scheme.R
#
# The panels are drawn from the first record of `example_data` with the
#    internal functions that estimate_roc() calls, so that the panels of
#    the single run (age sequence, selected levels, standardisation, RoC)
#    show one real run. Colours come from the package palette
#    (util_select_colour()). The three shifts of the moving window are told
#    apart by colour (red, blue, ink), point shape, and row number.
#
# The fonts of the website (IBM Plex Sans and JetBrains Mono) are used
#    when systemfonts can provide them; otherwise the default sans font.
#
# Needs devtools, ragg, and systemfonts (listed in Config/Needs/website).

#----------------------------------------------------------#
# 0. Setup -----
#----------------------------------------------------------#

devtools::load_all(
  path = ".",
  quiet = TRUE
)

path_figure <- "man/figures/FIG_Scheme.png"

#----------------------------------------------------------#
# Settings -----
#----------------------------------------------------------#

bin_size <- 500

n_shifts <- 3

n_individuals <- 150

n_runs_shown <- 8

age_max <- 4000

sel_seed <- 900723

vec_colours <-
  util_select_colour()

vec_shift_colours <-
  c(
    "1" = purrr::chuck(vec_colours, "red"),
    "2" = purrr::chuck(vec_colours, "blue"),
    "3" = purrr::chuck(vec_colours, "ink")
  )

vec_shift_shapes <-
  c("1" = 16, "2" = 17, "3" = 15)

#----------------------------------------------------------#
# Fonts -----
#----------------------------------------------------------#

sel_font_text <-
  tryCatch(
    expr = {
      systemfonts::require_font("IBM Plex Sans")
      "IBM Plex Sans"
    },
    error = function(e) "sans"
  )

sel_font_heading <-
  tryCatch(
    expr = {
      systemfonts::require_font("JetBrains Mono")
      "JetBrains Mono"
    },
    error = function(e) "sans"
  )

size_caption <- 17

size_axis <- 14

# Common look of the small panels: no grid, only the age axis
theme_panel <-
  util_build_theme() +
  ggplot2::theme(
    text = ggplot2::element_text(family = sel_font_text),
    axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    axis.line.y = ggplot2::element_blank(),
    axis.line.x = ggplot2::element_line(linewidth = 0.6),
    axis.title.x = ggplot2::element_text(size = size_axis),
    plot.background = ggplot2::element_blank(),
    panel.background = ggplot2::element_blank(),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_blank(),
    panel.spacing = grid::unit(
      x = 1,
      units = "mm"
    ),
    legend.position = "none",
    plot.margin = ggplot2::margin(
      t = 4,
      r = 8,
      b = 2,
      l = 8
    )
  )

theme_panel_y <-
  theme_panel +
  ggplot2::theme(
    axis.title.y = ggplot2::element_text(
      size = size_axis,
      angle = 90
    ),
    axis.line.y = ggplot2::element_line(
      colour = purrr::chuck(vec_colours, "ink"),
      linewidth = 0.6
    )
  )

label_age <- "Age (cal yr BP)"

#----------------------------------------------------------#
# Data through the internal steps of estimate_roc() -----
#----------------------------------------------------------#

data_community <-
  purrr::chuck(RRatepol::example_data, "pollen_data", 1)

data_age <-
  purrr::chuck(RRatepol::example_data, "sample_age", 1)

mat_age_uncertainty <-
  purrr::chuck(RRatepol::example_data, "age_uncertainty", 1)

list_extracted <-
  extract_data(
    data_community_extract = data_community,
    data_age_extract = data_age,
    age_uncertainty = mat_age_uncertainty,
    silent = TRUE
  )

list_smoothed <-
  smooth_community_data(
    data_source_smooth = list_extracted,
    smooth_method = "shep",
    round_results = TRUE,
    silent = TRUE
  )

list_work <-
  reduce_data(data_source_reduce = list_smoothed)

base::set.seed(sel_seed)

# Runs of the randomisation, each a list of the shifts, each with the data
#    (ages of one draw from the age uncertainty) and the bins of the shift
list_runs <-
  prepare_data(
    data_source_prep = list_work,
    working_units = "MW",
    bin_size = bin_size,
    number_of_shifts = n_shifts,
    rand = n_runs_shown
  )

# One run, step by step as in run_iteration(); returns the selected
#    levels, the counts before and after standardisation, and the RoC
list_single_steps <-
  purrr::imap(
    .x = purrr::chuck(list_runs, 1),
    .f = ~ {
      sel_shift <- .y

      data_levels <-
        purrr::chuck(.x, "data")

      data_bins <-
        purrr::chuck(.x, "bins")

      base::set.seed(sel_seed + as.numeric(sel_shift))

      data_subset <-
        subset_samples(
          data_source_subset = data_levels,
          data_source_bins = data_bins,
          bin_selection = "random"
        ) %>%
        reduce_data_simple()

      vec_sums <-
        rowSums(
          x = subset_community(data_subset),
          na.rm = TRUE
        )

      n_common <-
        min(c(vec_sums, n_individuals))

      # Working Units with fewer grains than the common number are left out,
      #    as in run_iteration()
      data_subset_common <-
        reduce_data_simple(data_subset[vec_sums >= n_common, ])

      data_standardised <-
        standardise_community_data(
          data_source_standard = data_subset_common,
          n_individuals = n_common
        ) %>%
        reduce_data_simple()

      data_proportions <-
        transform_into_proportions(
          data_source_trans = data_standardised,
          sel_method = "proportions"
        )

      vec_dc <-
        estimate_dissimilarity_coefficient(
          data_source_dc = data_proportions,
          dissimilarity_coefficient = "chisq"
        )

      data_roc <-
        data_proportions[seq_along(vec_dc), ] %>%
        dplyr::mutate(
          roc = vec_dc / (.data$age_diff / bin_size)
        ) %>%
        dplyr::select("label", "res_age", "roc") %>%
        dplyr::mutate(shift = sel_shift)

      list(
        levels = data_levels,
        bins = data_bins,
        subset = data_subset_common,
        standardised = data_standardised,
        n_common = n_common,
        roc = data_roc
      )
    }
  )

#----------------------------------------------------------#
# 1. Smoothing of the assemblage data -----
#----------------------------------------------------------#

sel_taxon <-
  list_extracted %>%
  purrr::chuck("community") %>%
  colSums() %>%
  which.max() %>%
  names()

data_smoothing <-
  tibble::tibble(
    age = dplyr::pull(purrr::chuck(list_extracted, "age"), "age"),
    raw = dplyr::pull(purrr::chuck(list_extracted, "community"), sel_taxon),
    smoothed = dplyr::pull(purrr::chuck(list_smoothed, "community"), sel_taxon)
  ) %>%
  dplyr::filter(.data$age <= age_max)

value_range <-
  diff(range(dplyr::pull(data_smoothing, "raw")))

value_offset <- value_range * 1.4

# Arrow from the raw to the smoothed curve in the middle of the panel
index_arrow <-
  which.min(abs(dplyr::pull(data_smoothing, "age") - age_max * 0.5))

data_arrow <-
  tibble::tibble(
    age = dplyr::pull(data_smoothing, "age")[index_arrow],
    y_start = dplyr::pull(data_smoothing, "raw")[index_arrow] -
      value_range * 0.15,
    y_end = dplyr::pull(data_smoothing, "smoothed")[index_arrow] -
      value_offset + value_range * 0.2
  )

plot_smoothing <-
  ggplot2::ggplot(
    data = data_smoothing,
    mapping = ggplot2::aes(x = .data$age)
  ) +
  ggplot2::geom_line(
    mapping = ggplot2::aes(y = .data$raw),
    colour = purrr::chuck(vec_colours, "grey"),
    linewidth = 0.7
  ) +
  ggplot2::geom_line(
    mapping = ggplot2::aes(y = .data$smoothed - value_offset),
    colour = purrr::chuck(vec_colours, "ink"),
    linewidth = 1.1
  ) +
  ggplot2::geom_segment(
    data = data_arrow,
    mapping = ggplot2::aes(
      x = .data$age,
      xend = .data$age,
      y = .data$y_start,
      yend = .data$y_end
    ),
    colour = purrr::chuck(vec_colours, "grey_dark"),
    linewidth = 0.8,
    arrow = grid::arrow(
      length = grid::unit(
        x = 3,
        units = "mm"
      ),
      type = "closed"
    )
  ) +
  ggplot2::labs(x = label_age) +
  theme_panel

#----------------------------------------------------------#
# 2. Creation of time bins -----
#----------------------------------------------------------#

data_bins_all <-
  purrr::map(
    .x = list_single_steps,
    .f = ~ purrr::chuck(.x, "bins")
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::mutate(shift = as.character(.data$shift)) %>%
  dplyr::filter(.data$start <= age_max) %>%
  dplyr::mutate(end = pmin(.data$end, age_max))

plot_bins <-
  ggplot2::ggplot(
    data = data_bins_all,
    mapping = ggplot2::aes(
      y = as.numeric(.data$shift),
      colour = .data$shift
    )
  ) +
  ggplot2::geom_segment(
    mapping = ggplot2::aes(x = .data$start, xend = .data$end),
    linewidth = 0.6,
    linetype = 2
  ) +
  ggplot2::geom_segment(
    mapping = ggplot2::aes(
      x = .data$start,
      xend = .data$start,
      y = as.numeric(.data$shift) - 0.28,
      yend = as.numeric(.data$shift) + 0.28
    ),
    linewidth = 0.9
  ) +
  ggplot2::annotate(
    geom = "text",
    x = -350,
    y = seq_len(n_shifts),
    label = seq_len(n_shifts),
    family = sel_font_heading,
    fontface = "bold",
    size = 4.5,
    colour = vec_shift_colours
  ) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::scale_y_reverse(limits = c(3.6, 0.4)) +
  ggplot2::coord_cartesian(xlim = c(-400, age_max)) +
  ggplot2::labs(x = label_age) +
  theme_panel

#----------------------------------------------------------#
# 3. Selection of one time series from age uncertainties -----
#----------------------------------------------------------#

base::set.seed(sel_seed)

vec_draws <-
  sample(nrow(mat_age_uncertainty), 40)

data_draws <-
  purrr::map(
    .x = vec_draws,
    .f = ~ tibble::tibble(
      draw = .x,
      depth = dplyr::pull(data_age, "depth"),
      age = mat_age_uncertainty[.x, ]
    )
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::filter(.data$age <= age_max)

data_draw_used <-
  tibble::tibble(
    depth = dplyr::pull(data_age, "depth"),
    age = list_single_steps %>%
      purrr::chuck(1, "levels") %>%
      dplyr::pull("age")
  ) %>%
  dplyr::filter(.data$age <= age_max)

plot_age_draws <-
  ggplot2::ggplot(
    mapping = ggplot2::aes(x = .data$age, y = .data$depth)
  ) +
  ggplot2::geom_point(
    data = data_draws,
    colour = purrr::chuck(vec_colours, "grey_mid"),
    size = 1,
    alpha = 0.6
  ) +
  ggplot2::geom_line(
    data = data_draw_used,
    colour = purrr::chuck(vec_colours, "ink"),
    linewidth = 0.9,
    orientation = "y"
  ) +
  ggplot2::geom_point(
    data = data_draw_used,
    colour = purrr::chuck(vec_colours, "ink"),
    size = 1.4
  ) +
  ggplot2::scale_y_reverse() +
  ggplot2::labs(x = label_age) +
  theme_panel

#----------------------------------------------------------#
# 4. Subsetting levels in each bin -----
#----------------------------------------------------------#

# The selected level of each bin is the level whose counts equal the row
#    that subset_samples() returned for that bin
data_selected <-
  purrr::imap(
    .x = list_single_steps,
    .f = ~ {
      sel_steps <- .x

      sel_shift <- .y

      data_levels <-
        purrr::chuck(sel_steps, "levels")

      data_subset <-
        purrr::chuck(sel_steps, "subset")

      vec_taxa <-
        names(subset_community(data_subset))

      purrr::map(
        .x = seq_len(nrow(data_subset)),
        .f = ~ {
          data_row <- data_subset[.x, ]

          data_bin <-
            dplyr::filter(
              purrr::chuck(sel_steps, "bins"),
              .data$label == dplyr::pull(data_row, "label")
            )

          data_candidates <-
            data_levels %>%
            dplyr::filter(
              .data$age >= dplyr::pull(data_bin, "start"),
              .data$age < dplyr::pull(data_bin, "end")
            )

          vec_match <-
            purrr::map_lgl(
              .x = seq_len(nrow(data_candidates)),
              .f = ~ isTRUE(
                all.equal(
                  target = unlist(data_candidates[.x, vec_taxa]),
                  current = unlist(data_row[1, vec_taxa]),
                  check.attributes = FALSE
                )
              )
            )

          tibble::tibble(
            age = dplyr::pull(data_candidates, "age")[which(vec_match)[1]]
          )
        }
      ) %>%
        dplyr::bind_rows() %>%
        dplyr::mutate(shift = sel_shift)
    }
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::filter(
    !is.na(.data$age),
    .data$age <= age_max
  )

data_levels_by_shift <-
  tidyr::crossing(
    tibble::tibble(
      age = list_single_steps %>%
        purrr::chuck(1, "levels") %>%
        dplyr::pull("age")
    ),
    shift = as.character(seq_len(n_shifts))
  ) %>%
  dplyr::filter(.data$age <= age_max)

data_bins_shaded <-
  data_bins_all %>%
  dplyr::group_by(.data$shift) %>%
  dplyr::filter(dplyr::row_number() %% 2 == 1) %>%
  dplyr::ungroup()

plot_selection <-
  ggplot2::ggplot(
    mapping = ggplot2::aes(x = .data$age)
  ) +
  ggplot2::geom_rect(
    data = data_bins_shaded,
    mapping = ggplot2::aes(
      xmin = .data$start,
      xmax = .data$end,
      ymin = -Inf,
      ymax = Inf
    ),
    inherit.aes = FALSE,
    fill = purrr::chuck(vec_colours, "grey_lighter")
  ) +
  ggplot2::geom_segment(
    data = data_levels_by_shift,
    mapping = ggplot2::aes(xend = .data$age, y = 0, yend = 0.45),
    colour = purrr::chuck(vec_colours, "grey"),
    linewidth = 0.6
  ) +
  ggplot2::geom_segment(
    data = data_selected,
    mapping = ggplot2::aes(
      xend = .data$age,
      y = 0,
      yend = 1,
      colour = .data$shift
    ),
    linewidth = 1.1
  ) +
  ggplot2::facet_wrap(~ shift, ncol = 1) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::coord_cartesian(xlim = c(0, age_max), ylim = c(0, 1.05)) +
  ggplot2::labs(x = label_age) +
  theme_panel

#----------------------------------------------------------#
# 5. Standardisation of abundance in each Working Unit -----
#----------------------------------------------------------#

# Counts of the first shift before and after rarefaction to the common
#    number of grains; the five most abundant taxa and the rest
data_counts_long <-
  purrr::map(
    .x = c(before = "subset", after = "standardised"),
    .f = ~ list_single_steps %>%
      purrr::chuck(1, .x) %>%
      dplyr::select(-"label", -"age_diff") %>%
      tidyr::pivot_longer(
        cols = -"res_age",
        names_to = "taxon",
        values_to = "count"
      )
  ) %>%
  dplyr::bind_rows(.id = "step") %>%
  dplyr::filter(.data$res_age <= age_max)

vec_taxa_top <-
  data_counts_long %>%
  dplyr::filter(.data$step == "before") %>%
  dplyr::group_by(.data$taxon) %>%
  dplyr::summarise(count = sum(.data$count), .groups = "drop") %>%
  dplyr::slice_max(order_by = .data$count, n = 5) %>%
  dplyr::pull("taxon")

data_counts <-
  data_counts_long %>%
  dplyr::mutate(
    taxon = dplyr::if_else(
      .data$taxon %in% vec_taxa_top,
      .data$taxon,
      "other"
    ),
    taxon = factor(.data$taxon, levels = c("other", rev(vec_taxa_top))),
    step = factor(.data$step, levels = c("before", "after"))
  ) %>%
  dplyr::group_by(.data$step, .data$res_age, .data$taxon) %>%
  dplyr::summarise(count = sum(.data$count), .groups = "drop")

vec_taxa_colours <-
  c(
    other = purrr::chuck(vec_colours, "grey_lighter"),
    rlang::set_names(
      unname(
        util_select_colour(
          colour_name = c("ink", "grey_dark", "red", "pink", "grey_mid")
        )
      ),
      vec_taxa_top
    )
  )

plot_standardisation <-
  ggplot2::ggplot(
    data = data_counts,
    mapping = ggplot2::aes(
      x = .data$res_age,
      y = .data$count,
      fill = .data$taxon
    )
  ) +
  ggplot2::geom_col(width = bin_size * 0.8) +
  ggplot2::geom_hline(
    yintercept = purrr::chuck(list_single_steps, 1, "n_common"),
    colour = purrr::chuck(vec_colours, "red_dark"),
    linewidth = 0.6,
    linetype = 2
  ) +
  ggplot2::facet_wrap(~ step, nrow = 1) +
  ggplot2::scale_fill_manual(values = vec_taxa_colours) +
  ggplot2::labs(x = label_age, y = "pollen count") +
  theme_panel_y

#----------------------------------------------------------#
# 6. and 7. RoC of the single run, per shift and combined -----
#----------------------------------------------------------#

data_single_run <-
  purrr::map(
    .x = list_single_steps,
    .f = ~ purrr::chuck(.x, "roc")
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::filter(.data$res_age <= age_max)

plot_roc_shifts <-
  ggplot2::ggplot(
    data = data_single_run,
    mapping = ggplot2::aes(
      x = .data$res_age,
      y = .data$roc,
      colour = .data$shift,
      shape = .data$shift
    )
  ) +
  ggplot2::geom_line(linewidth = 0.4, alpha = 0.5) +
  ggplot2::geom_point(size = 2.2) +
  ggplot2::facet_wrap(~ shift, ncol = 1) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::scale_shape_manual(values = vec_shift_shapes) +
  ggplot2::coord_cartesian(xlim = c(0, age_max)) +
  ggplot2::labs(x = label_age) +
  theme_panel

plot_roc_single <-
  ggplot2::ggplot(
    data = dplyr::arrange(data_single_run, .data$res_age),
    mapping = ggplot2::aes(x = .data$res_age, y = .data$roc)
  ) +
  ggplot2::geom_line(
    colour = purrr::chuck(vec_colours, "grey_dark"),
    linewidth = 0.5,
    linetype = 2
  ) +
  ggplot2::geom_point(
    mapping = ggplot2::aes(colour = .data$shift, shape = .data$shift),
    size = 2.4
  ) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::scale_shape_manual(values = vec_shift_shapes) +
  ggplot2::coord_cartesian(xlim = c(0, age_max)) +
  ggplot2::labs(x = label_age, y = "RoC score") +
  theme_panel_y

#----------------------------------------------------------#
# 9. Summary of results from all calculations -----
#----------------------------------------------------------#

# Each shown run uses its own draw from the age uncertainty, its own
#    level selection, and its own rarefaction, as in estimate_roc()
data_runs <-
  purrr::imap(
    .x = list_runs,
    .f = ~ {
      sel_run <- .y

      base::set.seed(sel_seed + 100 * as.numeric(sel_run))

      purrr::map(
        .x = .x,
        .f = ~ run_iteration(
          data_source_run = .x,
          bin_selection = "random",
          standardise = TRUE,
          n_individuals = n_individuals,
          dissimilarity_coefficient = "chisq",
          time_standardisation = bin_size
        )
      ) %>%
        dplyr::bind_rows() %>%
        dplyr::mutate(run = sel_run)
    }
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(.data$run, .data$res_age) %>%
  dplyr::filter(.data$res_age <= age_max)

data_summary <-
  estimate_roc(
    data_source_community = data_community,
    data_source_age = data_age,
    age_uncertainty = mat_age_uncertainty,
    smooth_method = "shep",
    dissimilarity_coefficient = "chisq",
    working_units = "MW",
    bin_size = bin_size,
    number_of_shifts = n_shifts,
    standardise = TRUE,
    n_individuals = n_individuals,
    rand = 100,
    seed = sel_seed,
    silent = TRUE
  ) %>%
  detect_peak_points(
    sel_method = "trend_non_linear",
    sd_threshold = 2,
    silent = TRUE
  )

vec_trend <-
  make_trend(
    data_source = data_summary,
    sel_method = "non_linear",
    silent = TRUE
  )

# Peaks lie more than sd_threshold SD of the residuals above the trend,
#    as in detect_peak_points()
value_threshold <-
  2 * stats::sd(dplyr::pull(data_summary, "ROC") - vec_trend)

data_trend <-
  tibble::tibble(
    Age = dplyr::pull(data_summary, "Age"),
    trend = vec_trend,
    threshold = vec_trend + value_threshold
  ) %>%
  dplyr::filter(.data$Age <= age_max)

data_summary_plotted <-
  dplyr::filter(data_summary, .data$Age <= age_max)

plot_summary <-
  ggplot2::ggplot(
    mapping = ggplot2::aes(x = .data$Age, y = .data$ROC)
  ) +
  ggplot2::geom_ribbon(
    data = data_summary_plotted,
    mapping = ggplot2::aes(ymin = .data$ROC_dw, ymax = .data$ROC_up),
    fill = purrr::chuck(vec_colours, "grey_light")
  ) +
  ggplot2::geom_line(
    data = data_runs,
    mapping = ggplot2::aes(
      x = .data$res_age,
      y = .data$roc,
      group = .data$run
    ),
    colour = purrr::chuck(vec_colours, "red_soft"),
    linewidth = 0.5,
    linetype = 2
  ) +
  ggplot2::geom_line(
    data = data_summary_plotted,
    colour = purrr::chuck(vec_colours, "grey_dark"),
    linewidth = 1.1
  ) +
  ggplot2::coord_cartesian(xlim = c(0, age_max)) +
  ggplot2::labs(x = label_age, y = "RoC score") +
  theme_panel_y

#----------------------------------------------------------#
# 10. Detection of peak-points -----
#----------------------------------------------------------#

plot_peaks <-
  ggplot2::ggplot(
    data = data_summary_plotted,
    mapping = ggplot2::aes(x = .data$Age, y = .data$ROC)
  ) +
  ggplot2::geom_ribbon(
    mapping = ggplot2::aes(ymin = .data$ROC_dw, ymax = .data$ROC_up),
    fill = purrr::chuck(vec_colours, "grey_light")
  ) +
  ggplot2::geom_line(
    colour = purrr::chuck(vec_colours, "grey"),
    linewidth = 1.1
  ) +
  ggplot2::geom_line(
    data = data_trend,
    mapping = ggplot2::aes(y = .data$trend),
    colour = purrr::chuck(vec_colours, "blue"),
    linewidth = 1.1
  ) +
  ggplot2::geom_line(
    data = data_trend,
    mapping = ggplot2::aes(y = .data$threshold),
    colour = purrr::chuck(vec_colours, "blue"),
    linewidth = 0.7,
    linetype = 2
  ) +
  ggplot2::geom_point(
    data = dplyr::filter(data_summary_plotted, .data$Peak == TRUE),
    shape = 21,
    fill = purrr::chuck(vec_colours, "red"),
    colour = purrr::chuck(vec_colours, "paper"),
    stroke = 0.8,
    size = 4
  ) +
  ggplot2::coord_cartesian(xlim = c(0, age_max)) +
  ggplot2::labs(x = label_age) +
  theme_panel

#----------------------------------------------------------#
# Layout -----
#----------------------------------------------------------#

# Positions in inches on the canvas, measured from the bottom-left corner:
#    centre (x, y), width, and height of each panel, and its caption
data_layout <-
  tibble::tribble(
    ~ panel, ~ x, ~ y, ~ w, ~ h, ~ caption,
    "smoothing", 2.1, 13.0, 3.4, 1.9,
    "Smoothing of the assemblage\ndata (optional)",
    "bins", 5.9, 13.0, 3.4, 1.9, "Creation of time bins",
    "age_draws", 2.1, 10.05, 3.4, 1.7,
    "Selection of one time series\nfrom age uncertainties",
    "selection", 5.9, 10.05, 3.4, 1.7, "Subsetting levels\nin each bin",
    "standardisation", 2.1, 7.4, 3.4, 1.7,
    "Standardisation of abundance\nin each Working Unit",
    "roc_shifts", 5.9, 7.4, 3.4, 1.7,
    "Calculation of RoC between\nadjacent Working Units",
    "roc_single", 2.1, 4.75, 3.4, 1.7, "Summary of single run",
    "runs", 1.3, 1.95, 2.0, 1.9,
    "Repeat the calculation\nmultiple times",
    "summary", 3.9, 1.95, 2.4, 1.9,
    "Summary of results\nfrom all calculations",
    "peaks", 6.6, 1.95, 2.2, 1.9, "Detection of\npeak-points"
  )

list_plots <-
  list(
    smoothing = plot_smoothing,
    bins = plot_bins,
    age_draws = plot_age_draws,
    selection = plot_selection,
    standardisation = plot_standardisation,
    roc_shifts = plot_roc_shifts,
    roc_single = plot_roc_single,
    summary = plot_summary,
    peaks = plot_peaks
  )

# Arrows as paths of points in inches; straight or Z-shaped, each starting
#    at the edge of its source panel or caption and ending at the edge of
#    its target panel or of the single-run box
list_arrows <-
  list(
    list(x = c(3.83, 4.17), y = c(13.0, 13.0), colour = "red"),
    list(
      x = c(5.9, 5.9, 2.1, 2.1),
      y = c(11.75, 11.47, 11.47, 11.32),
      colour = "red"
    ),
    list(x = c(3.83, 4.17), y = c(10.05, 10.05), colour = "grey_dark"),
    list(
      x = c(5.9, 5.9, 2.1, 2.1),
      y = c(8.65, 8.45, 8.45, 8.27),
      colour = "grey_dark"
    ),
    list(x = c(3.83, 4.17), y = c(7.4, 7.4), colour = "grey_dark"),
    list(
      x = c(5.9, 5.9, 2.1, 2.1),
      y = c(6.0, 5.8, 5.8, 5.62),
      colour = "grey_dark"
    ),
    list(
      x = c(2.1, 2.1, 1.3, 1.3),
      y = c(3.42, 3.18, 3.18, 2.92),
      colour = "red"
    ),
    list(x = c(2.33, 2.67), y = c(1.95, 1.95), colour = "red"),
    list(x = c(5.13, 5.47), y = c(1.95, 1.95), colour = "red")
  )

value_width <- 8

value_y_min <- 0.2

value_y_max <- 14.15

ragg::agg_png(
  filename = path_figure,
  width = value_width,
  height = value_y_max - value_y_min,
  units = "in",
  res = 200,
  background = purrr::chuck(vec_colours, "paper")
)

grid::grid.newpage()

grid::pushViewport(
  grid::viewport(
    xscale = c(0, value_width),
    yscale = c(value_y_min, value_y_max)
  )
)

# Box of the single run
grid::grid.roundrect(
  x = grid::unit(
    x = 4,
    units = "native"
  ),
  y = grid::unit(
    x = 7.4,
    units = "native"
  ),
  width = grid::unit(
    x = 7.6,
    units = "native"
  ),
  height = grid::unit(
    x = 7.9,
    units = "native"
  ),
  r = grid::unit(
    x = 0.25,
    units = "in"
  ),
  gp = grid::gpar(
    fill = grDevices::adjustcolor(
      purrr::chuck(vec_colours, "pink"),
      alpha.f = 0.35
    ),
    col = NA
  )
)

grid::grid.text(
  label = "Single run",
  x = grid::unit(
    x = 5.9,
    units = "native"
  ),
  y = grid::unit(
    x = 4.75,
    units = "native"
  ),
  gp = grid::gpar(
    fontsize = 28,
    fontface = "bold",
    fontfamily = sel_font_heading,
    col = purrr::chuck(vec_colours, "red_dark")
  )
)

# Panels with their captions
purrr::pwalk(
  .l = data_layout,
  .f = ~ {
    # Columns of data_layout: panel, centre (x, y), width, height, caption
    panel <- ..1

    x <- ..2

    y <- ..3

    w <- ..4

    h <- ..5

    caption <- ..6

    grid::grid.roundrect(
      x = grid::unit(
        x = x,
        units = "native"
      ),
      y = grid::unit(
        x = y,
        units = "native"
      ),
      width = grid::unit(
        x = w,
        units = "native"
      ),
      height = grid::unit(
        x = h,
        units = "native"
      ),
      r = grid::unit(
        x = 0.15,
        units = "in"
      ),
      gp = grid::gpar(
        fill = purrr::chuck(vec_colours, "paper"),
        col = purrr::chuck(vec_colours, "grey_mid"),
        lwd = 1.2
      )
    )

    grid::grid.text(
      label = caption,
      x = grid::unit(
        x = x,
        units = "native"
      ),
      y = grid::unit(
        x = y - h / 2 - 0.06,
        units = "native"
      ),
      just = "top",
      gp = grid::gpar(
        fontsize = size_caption,
        fontfamily = sel_font_text,
        lineheight = 0.95,
        col = purrr::chuck(vec_colours, "ink")
      )
    )

    if (
      panel %in% names(list_plots)
    ) {
      grid::pushViewport(
        grid::viewport(
          x = grid::unit(
            x = x,
            units = "native"
          ),
          y = grid::unit(
            x = y,
            units = "native"
          ),
          width = grid::unit(
            x = w - 0.16,
            units = "native"
          ),
          height = grid::unit(
            x = h - 0.16,
            units = "native"
          )
        )
      )

      grid::grid.draw(
        ggplot2::ggplotGrob(purrr::chuck(list_plots, panel))
      )

      grid::popViewport()
    }
  }
)

# Stack of single runs, standing for the repetition of runs; the front
#    card is drawn last, at the lower left
purrr::walk(
  .x = rev(seq_len(8)) - 1,
  .f = ~ grid::grid.roundrect(
    x = grid::unit(
      x = 1.09 + .x * 0.06,
      units = "native"
    ),
    y = grid::unit(
      x = 1.74 + .x * 0.06,
      units = "native"
    ),
    width = grid::unit(
      x = 1.2,
      units = "native"
    ),
    height = grid::unit(
      x = 0.9,
      units = "native"
    ),
    r = grid::unit(
      x = 0.08,
      units = "in"
    ),
    gp = grid::gpar(
      fill = purrr::chuck(vec_colours, "pink"),
      col = purrr::chuck(vec_colours, "paper"),
      lwd = 1.2
    )
  )
)

grid::grid.text(
  label = "x rand",
  x = grid::unit(
    x = 1.09,
    units = "native"
  ),
  y = grid::unit(
    x = 1.74,
    units = "native"
  ),
  gp = grid::gpar(
    fontsize = 17,
    fontface = "bold",
    fontfamily = sel_font_heading,
    col = purrr::chuck(vec_colours, "ink")
  )
)

# Arrows: one line width and one head size throughout
purrr::walk(
  .x = list_arrows,
  .f = ~ grid::grid.lines(
    x = grid::unit(
      x = purrr::chuck(.x, "x"),
      units = "native"
    ),
    y = grid::unit(
      x = purrr::chuck(.x, "y"),
      units = "native"
    ),
    arrow = grid::arrow(
      length = grid::unit(
        x = 0.13,
        units = "in"
      ),
      type = "closed"
    ),
    gp = grid::gpar(
      col = purrr::chuck(vec_colours, purrr::chuck(.x, "colour")),
      fill = purrr::chuck(vec_colours, purrr::chuck(.x, "colour")),
      lwd = 4,
      linejoin = "mitre"
    )
  )
)

grDevices::dev.off()

cat("Written:", path_figure, "\n")
cat("Fonts:", sel_font_text, "/", sel_font_heading, "\n")
