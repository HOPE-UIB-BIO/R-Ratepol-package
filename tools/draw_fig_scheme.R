# Draw man/figures/FIG_Scheme.png, the scheme of the RRatepol workflow
#    shown in the article "package-description".
#
# Run from the package root in a fresh R session:
#    Rscript tools/draw_fig_scheme.R
#
# The panels are drawn from the first record of `example_data`, in the
#    colours of the package palette (util_select_colour()). The three
#    shifts of the moving window are told apart by colour: red, blue, and
#    ink.

devtools::load_all(".", quiet = TRUE)

path_figure <- "man/figures/FIG_Scheme.png"

vec_colours <-
  util_select_colour()

vec_shift_colours <-
  c(
    "1" = purrr::chuck(vec_colours, "red"),
    "2" = purrr::chuck(vec_colours, "blue"),
    "3" = purrr::chuck(vec_colours, "ink")
  )

data_age <-
  purrr::chuck(RRatepol::example_data, "sample_age", 1)

data_community <-
  purrr::chuck(RRatepol::example_data, "pollen_data", 1)

mat_age_uncertainty <-
  purrr::chuck(RRatepol::example_data, "age_uncertainty", 1)

bin_size <- 500

n_shifts <- 3

age_max <- 4000

# Common look of the small panels: no grid, only the time axis
theme_panel <-
  util_build_theme() +
  ggplot2::theme(
    axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    axis.line.y = ggplot2::element_blank(),
    axis.title.x = ggplot2::element_text(size = 11),
    plot.background = ggplot2::element_blank(),
    panel.background = ggplot2::element_blank(),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_blank(),
    legend.position = "none",
    plot.margin = ggplot2::margin(4, 6, 2, 6)
  )

# 1. Data smoothing -----

data_proportions <-
  data_community %>%
  dplyr::mutate(
    total = rowSums(dplyr::across(-"sample_id"))
  ) %>%
  dplyr::left_join(data_age, by = "sample_id")

sel_taxon <-
  data_community %>%
  dplyr::select(-"sample_id") %>%
  colSums() %>%
  which.max() %>%
  names()

data_smoothing <-
  data_proportions %>%
  dplyr::filter(.data$age <= age_max) %>%
  dplyr::mutate(
    raw = .data[[sel_taxon]] / .data$total,
    smoothed = as.numeric(
      stats::filter(.data$raw, rep(1 / 5, 5), sides = 2)
    )
  )

value_offset <-
  diff(range(data_smoothing$raw)) * 1.2

plot_smoothing <-
  ggplot2::ggplot(
    data = data_smoothing,
    mapping = ggplot2::aes(x = .data$age)
  ) +
  ggplot2::geom_line(
    mapping = ggplot2::aes(y = .data$raw),
    colour = purrr::chuck(vec_colours, "grey"),
    linewidth = 0.5
  ) +
  ggplot2::geom_line(
    mapping = ggplot2::aes(y = .data$smoothed - value_offset),
    colour = purrr::chuck(vec_colours, "ink"),
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  ggplot2::annotate(
    geom = "segment",
    x = age_max * 0.5,
    xend = age_max * 0.5,
    y = min(data_smoothing$raw),
    yend = max(data_smoothing$smoothed, na.rm = TRUE) - value_offset,
    colour = purrr::chuck(vec_colours, "grey_dark"),
    arrow = grid::arrow(length = grid::unit(2, "mm"))
  ) +
  ggplot2::labs(x = "time") +
  theme_panel

# 2. Working Units of the moving window -----

data_bin_edges <-
  purrr::map(
    .x = seq_len(n_shifts),
    .f = ~ tibble::tibble(
      shift = as.character(.x),
      edge = seq(
        from = (.x - 1) * bin_size / n_shifts,
        to = age_max,
        by = bin_size
      )
    )
  ) %>%
  dplyr::bind_rows()

plot_working_units <-
  ggplot2::ggplot(
    data = data_bin_edges,
    mapping = ggplot2::aes(
      x = .data$edge,
      y = as.numeric(.data$shift),
      colour = .data$shift
    )
  ) +
  ggplot2::geom_segment(
    mapping = ggplot2::aes(
      xend = .data$edge,
      y = as.numeric(.data$shift) - 0.3,
      yend = as.numeric(.data$shift) + 0.3
    ),
    linewidth = 0.6
  ) +
  ggplot2::geom_segment(
    data = data_bin_edges %>%
      dplyr::group_by(.data$shift) %>%
      dplyr::summarise(
        edge_min = min(.data$edge),
        edge_max = max(.data$edge),
        .groups = "drop"
      ),
    mapping = ggplot2::aes(
      x = .data$edge_min,
      xend = .data$edge_max,
      y = as.numeric(.data$shift),
      yend = as.numeric(.data$shift)
    ),
    linewidth = 0.4,
    linetype = 2
  ) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::scale_y_reverse(limits = c(3.6, 0.4)) +
  ggplot2::labs(x = "time") +
  theme_panel

# 3. One age sequence drawn from the age uncertainty -----

base::set.seed(900723)

vec_draws <-
  sample(nrow(mat_age_uncertainty), 30)

sel_draw <-
  purrr::chuck(vec_draws, 1)

data_draws <-
  purrr::map(
    .x = vec_draws,
    .f = ~ tibble::tibble(
      draw = .x,
      depth = data_age$depth,
      age = mat_age_uncertainty[.x, ]
    )
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::filter(.data$age <= age_max)

plot_age_draws <-
  ggplot2::ggplot(
    data = data_draws,
    mapping = ggplot2::aes(x = .data$age, y = .data$depth)
  ) +
  ggplot2::geom_point(
    colour = purrr::chuck(vec_colours, "grey_mid"),
    size = 0.4,
    alpha = 0.6
  ) +
  ggplot2::geom_line(
    data = dplyr::filter(data_draws, .data$draw == sel_draw),
    colour = purrr::chuck(vec_colours, "ink"),
    linewidth = 0.6,
    orientation = "y"
  ) +
  ggplot2::geom_point(
    data = dplyr::filter(data_draws, .data$draw == sel_draw),
    colour = purrr::chuck(vec_colours, "ink"),
    size = 0.8
  ) +
  ggplot2::scale_y_reverse() +
  ggplot2::labs(x = "time") +
  theme_panel

# 4. One level selected in each bin, per shift -----

data_levels <-
  tibble::tibble(
    sample_id = data_age$sample_id,
    age = mat_age_uncertainty[sel_draw, ]
  ) %>%
  dplyr::filter(.data$age >= 0, .data$age <= age_max)

base::set.seed(900723)

data_selected <-
  purrr::map(
    .x = seq_len(n_shifts),
    .f = ~ data_levels %>%
      dplyr::mutate(
        shift = as.character(.x),
        bin = floor((.data$age - (.x - 1) * bin_size / n_shifts) / bin_size)
      ) %>%
      dplyr::filter(.data$age >= (.x - 1) * bin_size / n_shifts) %>%
      dplyr::group_by(.data$bin) %>%
      dplyr::slice_sample(n = 1) %>%
      dplyr::ungroup()
  ) %>%
  dplyr::bind_rows()

data_levels_by_shift <-
  tidyr::crossing(
    data_levels,
    shift = as.character(seq_len(n_shifts))
  )

plot_selection <-
  ggplot2::ggplot(
    mapping = ggplot2::aes(x = .data$age)
  ) +
  ggplot2::geom_vline(
    data = data_bin_edges,
    mapping = ggplot2::aes(xintercept = .data$edge),
    colour = purrr::chuck(vec_colours, "grey_light"),
    linewidth = 0.3
  ) +
  ggplot2::geom_segment(
    data = data_levels_by_shift,
    mapping = ggplot2::aes(xend = .data$age, y = 0, yend = 0.4),
    colour = purrr::chuck(vec_colours, "grey"),
    linewidth = 0.3
  ) +
  ggplot2::geom_segment(
    data = data_selected,
    mapping = ggplot2::aes(
      xend = .data$age,
      y = 0,
      yend = 1,
      colour = .data$shift
    ),
    linewidth = 0.7
  ) +
  ggplot2::facet_wrap(~ shift, ncol = 1) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::labs(x = "time") +
  theme_panel

# 5. Counts standardised to the same number of grains -----

n_individuals <- 150

data_counts <-
  data_proportions %>%
  dplyr::filter(.data$age >= 0, .data$age <= age_max) %>%
  dplyr::select("age", "total") %>%
  dplyr::mutate(standardised = pmin(.data$total, n_individuals)) %>%
  tidyr::pivot_longer(
    cols = c("total", "standardised"),
    names_to = "step",
    values_to = "count"
  ) %>%
  dplyr::mutate(
    step = factor(.data$step, levels = c("total", "standardised"))
  )

plot_standardisation <-
  ggplot2::ggplot(
    data = data_counts,
    mapping = ggplot2::aes(x = .data$age, y = .data$count)
  ) +
  ggplot2::geom_col(
    mapping = ggplot2::aes(fill = .data$step),
    width = 30
  ) +
  ggplot2::geom_hline(
    yintercept = n_individuals,
    colour = purrr::chuck(vec_colours, "red"),
    linewidth = 0.4,
    linetype = 2
  ) +
  ggplot2::facet_wrap(~ step, nrow = 1) +
  ggplot2::scale_fill_manual(
    values = c(
      total = purrr::chuck(vec_colours, "grey_mid"),
      standardised = purrr::chuck(vec_colours, "grey_dark")
    )
  ) +
  ggplot2::labs(x = "time") +
  theme_panel

# 6. and 7. RoC of a single run, per shift and combined -----

data_single_run <-
  estimate_roc(
    data_source_community = data_community,
    data_source_age = data_age,
    smooth_method = "shep",
    dissimilarity_coefficient = "chisq",
    working_units = "MW",
    bin_size = bin_size,
    number_of_shifts = n_shifts,
    rand = NULL,
    seed = 900723,
    silent = TRUE
  ) %>%
  dplyr::arrange(.data$Age) %>%
  dplyr::mutate(
    shift = as.character((dplyr::row_number() - 1) %% n_shifts + 1)
  ) %>%
  dplyr::filter(.data$Age <= age_max)

plot_roc_shifts <-
  ggplot2::ggplot(
    data = data_single_run,
    mapping = ggplot2::aes(
      x = .data$Age,
      y = .data$ROC,
      colour = .data$shift
    )
  ) +
  ggplot2::geom_point(size = 1.2) +
  ggplot2::facet_wrap(~ shift, ncol = 1) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::labs(x = "time") +
  theme_panel

plot_roc_single <-
  ggplot2::ggplot(
    data = data_single_run,
    mapping = ggplot2::aes(x = .data$Age, y = .data$ROC)
  ) +
  ggplot2::geom_line(
    colour = purrr::chuck(vec_colours, "grey_dark"),
    linewidth = 0.4,
    linetype = 2
  ) +
  ggplot2::geom_point(
    mapping = ggplot2::aes(colour = .data$shift),
    size = 1.4
  ) +
  ggplot2::scale_colour_manual(values = vec_shift_colours) +
  ggplot2::labs(x = "time", y = "RoC score") +
  theme_panel +
  ggplot2::theme(
    axis.title.y = ggplot2::element_text(size = 11, angle = 90),
    axis.line.y = ggplot2::element_line(
      colour = purrr::chuck(vec_colours, "ink")
    )
  )

# 9. and 10. Summary across runs and peak points -----

list_settings <-
  list(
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
    silent = TRUE
  )

data_runs <-
  purrr::map(
    .x = seq_len(8),
    .f = ~ rlang::exec(
      estimate_roc,
      !!!list_settings,
      rand = NULL,
      seed = 900723 + .x
    ) %>%
      dplyr::mutate(run = .x)
  ) %>%
  dplyr::bind_rows() %>%
  dplyr::filter(.data$Age <= age_max)

data_summary <-
  rlang::exec(
    estimate_roc,
    !!!list_settings,
    rand = 100,
    seed = 900723
  ) %>%
  detect_peak_points(
    sel_method = "trend_non_linear",
    silent = TRUE
  )

data_summary_plotted <-
  dplyr::filter(data_summary, .data$Age <= age_max)

data_trend <-
  tibble::tibble(
    Age = data_summary$Age,
    ROC = make_trend(
      data_source = data_summary,
      sel_method = "non_linear",
      silent = TRUE
    )
  ) %>%
  dplyr::filter(.data$Age <= age_max)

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
    mapping = ggplot2::aes(group = .data$run),
    colour = purrr::chuck(vec_colours, "red_soft"),
    linewidth = 0.3,
    linetype = 2
  ) +
  ggplot2::geom_line(
    data = data_summary_plotted,
    colour = purrr::chuck(vec_colours, "grey"),
    linewidth = 0.8
  ) +
  ggplot2::labs(x = "time", y = "RoC score") +
  theme_panel +
  ggplot2::theme(
    axis.title.y = ggplot2::element_text(size = 11, angle = 90),
    axis.line.y = ggplot2::element_line(
      colour = purrr::chuck(vec_colours, "ink")
    )
  )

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
    linewidth = 0.8
  ) +
  ggplot2::geom_line(
    data = data_trend,
    colour = purrr::chuck(vec_colours, "blue"),
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    data = dplyr::filter(data_summary_plotted, .data$Peak == TRUE),
    shape = 21,
    fill = purrr::chuck(vec_colours, "red"),
    colour = purrr::chuck(vec_colours, "paper"),
    stroke = 0.5,
    size = 2.6
  ) +
  ggplot2::labs(x = "time") +
  theme_panel

# Layout -----

# Positions in inches on a canvas of 8 x 15 inches, measured from the
#    bottom-left corner: centre (x, y), width, height, and caption
data_layout <-
  tibble::tribble(
    ~ panel, ~ x, ~ y, ~ w, ~ h, ~ caption,
    "smoothing", 2.05, 13.65, 3.3, 1.9,
    "Smoothing of the assemblage data",
    "working_units", 5.95, 13.65, 3.3, 1.9, "Creation of time bins",
    "age_draws", 2.15, 10.75, 3.3, 1.7,
    "Selection of one time series\nfrom age uncertainties",
    "selection", 5.85, 10.75, 3.3, 1.7, "Subsetting levels in each bin",
    "standardisation", 2.15, 7.95, 3.3, 1.7,
    "Standardisation of abundance\nin each Working Unit",
    "roc_shifts", 5.85, 7.95, 3.3, 1.7,
    "Calculation of RoC between\nadjacent Working Units",
    "roc_single", 2.15, 5.25, 3.3, 1.7, "Summary of single run",
    "runs", 1.15, 2.1, 1.9, 1.9, "Repeat the calculation\nmultiple times",
    "summary", 3.75, 2.1, 2.6, 1.9,
    "Summary of results\nfrom all calculations",
    "peaks", 6.6, 2.1, 2.2, 1.9, "Detection of peak-points"
  )

list_plots <-
  list(
    smoothing = plot_smoothing,
    working_units = plot_working_units,
    age_draws = plot_age_draws,
    selection = plot_selection,
    standardisation = plot_standardisation,
    roc_shifts = plot_roc_shifts,
    roc_single = plot_roc_single,
    summary = plot_summary,
    peaks = plot_peaks
  )

# Arrows from panel to panel, as start and end points in inches
data_arrows <-
  tibble::tribble(
    ~ x0, ~ y0, ~ x1, ~ y1, ~ colour,
    3.8, 13.65, 4.2, 13.65, "red",
    5.95, 12.35, 3.9, 11.75, "red",
    3.85, 10.75, 4.15, 10.75, "grey_dark",
    4.6, 9.75, 3.7, 8.95, "grey_dark",
    3.85, 7.95, 4.15, 7.95, "grey_dark",
    4.6, 6.95, 3.7, 6.25, "grey_dark",
    1.15, 4.0, 1.15, 3.15, "red",
    2.12, 2.1, 2.43, 2.1, "red",
    5.07, 2.1, 5.48, 2.1, "red"
  )

path_dir <- dirname(path_figure)

grDevices::png(
  filename = path_figure,
  width = 8,
  height = 15,
  units = "in",
  res = 200,
  type = "cairo"
)

grid::grid.newpage()

grid::pushViewport(
  grid::viewport(
    xscale = c(0, 8),
    yscale = c(0, 15)
  )
)

# Box of the single run
grid::grid.roundrect(
  x = grid::unit(4, "native"),
  y = grid::unit(8.15, "native"),
  width = grid::unit(7.7, "native"),
  height = grid::unit(7.6, "native"),
  r = grid::unit(0.25, "in"),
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
  x = grid::unit(5.85, "native"),
  y = grid::unit(5.25, "native"),
  gp = grid::gpar(
    fontsize = 22,
    fontface = "bold",
    col = purrr::chuck(vec_colours, "red_dark")
  )
)

# Panels with their captions
purrr::pwalk(
  .l = data_layout,
  .f = function(panel, x, y, w, h, caption) {
    grid::grid.roundrect(
      x = grid::unit(x, "native"),
      y = grid::unit(y, "native"),
      width = grid::unit(w, "native"),
      height = grid::unit(h, "native"),
      r = grid::unit(0.15, "in"),
      gp = grid::gpar(
        fill = purrr::chuck(vec_colours, "paper"),
        col = purrr::chuck(vec_colours, "grey_mid"),
        lwd = 0.8
      )
    )

    grid::grid.text(
      label = caption,
      x = grid::unit(x, "native"),
      y = grid::unit(y - h / 2 - 0.08, "native"),
      just = "top",
      gp = grid::gpar(
        fontsize = 12,
        lineheight = 0.95,
        col = purrr::chuck(vec_colours, "ink")
      )
    )

    if (
      panel %in% names(list_plots)
    ) {
      grid::pushViewport(
        grid::viewport(
          x = grid::unit(x, "native"),
          y = grid::unit(y, "native"),
          width = grid::unit(w - 0.2, "native"),
          height = grid::unit(h - 0.2, "native")
        )
      )

      grid::grid.draw(
        ggplot2::ggplotGrob(purrr::chuck(list_plots, panel))
      )

      grid::popViewport()
    }
  }
)

# Stack of single runs, standing for the repetition of runs
purrr::walk(
  .x = rev(seq_len(8)),
  .f = ~ grid::grid.roundrect(
    x = grid::unit(0.95 + .x * 0.07, "native"),
    y = grid::unit(1.85 + .x * 0.07, "native"),
    width = grid::unit(1.1, "native"),
    height = grid::unit(0.9, "native"),
    r = grid::unit(0.08, "in"),
    gp = grid::gpar(
      fill = grDevices::adjustcolor(
        purrr::chuck(vec_colours, "pink"),
        alpha.f = 0.9
      ),
      col = purrr::chuck(vec_colours, "paper"),
      lwd = 1
    )
  )
)

grid::grid.text(
  label = "x rand",
  x = grid::unit(1.3, "native"),
  y = grid::unit(2.0, "native"),
  gp = grid::gpar(
    fontsize = 13,
    fontface = "bold",
    col = purrr::chuck(vec_colours, "ink")
  )
)

# Arrows
purrr::pwalk(
  .l = data_arrows,
  .f = function(x0, y0, x1, y1, colour) {
    grid::grid.segments(
      x0 = grid::unit(x0, "native"),
      y0 = grid::unit(y0, "native"),
      x1 = grid::unit(x1, "native"),
      y1 = grid::unit(y1, "native"),
      arrow = grid::arrow(
        length = grid::unit(0.14, "in"),
        type = "closed"
      ),
      gp = grid::gpar(
        col = purrr::chuck(vec_colours, colour),
        fill = purrr::chuck(vec_colours, colour),
        lwd = 4
      )
    )
  }
)

grDevices::dev.off()

cat("Written:", path_figure, "\n")
