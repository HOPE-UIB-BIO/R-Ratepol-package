# Build a minimal estimate_roc() + detect_peak_points() result
# suitable as input to plot_roc(). Uses the lightweight make_roc_data()
# (rand = 1) so validation tests run quickly.
make_plot_roc_data <- function() {
  make_roc_data() |>
    detect_peak_points(
      sel_method = "trend_linear"
    )
}
