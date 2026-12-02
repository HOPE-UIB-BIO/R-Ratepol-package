#' @title Predict data for a fitted trend
#' @description
#' Fit a linear or GAM model to RoC scores and return the fitted values.
#' @param data_source
#' `data.frame` with columns `ROC` and `Age`.
#' @param sel_method
#' `character`. Which trend to fit:
#' \itemize{
#' \item `"linear"` - a linear model fitted between RoC and age.
#' \item `"non_linear"` - a conservative GAM
#' (`RoC ~ s(age, k = 3)`) using the `mgcv` package.
#' }
#' @param silent
#' `logical`. If `TRUE`, do not warn about RoC values of zero
#' (default = `FALSE`).
#' @return
#' `numeric` vector of fitted values, one per row of `data_source`.
#' @details
#' Both trends assume a Gamma distribution of RoC (Tweedie with power 2)
#' with a log link, which is defined only for values above zero. RoC values
#' of zero are therefore replaced, for the fit only, by half of the
#' smallest RoC value above zero (see [util_replace_zero_roc()]), with a
#' warning unless `silent = TRUE`.
#'
#' `ROC` must not contain `NA`, because the fitted values must match the
#' rows of `data_source`; remove such rows first (see
#' [util_skip_na_roc()]).
#' @seealso [detect_peak_points()]
#' @keywords internal
make_trend <-
    function(data_source,
             sel_method = c("linear", "non_linear"),
             silent = FALSE) {
        util_check_class(data_source, "data.frame")

        util_check_col_names(data_source, c("ROC", "Age"))

        # The fitted values must match the rows of data_source, but the
        #    models drop rows with NA
        n_roc_na <-
            base::sum(
                base::is.na(
                    dplyr::pull(data_source, "ROC")
                )
            )

        util_check_condition(
            condition = n_roc_na == 0,
            msg = c(
                paste(
                    "{.arg data_source} must not contain {.code NA} in",
                    "{.field ROC}."
                ),
                "x" = paste(
                    "{.field ROC} has {.val {n_roc_na}} value{?s} of",
                    "{.code NA}."
                ),
                "i" = "Remove those rows first."
            )
        )

        util_check_class(sel_method, "character")

        util_check_vector_values(sel_method, c("linear", "non_linear"))

        util_check_condition(
            condition = base::length(sel_method) == 1,
            msg = c(
                "{.arg sel_method} must be a single value.",
                "x" = "It has length {.val {base::length(sel_method)}}."
            )
        )

        util_check_flag(silent)

        sel_method <- match.arg(sel_method)

        # The Gamma model needs RoC above zero, so zeros are replaced for
        #    the fit only; the rows stay the same, so the fitted values
        #    match the rows of data_source
        data_fit <-
            util_replace_zero_roc(
                data_source = data_source,
                silent = silent
            )

        if (
            sel_method == "non_linear"
        ) {
            res <-
                mgcv::predict.gam(
                    mgcv::gam(
                        ROC ~ s(Age, k = 3),
                        data = data_fit,
                        family = mgcv::Tweedie(p = 2),
                        method = "REML"
                    ),
                    type = "response"
                )
        } else {
            res <-
                stats::predict.glm(
                    stats::glm(ROC ~ Age,
                        data = data_fit,
                        family = mgcv::Tweedie(p = 2)
                    ),
                    type = "response"
                )
        }

        return(base::as.numeric(res))
    }
