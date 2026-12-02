#' @title Reduce datasets in merged format
#' @param data_source_reduce `list` with `community`, `age`, and `age_un`
#' @param ommit_vars
#' `character` vector of column names to exclude from community data.
#' @inheritParams reduce_data
#' @description
#' Check the community dataset for all-zero taxa and empty levels and
#' filter them out. This simplified version is optimised for performance.
#' @return
#' The input `data.frame` with redundant columns and rows removed.
#' @keywords internal
reduce_data_simple <-
    function(data_source_reduce,
             ommit_vars = c("label", "res_age", "age_diff"),
             check_taxa = TRUE,
             check_levels = TRUE) {
        util_check_class(data_source_reduce, "data.frame")

        util_check_condition(
            condition = base::nrow(data_source_reduce) > 0,
            msg = "{.arg data_source_reduce} must have at least one row."
        )

        util_check_flag(check_taxa)

        util_check_flag(check_levels)

        data_com <-
            subset_community(
                data_source_reduce,
                ommit_vars = ommit_vars
            )

        if (
            isTRUE(check_taxa)
        ) {
            valid_taxa <-
                (colSums(data_com, na.rm = TRUE) > 0)

            data_source_reduce <-
                data_source_reduce %>%
                dplyr::select(
                    dplyr::any_of(
                        c(
                            ommit_vars,
                            names(valid_taxa[valid_taxa])
                        )
                    )
                )
        }

        if (
            isTRUE(check_levels)
        ) {
            valid_levels <-
                (rowSums(data_com, na.rm = TRUE) > 0)

            data_source_reduce <-
                data_source_reduce[valid_levels, ]
        }

        return(data_source_reduce)
    }
