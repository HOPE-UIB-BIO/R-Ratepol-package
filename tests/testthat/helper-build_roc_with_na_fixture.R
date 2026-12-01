# RoC of the first example record with one value inside the sequence set
#    to NA, as in a table edited by hand
build_roc_with_na_fixture <- function() {
  data_roc <-
    make_roc_data()

  res <-
    dplyr::mutate(
      data_roc,
      ROC = base::replace(
        x = ROC,
        list = 10L,
        values = NA_real_
      )
    )

  return(res)
}
