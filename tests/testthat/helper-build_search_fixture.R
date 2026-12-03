# Ages and community of n_samples samples, age_step years apart, as
#    util_search_parameter() takes them
build_search_fixture <- function(
  n_samples,
  age_step
) {
  res <-
    list(
      dat_age = base::data.frame(
        age = base::seq(
          from = 0,
          by = age_step,
          length.out = n_samples
        )
      ),
      dat_community = base::data.frame(
        taxon_a = base::seq_len(n_samples)
      )
    )

  return(res)
}
