# One taxon with the values vec_values in samples 10 years apart (ages
#    0, 10, 20, ...), as smooth_community_data() takes them
build_smooth_fixture <- function(vec_values) {
  vec_sample_id <-
    base::paste0("s", base::seq_along(vec_values))

  res <-
    base::list(
      community = base::data.frame(
        taxon_a = vec_values,
        row.names = vec_sample_id
      ),
      age = base::data.frame(
        sample_id = vec_sample_id,
        age = base::seq(
          from = 0,
          by = 10,
          length.out = base::length(vec_values)
        ),
        row.names = vec_sample_id
      )
    )

  return(res)
}
