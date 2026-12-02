# check_rand() prints the summary and the case without an estimate

    Code
      base::invisible(check_rand(data_source = data_mc_error_test))
    Message
      i Monte Carlo error assessed in 3 of 6 Working Units. With 100 runs, it exceeds
      10 % of the 95 % interval width in 2 of them. Recommended number of
      randomisation runs (`rand`): 800.

---

    Code
      base::invisible(check_rand(data_source = dplyr::filter(data_mc_error_test,
        Working_Unit %in% base::c("e", "f"))))
    Message
      i The Monte Carlo error could not be estimated: too few runs or no
      randomisation. Run `estimate_roc()` with at least 100 runs (`rand`).

