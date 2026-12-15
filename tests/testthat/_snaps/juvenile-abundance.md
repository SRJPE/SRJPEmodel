# prepare_pCap_inputs() errors on bad arguments

    Code
      prepare_pCap_inputs("all_sites", skew = TRUE)
    Condition
      Error in `prepare_pCap_inputs()`:
      ! `skew` must be NULL for the all_sites model type.

---

    Code
      prepare_pCap_inputs("one_site", skew = FALSE)
    Condition
      Error in `prepare_pCap_inputs()`:
      ! `site_selection` must be one site name for the one_site model type.

---

    Code
      prepare_pCap_inputs("one_site", site_selection = "tisdale")
    Condition
      Error in `prepare_pCap_inputs()`:
      ! `skew` must be TRUE or FALSE for the one_site model type.

---

    Code
      prepare_pCap_inputs("all_sites", exclude_from_hyper = "not a site")
    Condition
      Error in `prepare_pCap_inputs()`:
      ! `exclude_from_hyper` contains a site not in the efficiency data.

---

    Code
      prepare_pCap_inputs("all_sites", log_transform_flow = "yes")
    Condition
      Error in `prepare_pCap_inputs()`:
      ! `log_transform_flow` must be TRUE or FALSE.

# fit_abundance_model_BUGS() errors when burn-in uses every iteration

    Code
      fit_abundance_model_BUGS(list(), "WinBUGS14", n_iter = 500, n_burnin = 500)
    Condition
      Error in `fit_abundance_model_BUGS()`:
      ! `n_burnin` (500) must be less than `n_iter` (500).

