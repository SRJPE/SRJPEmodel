# compute_diagnostics() errors on bad arguments

    Code
      compute_diagnostics(fake_bugs(c(0, 0, 0)), "stan")
    Condition
      Error in `compute_diagnostics()`:
      ! `fit` must be a <stanfit> or <CmdStanFit> object when `engine` is "stan".

---

    Code
      compute_diagnostics(list(), "bugs")
    Condition
      Error in `compute_diagnostics()`:
      ! `fit` must be a <bugs> object when `engine` is "bugs".

---

    Code
      compute_diagnostics(fake_bugs(c(0, 0, 0)), "jags")
    Condition
      Error in `compute_diagnostics()`:
      ! `engine` must be "stan" or "bugs".

---

    Code
      compute_diagnostics(fake_bugs(c(0, 0, 0)), "bugs", thresholds = list(max_rhat = 1.1))
    Condition
      Error in `compute_diagnostics()`:
      ! `thresholds` must have exactly the names "max_rhat", "min_ess_per_chain", "max_divergent", "max_treedepth_hits", and "min_ebfmi".

