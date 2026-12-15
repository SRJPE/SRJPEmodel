# MCMC convergence diagnostics shared by every submodel, for Stan (rstan or
# cmdstanr) and BUGS (R2WinBUGS) fits.

#' Compute MCMC convergence diagnostics for a Stan or BUGS fit
#'
#' @details Computes rank-normalized split R-hat, bulk-ESS and tail-ESS
#'   (Vehtari et al. 2021) with the `posterior` package from the post-warmup
#'   draws of each chain, so Stan and BUGS fits are scored the same way. A BUGS
#'   fit's draws come from `sims.array`, not the `Rhat` and `n.eff` that
#'   R2WinBUGS reports, which use the older Gelman-Rubin method. Divergences,
#'   max-treedepth hits and E-BFMI are Stan-only and are `NA` for BUGS fits.
#' @param fit A fitted model: a `stanfit` (rstan) or `CmdStanFit` (cmdstanr)
#'   object when `engine = "stan"`, a `bugs` object (R2WinBUGS) when
#'   `engine = "bugs"`.
#' @param engine Character. `"stan"` or `"bugs"`.
#' @param variables Character. Parameters to screen, by name (`"N"` selects
#'   every element of `N`). `NULL` (the default) screens every saved parameter.
#' @param thresholds Named list of pass thresholds: `max_rhat`,
#'   `min_ess_per_chain` (applied to both bulk- and tail-ESS),
#'   `max_divergent`, `max_treedepth_hits` and `min_ebfmi`. `NULL` (the
#'   default) uses `max_rhat` 1.01 for Stan and 1.05 for BUGS,
#'   `min_ess_per_chain` 100, no divergences or max-treedepth hits, and
#'   `min_ebfmi` 0.3. A fit that misses a threshold is flagged in `pass` and
#'   `flag_reasons`, never stopped.
#' @returns A named list:
#' * **fit** One-row tibble: `engine`, `n_chains`, `n_draws_per_chain`,
#'   `n_variables`, `max_rhat` and `rhat_variable` (the parameter with the
#'   highest R-hat), `min_ess_bulk`, `min_ess_tail`, `min_ess_per_chain` and
#'   `ess_variable` (the parameter with the lowest ESS), `n_divergent`,
#'   `n_max_treedepth`, `min_ebfmi`, `pass` and `flag_reasons` (`""` when
#'   `pass` is `TRUE`).
#' * **parameters** Tibble with one row per screened parameter: `variable`,
#'   `rhat`, `ess_bulk`, `ess_tail`.
#' @family Diagnostics
#' @export
compute_diagnostics <- function(
  fit,
  engine,
  variables = NULL,
  thresholds = NULL
) {
  if (!is.character(engine) || length(engine) != 1 || !engine %in% c("stan", "bugs")) {
    cli::cli_abort("{.arg engine} must be {.val stan} or {.val bugs}.")
  }
  if (engine == "stan" && !inherits(fit, c("stanfit", "CmdStanFit"))) {
    cli::cli_abort(
      "{.arg fit} must be a {.cls stanfit} or {.cls CmdStanFit} object when {.arg engine} is {.val stan}."
    )
  }
  if (engine == "bugs" && !inherits(fit, "bugs")) {
    cli::cli_abort(
      "{.arg fit} must be a {.cls bugs} object when {.arg engine} is {.val bugs}."
    )
  }
  # R-hat thresholds in use, from strictest to loosest:
  # * 1.01: Vehtari et al. 2021, rank-normalized split R-hat, the Stan default
  #   (https://doi.org/10.1214/20-BA1221) and Gelman et al. 2020, Bayesian
  #   workflow (https://arxiv.org/abs/2011.01808)
  # * 1.05: the rstan documentation (https://mc-stan.org/rstan/reference/Rhat.html)
  #   and Mimnagh et al. 2022, JAGS N-mixture models
  #   (https://doi.org/10.1007/s10651-022-00542-7)
  # * 1.1: Gelman et al. 2013, Bayesian Data Analysis 3rd ed., section 11.4
  #   (http://www.stat.columbia.edu/~gelman/book/), Brooks and Gelman 1998
  #   (https://doi.org/10.1080/10618600.1998.10474787) and Walden and Som 2026,
  #   RST trap efficiency models (https://doi.org/10.1093/najfmt/vqag005)
  # BUGS defaults to 1.05: Gibbs chains mix more slowly than Stan's, and the
  # BT-SPAS-X abundance fits' weekly N and spline terms rarely reach 1.01 at
  # the package's MCMC settings, while 1.1 is too loose (Vehtari et al. 2021).
  if (is.null(thresholds)) {
    thresholds <- list(
      max_rhat = if (engine == "bugs") 1.05 else 1.01,
      min_ess_per_chain = 100,
      max_divergent = 0,
      max_treedepth_hits = 0,
      min_ebfmi = 0.3
    )
  }
  threshold_names <- c(
    "max_rhat",
    "min_ess_per_chain",
    "max_divergent",
    "max_treedepth_hits",
    "min_ebfmi"
  )
  if (!setequal(names(thresholds), threshold_names)) {
    cli::cli_abort("{.arg thresholds} must have exactly the names {.val {threshold_names}}.")
  }

  draws <- if (engine == "bugs") {
    posterior::as_draws_array(fit$sims.array)
  } else if (inherits(fit, "CmdStanFit")) {
    fit$draws()
  } else {
    posterior::as_draws_array(rstan::extract(fit, permuted = FALSE))
  }
  if (!is.null(variables)) {
    draws <- posterior::subset_draws(draws, variable = variables)
  }

  parameters <- posterior::summarise_draws(
    draws,
    rhat = posterior::rhat,
    ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  ) |>
    tibble::as_tibble()

  # sampler diagnostics exist for Stan's NUTS sampler only
  n_divergent <- NA_integer_
  n_max_treedepth <- NA_integer_
  min_ebfmi <- NA_real_
  if (inherits(fit, "CmdStanFit")) {
    sampler <- fit$diagnostic_summary(quiet = TRUE)
    n_divergent <- sum(sampler$num_divergent)
    n_max_treedepth <- sum(sampler$num_max_treedepth)
    min_ebfmi <- min(sampler$ebfmi)
  } else if (engine == "stan") {
    n_divergent <- rstan::get_num_divergent(fit)
    n_max_treedepth <- rstan::get_num_max_treedepth(fit)
    min_ebfmi <- min(rstan::get_bfmi(fit))
  }

  n_chains <- posterior::nchains(draws)
  # constant parameters have NA R-hat and ESS; they say nothing about mixing
  max_rhat <- max(parameters$rhat, na.rm = TRUE)
  min_ess_bulk <- min(parameters$ess_bulk, na.rm = TRUE)
  min_ess_tail <- min(parameters$ess_tail, na.rm = TRUE)
  min_ess_per_chain <- min(min_ess_bulk, min_ess_tail) / n_chains
  ess_low <- pmin(parameters$ess_bulk, parameters$ess_tail)

  flag_reasons <- c(
    if (!is.finite(max_rhat) || max_rhat > thresholds$max_rhat) {
      sprintf("R-hat %.3f > %.2f", max_rhat, thresholds$max_rhat)
    },
    if (!is.finite(min_ess_per_chain) || min_ess_per_chain < thresholds$min_ess_per_chain) {
      sprintf("min ESS/chain %.0f < %g", min_ess_per_chain, thresholds$min_ess_per_chain)
    },
    if (isTRUE(n_divergent > thresholds$max_divergent)) {
      paste(n_divergent, "divergences")
    },
    if (isTRUE(n_max_treedepth > thresholds$max_treedepth_hits)) {
      paste(n_max_treedepth, "max-treedepth hits")
    },
    if (isTRUE(min_ebfmi < thresholds$min_ebfmi)) {
      sprintf("E-BFMI %.2f < %g", min_ebfmi, thresholds$min_ebfmi)
    }
  )

  fit_row <- tibble::tibble(
    engine = engine,
    n_chains = n_chains,
    n_draws_per_chain = posterior::niterations(draws),
    n_variables = nrow(parameters),
    max_rhat = max_rhat,
    rhat_variable = parameters$variable[which.max(parameters$rhat)][1],
    min_ess_bulk = min_ess_bulk,
    min_ess_tail = min_ess_tail,
    min_ess_per_chain = min_ess_per_chain,
    ess_variable = parameters$variable[which.min(ess_low)][1],
    n_divergent = n_divergent,
    n_max_treedepth = n_max_treedepth,
    min_ebfmi = min_ebfmi,
    pass = length(flag_reasons) == 0,
    flag_reasons = paste(flag_reasons, collapse = "; ")
  )
  list(fit = fit_row, parameters = parameters)
}
