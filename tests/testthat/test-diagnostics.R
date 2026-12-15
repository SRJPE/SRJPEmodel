# A bugs-like object holds only what compute_diagnostics() reads: sims.array,
# iterations x chains x parameters.
fake_bugs <- function(chain_offsets) {
  withr::local_seed(1)
  sims <- array(
    stats::rnorm(500 * 3 * 2),
    dim = c(500, 3, 2),
    dimnames = list(NULL, NULL, c("a", "N[1]"))
  )
  sims[, , "N[1]"] <- sweep(sims[, , "N[1]"], 2, chain_offsets, "+")
  structure(list(sims.array = sims), class = "bugs")
}

test_that("compute_diagnostics() passes well-mixed BUGS chains", {
  result <- compute_diagnostics(fake_bugs(c(0, 0, 0)), "bugs")
  expect_true(result$fit$pass)
  expect_equal(result$fit$flag_reasons, "")
  expect_equal(result$parameters$variable, c("a", "N[1]"))
  expect_true(is.na(result$fit$n_divergent))
})

test_that("compute_diagnostics() flags BUGS chains that haven't mixed", {
  result <- compute_diagnostics(fake_bugs(c(0, 0, 3)), "bugs")
  expect_false(result$fit$pass)
  expect_equal(result$fit$rhat_variable, "N[1]")
  expect_match(result$fit$flag_reasons, "R-hat")
})

test_that("compute_diagnostics() screens only the variables asked for", {
  result <- compute_diagnostics(fake_bugs(c(0, 0, 3)), "bugs", variables = "a")
  expect_equal(result$parameters$variable, "a")
  expect_true(result$fit$pass)
})

test_that("compute_diagnostics() errors on bad arguments", {
  expect_snapshot(compute_diagnostics(fake_bugs(c(0, 0, 0)), "stan"), error = TRUE)
  expect_snapshot(compute_diagnostics(list(), "bugs"), error = TRUE)
  expect_snapshot(compute_diagnostics(fake_bugs(c(0, 0, 0)), "jags"), error = TRUE)
  expect_snapshot(
    compute_diagnostics(fake_bugs(c(0, 0, 0)), "bugs", thresholds = list(max_rhat = 1.1)),
    error = TRUE
  )
})

test_that("compute_diagnostics() uses R-hat 1.05 for BUGS by default", {
  # chain offsets that give an R-hat between 1.01 and 1.05
  result <- compute_diagnostics(fake_bugs(c(0, 0, 0.4)), "bugs")
  expect_gt(result$fit$max_rhat, 1.01)
  expect_lt(result$fit$max_rhat, 1.05)
  expect_true(result$fit$pass)
  strict <- compute_diagnostics(
    fake_bugs(c(0, 0, 0.4)),
    "bugs",
    thresholds = list(
      max_rhat = 1.01,
      min_ess_per_chain = 100,
      max_divergent = 0,
      max_treedepth_hits = 0,
      min_ebfmi = 0.3
    )
  )
  expect_false(strict$fit$pass)
})
