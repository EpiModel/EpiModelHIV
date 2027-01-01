#
# Smoke tests for the simulation engine.
# Most inputs are defined by the "testthat/setup.R" file.
#

test_that("Default simulation runs and produces valid output", {
  n_steps <- 10
  control <- control_msm(
    nsteps = n_steps,
    verbose = FALSE
  )

  sim <- netsim(netest, param, init, control)
  d_sim <- as.data.frame(sim)

  # Simulation completed all steps
  expect_equal(nrow(d_sim), n_steps)

  # Population size is tracked and positive
  expect_true("num" %in% names(d_sim))
  expect_true(all(d_sim$num > 0))

  # HIV prevalence is tracked (epi trackers start at step 2)
  expect_true("hiv.inf" %in% names(d_sim))
  expect_true(d_sim$hiv.inf[2] > 0)

  # STI tracking columns exist
  expect_true(all(c("gono.inf", "chla.inf", "syph.inf") %in% names(d_sim)))
})

test_that("Reinit from previous simulation works", {
  n_steps <- 5
  control <- control_msm(
    nsteps = n_steps,
    verbose = FALSE
  )

  sim <- netsim(netest, param, init, control)

  control2 <- control_msm(
    start          = n_steps + 1,
    nsteps         = n_steps * 2,
    initialize.FUN = reinit_msm,
    verbose        = FALSE
  )

  sim2 <- netsim(sim, param, init, control2)
  d_sim2 <- as.data.frame(sim2)

  # Reinit simulation completed all steps
  expect_equal(nrow(d_sim2), n_steps * 2)
  expect_true(all(d_sim2$num > 0))
})

test_that("Legacy diag.status attribute is migrated to hiv.dx", {
  # Create a netest that uses the old "diag.status" attribute name
  # (as ARTnet originally provides) instead of "hiv.dx"
  netest_legacy <- netest
  for (net_name in names(netest_legacy)) {
    nw <- netest_legacy[[net_name]]$newnetwork
    # Ensure the network has diag.status and not hiv.dx
    if (!"diag.status" %in% names(nw$attr)) {
      nw$attr[["diag.status"]] <- nw$attr[["hiv.dx"]]
    }
    nw$attr[["hiv.dx"]] <- NULL
    netest_legacy[[net_name]]$newnetwork <- nw
  }

  control <- control_msm(
    nsteps = 5,
    verbose = FALSE
  )

  # This should not error -- migrate_legacy_attrs renames diag.status to hiv.dx
  sim <- netsim(netest_legacy, param, init, control)
  d_sim <- as.data.frame(sim)

  # Verify the simulation produced valid output
  expect_equal(nrow(d_sim), 5)
  expect_true(all(c("num", "hiv.inf") %in% names(d_sim)))

  # Verify HIV-positive individuals were initialized (diag.status data was used)
  # hiv.inf is recorded by prevalence_msm starting at step 2
  expect_true(d_sim$hiv.inf[2] > 0)
})
