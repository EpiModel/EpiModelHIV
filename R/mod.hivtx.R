
#' @title Treatment Module
#'
#' @description Module function for antiretroviral treatment initiation and
#'              adherence over time.
#'
#' @inheritParams aging_msm
#'
#' @details
#' This module initiates ART for treatment naive persons, and then cycles them
#' on and off treatment conditional on empirical race-specific adherence rates.
#' ART initiation, non-adherence, and restarting are all stochastically
#' simulated based on binomial statistical models.
#'
#' @return
#' This function returns the `dat` object with updated `hiv.tx`,
#' `hiv.cuml.time.on.tx`, `hiv.cuml.time.off.tx` attributes.
#'
#' @export
#'
hivtx_msm <- function(dat, at) {

  ## Input
  # Attributes
  race                 <- get_attr(dat, "race")
  age                  <- get_attr(dat, "age")
  hiv.tx               <- get_attr(dat, "hiv.tx")
  hiv.dx               <- get_attr(dat, "hiv.dx")
  hiv.cuml.time.on.tx  <- get_attr(dat, "hiv.cuml.time.on.tx")
  hc.stigma            <- get_attr(dat, "hc.stigma")

  # Parameters
  tx.init.rate        <- get_param(dat, "tx.init.rate")
  tx.halt.rate        <- get_param(dat, "tx.halt.rate")
  tx.reinit.rate      <- get_param(dat, "tx.reinit.rate")
  hc.stigma.link.rr   <- get_param(dat, "hc.stigma.link.rr")
  hc.stigma.halt.hr   <- get_param(dat, "hc.stigma.halt.hr")
  intv.start          <- get_param(dat, "intv.start")
  intv.link.mult      <- get_param(dat, "intv.link.mult")
  intv.retain.mult    <- get_param(dat, "intv.retain.mult")
  intv.target         <- get_param(dat, "intv.target")
  intv.counterfactual <- get_param(dat, "intv.counterfactual")

  ## Process
  dx_ids <- which(hiv.dx == 1L)

  ## Initiation
  init_elig_ids <- dx_ids[hiv.cuml.time.on.tx[dx_ids] == 0L]
  rates_init <- tx.init.rate[race[init_elig_ids]]

  # Stigma adjustment: uniform RR on ART initiation
  stigma_applies_init <- hc.stigma[init_elig_ids] == 1
  if (intv.counterfactual > 0 && at >= intv.start) {
    cf_applies <- get_intv_applies(
      intv.counterfactual, race[init_elig_ids], age[init_elig_ids],
      hc.stigma[init_elig_ids]
    )
    stigma_applies_init <- stigma_applies_init & !cf_applies
  }
  rates_init <- rates_init *
    ifelse(stigma_applies_init, hc.stigma.link.rr, 1)

  # Intervention linkage scale-up
  if (at >= intv.start && intv.link.mult != 1) {
    screen_pos <- get_attr(dat, "intv.screen.positive")
    intv_applies <- get_intv_applies(
      intv.target, race[init_elig_ids], age[init_elig_ids],
      hc.stigma[init_elig_ids],
      screen_positive = screen_pos[init_elig_ids]
    )
    rates_init <- rates_init * ifelse(intv_applies, intv.link.mult, 1)
    rates_init <- pmin(rates_init, 1)
  }

  init_ids <- init_elig_ids[runif(length(init_elig_ids)) < rates_init]

  ## Halting
  halt_elig_ids <- dx_ids[hiv.tx[dx_ids] == 1L]
  rates_halt <- tx.halt.rate[race[halt_elig_ids]]

  # Stigma adjustment: HR on ART discontinuation
  stigma_applies_halt <- hc.stigma[halt_elig_ids] == 1
  if (intv.counterfactual > 0 && at >= intv.start) {
    cf_applies <- get_intv_applies(
      intv.counterfactual, race[halt_elig_ids], age[halt_elig_ids],
      hc.stigma[halt_elig_ids]
    )
    stigma_applies_halt <- stigma_applies_halt & !cf_applies
  }
  rates_halt <- rates_halt *
    ifelse(stigma_applies_halt, hc.stigma.halt.hr, 1)

  # Intervention retention scale-up (divide halt rate)
  if (at >= intv.start && intv.retain.mult != 1) {
    screen_pos <- get_attr(dat, "intv.screen.positive")
    intv_applies <- get_intv_applies(
      intv.target, race[halt_elig_ids], age[halt_elig_ids],
      hc.stigma[halt_elig_ids],
      screen_positive = screen_pos[halt_elig_ids]
    )
    rates_halt <- rates_halt / ifelse(intv_applies, intv.retain.mult, 1)
  }

  halt_ids <- halt_elig_ids[runif(length(halt_elig_ids)) < rates_halt]

  ## Restarting
  reinit_elig_ids <- dx_ids[hiv.cuml.time.on.tx[dx_ids] > 0L]
  rates_reinit <- tx.reinit.rate[race[reinit_elig_ids]]
  reinit_ids <- reinit_elig_ids[runif(length(reinit_elig_ids)) < rates_reinit]

  ## Update Attributes
  dat <- set_start_hiv_tx_attrs(dat, init_ids)
  dat <- set_stop_hiv_tx_attrs(dat, halt_ids)
  dat <- set_restart_hiv_tx_attrs(dat, reinit_ids)

  return(dat)
}

set_start_hiv_tx_attrs <- function(dat, ids) {
  dat <- set_attr(dat, "hiv.tx", 1L, posit_ids = ids)
  return(dat)
}

set_restart_hiv_tx_attrs <- function(dat, ids) {
  dat <- set_attr(dat, "hiv.tx", 1L, posit_ids = ids)
  return(dat)
}

set_stop_hiv_tx_attrs <- function(dat, ids) {
  dat <- set_attr(dat, "hiv.tx", 0L, posit_ids = ids)
  return(dat)
}
