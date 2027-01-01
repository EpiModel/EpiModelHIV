#' @title HIV Testing Module
#'
#' @description Module function for HIV diagnostic testing of infected persons.
#'
#' @inheritParams aging_msm
#'
#' @details
#' This testing module supports memoryless HIV testing for stochastic and geometrically-distributed
#' waiting times to test (constant hazard).
#'
#' @return
#' This function returns the `dat` object with updated `hiv.test.last`, `hiv.dx` and
#' `hiv.dx.time` attributes.
#'
#' @export
#'
hivtest_msm <- function(dat, at) {
  ## Inputs
  # Attributes
  race            <- get_attr(dat, "race")
  age             <- get_attr(dat, "age")
  hiv.inf         <- get_attr(dat, "hiv.inf")
  hiv.inf.time    <- get_attr(dat, "hiv.inf.time")
  hiv.test.last   <- get_attr(dat, "hiv.test.last")
  hiv.dx          <- get_attr(dat, "hiv.dx")
  prep            <- get_attr(dat, "prep")
  prep.start.last <- get_attr(dat, "prep.start.last")
  hc.stigma       <- get_attr(dat, "hc.stigma")

  # Parameters
  hiv.test.rate        <- get_param(dat, "hiv.test.rate")
  test.window.int      <- get_param(dat, "test.window.int")
  prep.tst.int         <- get_param(dat, "prep.tst.int")
  hc.stigma.screen.rr  <- get_param(dat, "hc.stigma.screen.rr")
  intv.start           <- get_param(dat, "intv.start")
  intv.screen.mult     <- get_param(dat, "intv.screen.mult")
  intv.target          <- get_param(dat, "intv.target")
  intv.counterfactual  <- get_param(dat, "intv.counterfactual")

  ## Process
  # Time since last negative test
  time_since_test <- at - hiv.test.last
  no_dx_ids <- which(hiv.dx == 0L)

  # General interval testing
  elig_ids <- no_dx_ids[prep[no_dx_ids] == 0L]
  # Interval testing rates by race
  rates <- hiv.test.rate[race[elig_ids]]

  # Stigma adjustment: race x age-specific RR for agents with hc.stigma == 1
  age_bin <- ifelse(age[elig_ids] < 35, 1, 2)
  stigma_idx <- (race[elig_ids] - 1) * 2 + age_bin
  stigma_applies <- hc.stigma[elig_ids] == 1

  # Counterfactual: disable stigma effect for targeted agents
  if (intv.counterfactual > 0 && at >= intv.start) {
    cf_applies <- get_intv_applies(
      intv.counterfactual, race[elig_ids], age[elig_ids],
      hc.stigma[elig_ids]
    )
    stigma_applies <- stigma_applies & !cf_applies
  }

  rates <- rates * ifelse(stigma_applies,
                          hc.stigma.screen.rr[stigma_idx], 1)

  # Intervention screening scale-up
  if (at >= intv.start && intv.screen.mult != 1) {
    screen_pos <- get_attr(dat, "intv.screen.positive")
    intv_applies <- get_intv_applies(
      intv.target, race[elig_ids], age[elig_ids], hc.stigma[elig_ids],
      screen_positive = screen_pos[elig_ids]
    )
    rates <- rates * ifelse(intv_applies, intv.screen.mult, 1)
    rates <- pmin(rates, 1)
  }

  gen_test_ids <- elig_ids[runif(length(elig_ids)) < rates]

  # PrEP testing
  elig_ids <- no_dx_ids[prep[no_dx_ids] == 1L]
  prep_test_ids <- elig_ids[
    prep.start.last[elig_ids] == at | # started PrEP this time step
      time_since_test[elig_ids] >= prep.tst.int # last test in the past
  ]

  test_all_ids <- c(gen_test_ids, prep_test_ids)

  # Which tests are positive? (infected more than `test.window.int` steps ago)
  test_pos_ids <- test_all_ids[
    hiv.inf[test_all_ids] == 1L &
      hiv.inf.time[test_all_ids] <= at - test.window.int
  ]
  test_neg_ids <- setdiff(test_all_ids, test_pos_ids)

  ## Output
  dat <- set_pos_hiv_test_attrs(dat, test_pos_ids)
  dat <- set_neg_hiv_test_attrs(dat, test_neg_ids)

  return(dat)
}

set_pos_hiv_test_attrs <- function(dat, ids) {
  at <- get_current_timestep(dat)
  dat <- set_attr(dat, "hiv.dx", 1L, posit_ids = ids)
  dat <- set_attr(dat, "hiv.dx.time", at, posit_ids = ids)
  new_hiv.dx.stage <- get_attr(dat, "hiv.stage", posit_ids = ids)
  dat <- set_attr(dat, "hiv.dx.stage", new_hiv.dx.stage, posit_ids = ids)

  # Stop PrEP if diagnosed with HIV
  prep_ids <- ids[get_attr(dat, "prep", posit_ids = ids) == 1L]
  dat <- set_stop_prep_attrs(dat, prep_ids)

  return(dat)
}

set_neg_hiv_test_attrs <- function(dat, ids) {
  at <- get_current_timestep(dat)
  dat <- set_attr(dat, "hiv.test.last", at, posit_ids = ids)
  return(dat)
}
