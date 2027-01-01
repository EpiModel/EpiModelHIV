
#' @title Aging Module
#'
#' @description Module for aging over time for active nodes in the population.
#'
#' @param dat Main data object of class `netsim_dat` containing networks,
#'            individual-level attributes, and summary statistics.
#' @param at Current time step.
#'
#' @return
#' This function returns `dat` after updating the nodal attributes `age`,
#' `sqrt.age`, `age.grp`, and (when agents cross age 35) `hc.stigma`.
#'
#' @export
#'
aging_msm <- function(dat, at) {

  ## Input
  # Attributes
  age     <- get_attr(dat, "age")
  age.grp <- get_attr(dat, "age.grp")

  # Parameters
  time.unit <- get_param(dat, "time.unit")

  ## Process

  age <- age + time.unit / 364

  # Healthcare stigma transition at age 35
  # Agents with hc.stigma = 1 who just crossed the 35-year threshold may

  # lose stigma, so that race-specific 35+ prevalence targets are maintained.
  age_prev <- age - time.unit / 364
  turned_35 <- which(age_prev < 35 & age >= 35)

  n_stigma_trans <- 0L
  if (length(turned_35) > 0L) {
    hc_stigma <- get_attr(dat, "hc.stigma")
    elig_ids <- turned_35[hc_stigma[turned_35] == 1L]

    if (length(elig_ids) > 0L) {
      race <- get_attr(dat, "race")
      hc_stigma_prev <- get_param(dat, "hc.stigma.prev")

      race_elig <- race[elig_ids]
      idx_under35 <- (race_elig - 1L) * 2L + 1L
      idx_35plus  <- (race_elig - 1L) * 2L + 2L
      p_lose <- 1 - hc_stigma_prev[idx_35plus] / hc_stigma_prev[idx_under35]

      loses_stigma <- runif(length(elig_ids)) < p_lose
      trans_ids <- elig_ids[loses_stigma]

      if (length(trans_ids) > 0L) {
        dat <- set_attr(dat, "hc.stigma", 0L, posit_ids = trans_ids)
        n_stigma_trans <- length(trans_ids)
      }
    }
  }

  netstats <- get_param(dat, "netstats")
  age.breaks <- netstats[["demog"]][["age.breaks"]]
  age.grp <- cut(
    age,
    age.breaks,
    labels = FALSE,
    right = FALSE
  )

  ## Output
  # Set Attributes
  dat <- set_attr(dat, "age.grp", age.grp)
  dat <- set_attr(dat, "age", age)
  dat <- set_epi(dat, "stigma.trans", at, n_stigma_trans)

  return(dat)
}
