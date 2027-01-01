
#' @title PrEP Module
#'
#' @description Module function for implementation and uptake of pre-exposure
#'              prophylaxis (PrEP) to prevent HIV infection.
#'
#' @inheritParams aging_msm
#'
#' @export
#'
prep_msm <- function(dat, at) {
  dat <- prep_indications(dat)
  dat <- prep_stop(dat)
  dat <- prep_start(dat)
  return(dat)
}

prep_start <- function(dat) {
  # Attributes
  race       <- get_attr(dat, "race")
  prep.indic <- get_attr(dat, "prep.indic")
  prep       <- get_attr(dat, "prep")
  # Parameters
  prep.start.rate <- get_param(dat, "prep.start.rate")

  elig_ids <- which(prep.indic == 1L & prep == 0L)
  rates <- prep.start.rate[race[elig_ids]]
  start_ids <- elig_ids[runif(length(elig_ids)) < rates]

  # Output
  dat <- set_start_prep_attrs(dat, start_ids)
  return(dat)
}

prep_stop <- function(dat) {
  at <- get_current_timestep(dat)
  # Attributes
  race           <- get_attr(dat, "race")
  prep.indic     <- get_attr(dat, "prep.indic")
  prep           <- get_attr(dat, "prep")
  prep.risk.last <- get_attr(dat, "prep.risk.last")
  # Parameters
  prep.risk.reassess.int <- get_param(dat, "prep.risk.reassess.int")
  prep.discont.int       <- get_param(dat, "prep.discont.int")
  discont_rate      <- 1 - 2^(-1 / prep.discont.int)

  prep_ids <- which(prep == 1L)
  # Indication lapse - is only checked every `prep.risk.reassess.int`
  risk_assess_ids <- prep_ids[
    at - prep.risk.last[prep_ids] >= prep.risk.reassess.int
  ]
  stop_elig_ids <- risk_assess_ids[prep.indic[risk_assess_ids] == 0L]

  # Random Discontinuation
  elig_ids <- setdiff(prep_ids, stop_elig_ids)
  rates <- discont_rate[race[elig_ids]]
  stop_rand_ids <- elig_ids[runif(length(elig_ids)) < rates]

  # Combine - they are exclusives
  stop_ids <- c(stop_elig_ids, stop_rand_ids)

  # Output
  dat <- set_attr(dat, "prep.risk.last", at, posit_ids = risk_assess_ids)
  dat <- set_stop_prep_attrs(dat, stop_ids)
  return(dat)
}

# Indications:
# - any sex 6 month + >=1 HIV+ non UVL partner
# - any sex 6 month + any STI
# - any UAI 6 month + >=1 unknown hiv.inf partner
#
# Should we deal with unkown?
# Should we deal with PrEP outside of these "hard" indications?
#     "Discuss PrEP, prescribe if resquested"
prep_indications <- function(dat) {
  # Attributes
  hiv.dx               <- get_attr(dat, "hiv.dx")
  hiv.test.last        <- get_attr(dat, "hiv.test.last")
  syph.dx.last         <- get_attr(dat, "syph.dx.last")
  gono.dx.last         <- get_attr(dat, "gono.dx.last")
  chla.dx.last         <- get_attr(dat, "chla.dx.last")
  prep.indic           <- get_attr(dat, "prep.indic")
  act.last             <- get_attr(dat, "act.last")
  uai.last             <- get_attr(dat, "uai.last")
  usupp.partner.last   <- get_attr(dat, "usupp.partner.last")
  unknown.partner.last <- get_attr(dat, "unknown.partner.last")
  hiv.usupp.last       <- get_attr(dat, "hiv.usupp.last")

  # Params
  at <- get_current_timestep(dat)
  # 6 months in time steps
  d6m <- as.integer((364 / 2) / get_param(dat, "time.unit"))

  # Act List
  # columns: p1, p2, ptype, uai, pid
  al <- unique(dat$temp$al[, c("p1", "p2", "uai")])

  # Compute last acts and last unprotected act
  any_act_ids <- unique(c(al[, c("p1", "p2")]))
  any_uai_ids <- unique(c(al[al[, "uai"] == 1L, c("p1", "p2")]))
  act.last[any_act_ids] <- at
  uai.last[any_uai_ids] <- at

  # any partner HIV+ not suppressed past 6 months?
  usupp_6m <- hiv.dx == 1L & at - hiv.usupp.last <= d6m
  usupp_6m_part_ids <- unique(c(
    al[, "p1"][usupp_6m[al[, "p2"]]], # p1 whose p2 are `usupp_6m`
    al[, "p2"][usupp_6m[al[, "p1"]]]  # p2 whose p1 are `usupp_6m`
  ))
  usupp.partner.last[usupp_6m_part_ids] <- at

  # any partner of unknown HIV hiv.inf? (hiv.test.last > 6 month)
  unknown <- hiv.dx == 0L & at - hiv.test.last > d6m
  unknown_parts_ids <- unique(c(
    al[, "p1"][unknown[al[, "p2"]]],
    al[, "p2"][unknown[al[, "p1"]]]
  ))
  unknown.partner.last[unknown_parts_ids] <- at

  # any STI diag in past 6 month
  sti_diag_6m <-
    at - syph.dx.last <= d6m |
    at - gono.dx.last <= d6m |
    at - chla.dx.last <= d6m

  # Finally calc the actual PrEP eligibility
  # nolint start
  prep.indic <- hiv.dx == 0L & (
    at - uai.last <= d6m & at - unknown.partner.last <= d6m |
    at - act.last <= d6m & (sti_diag_6m | at - usupp.partner.last <= d6m))

  # nolint end

  # Output
  dat <- set_attr(dat, "act.last", act.last)
  dat <- set_attr(dat, "uai.last", uai.last)
  dat <- set_attr(dat, "usupp.partner.last", usupp.partner.last)
  dat <- set_attr(dat, "unknown.partner.last", unknown.partner.last)
  dat <- set_attr(dat, "prep.indic", as.integer(prep.indic))

  return(dat)
}

set_start_prep_attrs <- function(dat, ids) {
  at <- get_current_timestep(dat)
  dat <- set_attr(dat, "prep.start.last", at, posit_ids = ids)
  dat <- set_attr(dat, "prep.risk.last", at, posit_ids = ids)
  dat <- set_attr(dat, "prep", 1L, posit_ids = ids)
  counter <- get_attr(dat, "prep.start.count", posit_ids = ids)
  dat <- set_attr(dat, "prep.start.count", counter + 1L, posit_ids = ids)

  return(dat)
}

set_stop_prep_attrs <- function(dat, ids) {
  dat <- set_attr(dat, "prep", 0L, posit_ids = ids)
  dat <- set_attr(dat, "prep.risk.last", -1e8L, posit_ids = ids)
  dat <- set_attr(dat, "prep.start.last", -1e8L, posit_ids = ids)
  return(dat)
}
