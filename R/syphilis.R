#' @title Initialize The Syphilis Epidemic
#'
#' @inheritParams aging_msm
#'
#' @details
#' The Syphilis epidemic is currently initialize within the higher sexual risk
#' group. I.e., the nodes with one offs partners. This is to emulate the fact
#' that syphilis is mostly present in a "core groupe" of highly sexually active
#' individuals.
#'
#' @return
#' Returns the `dat` object after the Syphilis epidemic has been initialized.
#'
syph_init <- function(dat) {
  n_new <- length(get_attr(dat, "active"))
  prev.syph <- get_init(dat, "prev.syph")

  # init syph only on higher risk grps
  high_risk_ids <- which(get_attr(dat, "risk.grp") >= 3L)

  syph_ids <- sample(high_risk_ids, size = round(prev.syph * n_new), FALSE)
  dat <- set_inf_syph_attrs(dat, syph_ids)
  return(dat)
}

#' @title Handles the Transmission of Syphilis
#'
#' @details
#' Within this model, Syphilis is only infectious during the primary and
#' secondary stage (stages number 2 and 3).
#'
#' @inheritParams aging_msm
#'
#' @return
#' Returns the `dat` object with updated attributes for Syphilis infections.
#'
syphilis_transmission <- function(dat) {
  # Setup ----------------------------------------------------------------------
  ## Attributes
  race <- get_attr(dat, "race")
  syph.inf <- get_attr(dat, "syph.inf")
  syph.stage <- get_attr(dat, "syph.stage")

  ## Parameters
  syph.prob <- get_param(dat, "syph.prob")
  syph.cond.eff.or <- get_param(dat, "syph.cond.eff.or")
  cond.fail.or <- get_param(dat, "cond.fail.or")

  # Process --------------------------------------------------------------------

  # Pull act list
  al <- dat[["temp"]][["al"]]
  ## ins variable coding
  # ins = 1 : p1 is insertive partner; ins = 0 : p1 is receptive partner

  # syphilis is  only infectious during the primary & secondary stage
  infectious <- syph.stage == 2L | syph.stage == 3L

  # acts where p1 can transmit to p2
  p1i_acts <- which(infectious[al[, "p1"]])           # p1 is infectious
  p1i_acts <- p1i_acts[syph.inf[al[p1i_acts, "p2"]] == 0L] # p2 not infected
  # acts where p2 can transmit to p1
  p2i_acts <- which(infectious[al[, "p2"]])           # p2 is infectious
  p2i_acts <- p2i_acts[syph.inf[al[p2i_acts, "p1"]] == 0L] # p1 not infected

  # Store the acts so that infection always is from p1 to p2
  all_acts <- c(p1i_acts, p2i_acts)
  elig_acts <- matrix(
    c(
      al[p1i_acts, "p1"], al[p2i_acts, "p2"], # first col: infected partner
      al[p1i_acts, "p2"], al[p2i_acts, "p1"], # second col: susceptible partner
      al[all_acts, "uai"], # third col: condomless act flag
      # 4th column: insertive partner
      ifelse(al[all_acts, "ins"] == 1L, al[all_acts, "p1"], al[all_acts, "p2"])
    ),
    ncol = 4
  )
  colnames(elig_acts) <- c("infectious", "susceptible", "uai", "ins_partner")

  # probability of infection ---------------------------------------------------
  log_odds <- prob_to_log_odds(rep(syph.prob, nrow(elig_acts)))

  # Condom modifier: UAI == 0 -> a condom is used
  cond_acts <- which(elig_acts[, "uai"] == 0L)
  race_ins_partner <- race[elig_acts[cond_acts, "ins_partner"]]
  condom_or <- 1 - (syph.cond.eff.or - cond.fail.or[race_ins_partner])
  log_odds[cond_acts] <- log_odds[cond_acts] + log(condom_or)

  # NOTE: we could add some transmission in the early latent and latent stages.
  # It requires adding the stages 4 and 5 to the `infectious` variables above.
  # And setting an odds ratio for these stages below.

  inf_prob <- log_odds_to_prob(log_odds)

  # Stochastic transmission
  inf_acts <- which(runif(nrow(elig_acts)) < inf_prob)
  new_inf_ids <- elig_acts[inf_acts, "susceptible"]
  new_inf_ids <- unique(new_inf_ids) # deduplicate (multiple acts/partnerships)

  # Output ---------------------------------------------------------------------
  # Update attr
  dat <- set_inf_syph_attrs(dat, new_inf_ids)

  return(dat)
}

#' @title Handles the Natural History of Syphilis
#'
#' @details
#' Syphilis natural history is modeled here in 6 stages:
#' 1. exposed: not infectious, not detectable, no visible symptoms
#' 2. primary: infectious, detectable, possibly visible symptoms
#' 3. secondary: infectious, detectable, possibly visible symptoms
#' 4. early latent: not infectious, detectable, no visible symptoms
#' 5. latent: not infectious, detectable, no visible symptoms
#' 6. tertiary: not infectious, detectable, always visible symptoms
#'
#' The transition from one stage to the next is stochastic with probability
#' derived from the mean interval duration of each stage, in the parameter:
#' `syph.prog.int`
#'
#' Syphilis visible symptoms are only possible during the primary and secondary
#' stage for now. This is governed by the `syph.sympt.prob` parameter vector.
#'
#' Recovery from Syphilis in our model is never spontaneous. It always requires
#' treatment. Upon treatment, the infection immediately stops.
#'
#' NOTE: At this point, there is no protective period after recovery.
#'
#' @inheritParams aging_msm
#'
#' @return
#' Returns the `dat` object with updated attributes for Syphilis infections.
#'
syphilis_progression <- function(dat) {
  # Setup ----------------------------------------------------------------------
  ## Attributes
  syph.inf <- get_attr(dat, "syph.inf") # 1->6: incub then up to tertiary
  syph.stage <- get_attr(dat, "syph.stage") # 1->6: incub then up to tertiary
  syph.sympt <- get_attr(dat, "syph.sympt")
  syph.tx <- get_attr(dat, "syph.tx")
  ## Parameters
  syph.prog.int <- get_param(dat, "syph.prog.int") # mean duration of each stage
  syph.sympt.prob <- get_param(dat, "syph.sympt.prob") # probability of visible symptom at each stage

  # Process --------------------------------------------------------------------

  # Progression to next stage --------------------------------------------------

  # Stochastic Progression
  syph.prog.rate <- 1 / syph.prog.int
  # with prob syph.prog.rate[stage] except for tertiary
  ids_elig <- which(syph.inf == 1L & syph.stage < 6L)
  prog_rate <- syph.prog.rate[syph.stage[ids_elig]]
  prog_ids <- ids_elig[runif(length(ids_elig)) < prog_rate]
  syph.stage[prog_ids] <- syph.stage[prog_ids] + 1L
  prog_stage <- syph.stage[prog_ids]

  # assign visible symptoms
  sympt_prob <- syph.sympt.prob[prog_stage]
  syph.sympt[prog_ids] <- as.integer(runif(length(prog_ids)) < sympt_prob)

  # Syphilis Recovery ----------------------------------------------------
  # through TX
  ids_recov_tx <- which(syph.tx == 1L)
  # NOTE: currently, recovery is only possible via treatment
  ids_recov <- ids_recov_tx

  # Output ---------------------------------------------------------------------

  # Update attr
  dat <- set_attr(dat, "syph.stage", syph.stage)
  dat <- set_attr(dat, "syph.sympt", syph.sympt)
  dat <- set_recov_syph_attrs(dat, ids_recov)

  return(dat)
}

#' @title Handles the Screening for Syphilis
#'
#' @details
#' Screening for Syphilis can occur at every timestep for all
#' nodes not diagnosed with the disease. Different probablity are used for nodes
#' with an HIV positive diagnostic, for nodes on PrEP and for nodes not
#' diagnosed with HIV and not on PrEP.
#'
#' Additionally, the PrEP starters will test on the step they initiate PrEP.
#' (PrEP occurs before STIs)
#'
#' @inheritParams aging_msm
#'
#' @return
#' Returns the `dat` object with updated testing attributes for Syphilis
#'
syphilis_testing <- function(dat) {
  # Setup ----------------------------------------------------------------------
  at <- get_current_timestep(dat)
  ## Attributes
  syph.inf        <- get_attr(dat, "syph.inf")
  syph.dx         <- get_attr(dat, "syph.dx")
  syph.stage      <- get_attr(dat, "syph.stage")
  prep            <- get_attr(dat, "prep")
  prep.start.last <- get_attr(dat, "prep.start.last")
  hiv.dx          <- get_attr(dat, "hiv.dx")
  ## Parameters
  screen.hivneg.rate <- get_param(dat, "syph.screen.hivneg.rate")
  screen.hivpos.rate <- get_param(dat, "syph.screen.hivpos.rate")
  screen.prep.rate   <- get_param(dat, "sti.screen.prep.rate")

  # Process --------------------------------------------------------------------
  screen_ids <- vector(mode = "list", 3)
  names(screen_ids) <- c("nprep", "prep", "hivpos")

  # HIV Negative - not on PrEP
  elig_ids <- which(syph.dx == 0L & hiv.dx == 0L & prep == 0L)
  screen_ids$nprep <- elig_ids[runif(length(elig_ids)) < screen.hivneg.rate]

  # HIV Negative - on PrEP
  elig_ids <- which(syph.dx == 0L & prep == 1L)
  screen_ids$prep <- elig_ids[runif(length(elig_ids)) < screen.prep.rate]
  # unconditionnaly add those who started PrEP this step
  prep_start_ids <- elig_ids[prep.start.last[elig_ids] == at]
  screen_ids$prep <- unique(c(screen_ids$prep, prep_start_ids))

  # HIV Positive
  elig_ids <- which(syph.dx == 0L & hiv.dx == 1L)
  screen_ids$hivpos <- elig_ids[runif(length(elig_ids)) < screen.hivpos.rate]

  ## Outputs -------------------------------------------------------------------
  # Simple combine as they are exclusive
  screen_ids <- unlist(screen_ids)
  # diagnosed are: screened && infected at the correct site
  dx_ids <- screen_ids[syph.inf[screen_ids] == 1L]
  dx_ids <- dx_ids[syph.stage[dx_ids] != 1L] # no dx possible in `exposed`
  dat <- set_attr(dat, "syph.dx", 1L, dx_ids)
  dat <- set_attr(dat, "syph.dx.last", at, dx_ids)

  return(dat)
}

#' @title Handles the Treatment Attribution for Syphilis
#'
#' @details
#' Treatment attribution for Syphilis can happend via two
#' non-exclusive mecanismes.
#'
#' Symptomatic treatment is a recurring process. A symptomatic individual have a
#' weekly probability of getting treated `syph.sympt.tx.prob`.
#'
#' Asymptomatic treatment is a one time process. When a node is diagnosed
#' with Syphilis it is automatically treated. Therefore, upon diagnostic a node
#' is treated on the same step as the testing part happens before treatment.
#'
#' @inheritParams aging_msm
#'
#' @return
#' Returns the `dat` object with updated treatment attributes for Syphilis
#'
syphilis_treatment <- function(dat) {
  # Setup ----------------------------------------------------------------------
  at <- get_current_timestep(dat)
  ## Attributes
  syph.sympt    <- get_attr(dat, "syph.sympt")
  syph.dx.last  <- get_attr(dat, "syph.dx.last")
  race          <- get_attr(dat, "race")
  ## Parameters
  syph.sympt.tx.prob  <- get_param(dat, "syph.sympt.tx.prob")

  # Process --------------------------------------------------------------------

  ## Symptomatic treatment eligible
  elig_ids <- which(syph.sympt == 1L)
  rates <- syph.sympt.tx.prob[race[elig_ids]]
  sympt_tx_ids <- elig_ids[runif(length(elig_ids)) < rates]

  ## Asymptomatic diagnosed this step -> automatic treatment
  dx_ids <- which(syph.dx.last == at)

  ## Combine all of the treated (potential overlap)
  tx_ids <- unique(c(sympt_tx_ids, dx_ids))

  # Output ---------------------------------------------------------------------
  dat <- set_attr(dat, "syph.tx",        1L, tx_ids)
  dat <- set_attr(dat, "syph.dx",        1L, tx_ids)
  dat <- set_attr(dat, "syph.dx.last",   at, tx_ids)

  return(dat)
}

#' Utility to Set The Default Attributes For Newly Syphilis Infected
#'
#' @param ids Positional IDs of the newly infected
#'
#' @inheritParams aging_msm
#'
#' @noRd
set_inf_syph_attrs <- function(dat, ids) {
  at <- get_current_timestep(dat)
  dat <- set_attr(dat, "syph.inf", 1L, ids)
  dat <- set_attr(dat, "syph.inf.last", at, ids)
  inf.count <- get_attr(dat, "syph.inf.count", ids)
  dat <- set_attr(dat, "syph.inf.count", inf.count + 1L, ids)
  dat <- set_attr(dat, "syph.stage", 1L, ids)
  return(dat)
}

#' Utility to Reset The Default Attributes For Newly Syphilis Recovered
#'
#' @param ids Positional IDs of the newly infected
#'
#' @inheritParams aging_msm
#'
#' @noRd
set_recov_syph_attrs <- function(dat, ids) {
  dat <- set_attr(dat, "syph.inf", 0L, ids)
  dat <- set_attr(dat, "syph.sympt", 0L, ids)
  dat <- set_attr(dat, "syph.dx", 0L, ids)
  dat <- set_attr(dat, "syph.tx", 0L, ids)
  dat <- set_attr(dat, "syph.stage", 0L, ids)
  return(dat)
}
