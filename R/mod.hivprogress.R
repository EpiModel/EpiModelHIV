#' @title Disease Progression Module
#'
#' @description Module function for HIV disease progression through acute, chronic, and AIDS stages.
#'
#' @inheritParams aging_msm
#'
#' @details
#' HIV disease is divided into four stages: acute rising, acute falling, chronic, and AIDS. Acute
#' rising is the time from infection to peak viremia, while acute falling is the time from peak
#' viremia to chronic stage infection with an established set-point HIV viral load.
#'
#' The time spent in chronic stage infection, and thus the time from infection to AIDS, depends on
#' ART history. For ART-naive persons, time to AIDS is established by the `vl.aids.onset` parameter.
#' For persons ever on ART, time to AIDS depends on whether the
#' cumulative time off treatment exceeds a time threshold specified in the `max.time.off.tx.int`
#' parameter.
#'
#' @return
#' This function returns the `dat` object after updating the disease stage of infected individuals.
#'
#' @export
#'
hivprogress_msm <- function(dat, at) {
  dat <- update_time_treatment(dat)

  ## Input
  # Attributes
  hiv.inf         <- get_attr(dat, "hiv.inf")
  hiv.stage       <- get_attr(dat, "hiv.stage")
  duration.on.tx  <- get_attr(dat, "hiv.cuml.time.on.tx")
  duration.off.tx <- get_attr(dat, "hiv.cuml.time.off.tx")
  hiv.inf.time    <- get_attr(dat, "hiv.inf.time")

  # Parameters
  vl.acute.rise.int   <- get_param(dat, "vl.acute.rise.int")
  vl.acute.fall.int   <- get_param(dat, "vl.acute.fall.int")
  vl.aids.onset.int   <- get_param(dat, "vl.aids.onset.int")
  max.time.off.tx.int <- get_param(dat, "max.time.off.tx.int")

  ## Process
  hiv_ids <- which(hiv.inf == 1L)

  # Transition hiv.stage for actute (1 and 2) after their respective intervals
  acute_ids <- hiv_ids[hiv.stage[hiv_ids] < 3L]
  # duration of stage 1 and 2
  acute_ints <- c(vl.acute.rise.int, vl.acute.rise.int + vl.acute.fall.int)
  acute_dur <- at - hiv.inf.time[acute_ids]
  progress_ids <- acute_ids[acute_dur > acute_ints[hiv.stage[acute_ids]]]
  hiv.stage[progress_ids] <- hiv.stage[progress_ids] + 1L

  # Transition hiv.stage to AIDS -----------------------------------------------
  # Pick the non aids HIV+ IDs and compute the logical vector of treatment naive
  naids_ids <- hiv_ids[hiv.stage[hiv_ids] != 4L]
  tx_naive <- duration.on.tx[naids_ids] == 0L
  # non AIDS, never treated
  elig_ids <- naids_ids[tx_naive]
  naids_dur <- at - hiv.inf.time[elig_ids]
  aids_tx_naive_ids <- elig_ids[naids_dur >= vl.aids.onset.int]
  # non AIDS, any treatment
  elig_ids <- naids_ids[!tx_naive]
  aids_tx_ids <- elig_ids[duration.off.tx[elig_ids] >= max.time.off.tx.int]

  aids_ids <- c(aids_tx_naive_ids, aids_tx_ids)
  hiv.stage[aids_ids] <- 4L

  ## Output
  # Set Attributes
  dat <- set_attr(dat, "hiv.stage", hiv.stage)

  return(dat)
}

update_time_treatment <- function(dat) {
  hiv.cuml.time.on.tx <- get_attr(dat, "hiv.cuml.time.on.tx")
  hiv.cuml.time.off.tx <- get_attr(dat, "hiv.cuml.time.off.tx")
  hiv.inf <- get_attr(dat, "hiv.inf")
  hiv.tx <- get_attr(dat, "hiv.tx")

  inf_ids <- which(hiv.inf == 1L)
  treated_ids <- inf_ids[hiv.tx[inf_ids] == 1L]
  hiv.cuml.time.on.tx[treated_ids] <- hiv.cuml.time.on.tx[treated_ids] + 1L

  untreated_ids <- inf_ids[hiv.tx[inf_ids] == 0L]
  hiv.cuml.time.off.tx[untreated_ids] <-
    hiv.cuml.time.off.tx[untreated_ids] + 1L

  dat <- set_attr(dat, "hiv.cuml.time.on.tx", hiv.cuml.time.on.tx)
  dat <- set_attr(dat, "hiv.cuml.time.off.tx", hiv.cuml.time.off.tx)

  return(dat)
}
