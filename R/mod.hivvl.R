#' @title Viral Load Module
#'
#' @description Module function for updating HIV viral load.
#'
#' @inheritParams aging_msm
#'
#' @details
#' HIV viral load varies over time as a function of time since infection and
#' ART history. In the absence of ART, VL rises during the acute rising stage
#' and falls during the acute falling stage, until it reaches a set-point value in
#' chronic stage infection. VL again rises during AIDS stage disease until the
#' point of death.
#'
#' For persons who have ever initated treatment, VL changes depending on current ART use in that time step.
#' Current use is associated with a reduction in VL, with the rates of decline
#' and nadirs dependent on partial or full suppression levels. Current
#' non-adherence is associated with an equal level of increase to VL. All
#' persons who have reached AIDS, regardless of how they arrived, have a similar
#' rate of VL increase.
#'
#' @return
#' This function returns the `dat` object with updated `vl` attribute.
#'
#' @keywords module msm
#'
#' @export
#'
hivvl_msm <- function(dat, at) {
  ## Input
  # Attributes
  hiv.inf.time        <- get_attr(dat, "hiv.inf.time")
  hiv.cuml.time.on.tx <- get_attr(dat, "hiv.cuml.time.on.tx")
  hiv.inf             <- get_attr(dat, "hiv.inf")
  hiv.stage           <- get_attr(dat, "hiv.stage")
  hiv.vl              <- get_attr(dat, "hiv.vl")
  hiv.tx              <- get_attr(dat, "hiv.tx")

  # Parameters
  vl.acute.rise.int    <- get_param(dat, "vl.acute.rise.int")
  vl.acute.peak        <- get_param(dat, "vl.acute.peak")
  vl.acute.fall.int    <- get_param(dat, "vl.acute.fall.int")
  vl.set.point         <- get_param(dat, "vl.set.point")
  vl.aids.onset.int    <- get_param(dat, "vl.aids.onset.int")
  vl.aids.int          <- get_param(dat, "vl.aids.int")
  vl.aids.peak         <- get_param(dat, "vl.aids.peak")
  vl.supp              <- get_param(dat, "vl.supp")
  vl.tx.down.rate      <- get_param(dat, "vl.tx.down.rate")
  vl.tx.aids.down.rate <- get_param(dat, "vl.tx.aids.down.rate")
  vl.tx.up.rate        <- get_param(dat, "vl.tx.up.rate")

  hiv_duration <- at - hiv.inf.time
  vl.aids.rate <- (vl.aids.peak - vl.set.point) / vl.aids.int

  ## Process

  # Pre-compute the tx categories as they are used multiple times
  hiv_ids <- which(hiv.inf == 1L)
  naive_tx_ids <- hiv_ids[hiv.cuml.time.on.tx[hiv_ids] == 0L]
  cur_tx_ids <- hiv_ids[hiv.tx[hiv_ids] == 1L]
  not_tx_ids <- hiv_ids[
    hiv.tx[hiv_ids] == 0L & # not currently on treatment
      hiv.cuml.time.on.tx[hiv_ids] > 0L # but not treatment naive
  ]

  # 1. TX-naive ----------------------------------------------------------------
  # Acute rising
  cur_ids <- naive_tx_ids[hiv.stage[naive_tx_ids] == 1L]
  hiv.vl[cur_ids] <- pmin(
    vl.acute.peak,
    (hiv_duration[cur_ids] / vl.acute.rise.int) * vl.acute.peak
  )

  # Acute falling
  cur_ids <- naive_tx_ids[hiv.stage[naive_tx_ids] == 2L]
  hiv.vl[cur_ids] <- vl.acute.peak +
    (vl.set.point - vl.acute.peak) *
      (hiv_duration[cur_ids] - vl.acute.rise.int) / vl.acute.fall.int

  # Chronic
  cur_ids <- naive_tx_ids[hiv.stage[naive_tx_ids] == 3L]
  hiv.vl[cur_ids] <- vl.set.point

  # AIDS
  cur_ids <- naive_tx_ids[hiv.stage[naive_tx_ids] == 4L]
  hiv.vl[cur_ids] <- pmin(
    vl.aids.peak,
    vl.set.point + (hiv_duration[cur_ids] - vl.aids.onset.int) * vl.aids.rate
  )

  # 2. On tx -------------------------------------------------------------------
  # not AIDS
  cur_ids <- cur_tx_ids[hiv.stage[cur_tx_ids] != 4L]
  hiv.vl[cur_ids] <- pmax(
    vl.supp,
    hiv.vl[cur_ids] - vl.tx.down.rate
  )

  # AIDS
  cur_ids <- cur_tx_ids[hiv.stage[cur_tx_ids] == 4L]
  hiv.vl[cur_ids] <- pmax(
    vl.supp,
    hiv.vl[cur_ids] - vl.tx.aids.down.rate
  )

  # 3 Off tx, not naive --------------------------------------------------------
  # Acute rising
  cur_ids <- not_tx_ids[hiv.stage[not_tx_ids] == 1L]
  hiv.vl[cur_ids] <- pmin(
    (hiv_duration[cur_ids] / vl.acute.rise.int) * vl.acute.peak,
    hiv.vl[cur_ids] + vl.tx.up.rate
  )

  # Acute falling
  cur_ids <- not_tx_ids[hiv.stage[not_tx_ids] == 2L]
  hiv.vl[cur_ids] <- pmin(
    vl.acute.peak +
      (vl.set.point - vl.acute.peak) *
        (hiv_duration[cur_ids] - vl.acute.rise.int) / vl.acute.fall.int,
    hiv.vl[cur_ids] + vl.tx.up.rate
  )

  # Chronic
  cur_ids <- not_tx_ids[hiv.stage[not_tx_ids] == 3L]
  hiv.vl[cur_ids] <- pmin(
    vl.set.point,
    hiv.vl[cur_ids] + vl.tx.up.rate
  )

  # AIDS
  aids_ids <- not_tx_ids[hiv.stage[not_tx_ids] == 4L]
  vl_lt_setpoint <- hiv.vl[aids_ids] < vl.set.point
  # VL below set point
  cur_ids <- aids_ids[vl_lt_setpoint]
  hiv.vl[cur_ids] <- hiv.vl[cur_ids] + vl.tx.up.rate
  # VL at or above set point
  cur_ids <- aids_ids[!vl_lt_setpoint]
  hiv.vl[cur_ids] <- pmin(
    vl.aids.peak,
    hiv.vl[cur_ids] + vl.aids.rate
  )

  # Who is suppressed
  usupp_ids <- hiv_ids[hiv.vl[hiv_ids] > 2.301] # > log10(200)

  ## Output
  # Set Attributes
  dat <- set_attr(dat, "hiv.vl", hiv.vl)
  dat <- set_attr(dat, "hiv.usupp.last", at, posit_ids = usupp_ids)

  return(dat)
}
