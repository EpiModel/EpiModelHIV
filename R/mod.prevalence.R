#' @title Prevalence Calculations within Time Steps
#'
#' @description This module calculates demographic, transmission, and clinical
#'              statistics at each time step within the simulation.
#'
#' @inheritParams aging_msm
#'
#' @details
#' Summary statistic calculations are of two broad forms: prevalence and
#' incidence. This function establishes the summary statistic vectors for both
#' prevalence and incidence at time 1, and then calculates the prevalence
#' statistics for times 2 onward. Incidence statistics (e.g., number of new
#' infections or deaths) are calculated within the modules as they depend on
#' vectors that are not stored external to the module.
#'
#' @return
#' This function returns the `dat` object with an updated summary of current
#' attributes stored in `dat$epi`.
#'
#' @keywords module msm
#'
#' @export
#'
prevalence_msm <- function(dat, at) {

  dat <- race_stratified_epis(dat)
  dat <- global_epis(dat)
  dat <- stigma_epis(dat)

  return(dat)
}

race_stratified_epis <- function(dat) {
  at <- get_current_timestep(dat)
  # Compute the ids of each `race` once
  race <- get_attr(dat, "race")
  race_ids <- split(seq_along(race), race)
  race_prefix <- c(".B", ".H", ".W", "")
  # Make a `data.frame` of attributes used for `epi`s
  d_attrs <- get_attr_list(
    dat,
    c(
      "entrTime",
      "hiv.inf", "hiv.inf.time", "hiv.vl", "hiv.dx", "hiv.tx",
      "prep", "prep.indic", "prep.start.last"
    )
  ) |>
    as.data.frame()

  # Calculate the `epi`s on the `data.frame` that is subseted to contain only
  # the relevant race
  for (subs_pos in seq_along(race_prefix)) {
    if (race_prefix[subs_pos] == "") {
      # empty prefix is the full population
      d <- d_attrs
    } else {
      d <- d_attrs[race_ids[[subs_pos]], , drop = FALSE]
    }
    # Store the `epi`s in a list
    epi_ls <- list()

    # Demography
    epi_ls[["num"]] <- nrow(d)
    epi_ls[["arrivals"]] <- sum(d$entrTime == at)
    # HIV
    hiv_ids <- which(d$hiv.inf == 1L)
    epi_ls[["hiv.inf"]] <- length(hiv_ids)
    epi_ls[["hiv.incid"]] <- sum(d$hiv.inf.time[hiv_ids] == at)
    epi_ls[["hiv.dx"]] <- sum(d$hiv.dx[hiv_ids] == 1L)
    epi_ls[["hiv.tx"]] <- sum(d$hiv.tx[hiv_ids] == 1L)
    epi_ls[["hiv.supp"]] <- sum(d$hiv.vl[hiv_ids] < 2.301)
    # PrEP
    prep_ids <- which(d$prep == 1L)
    epi_ls[["prep"]] <- length(prep_ids)
    epi_ls[["prep.incid"]] <- sum(d$prep.start.last[prep_ids] == at)
    epi_ls[["prep.indic"]] <- sum(d$prep.indic == 1L)

    # Write the `epi`s to `dat`
    for (i in seq_along(epi_ls)) {
      epi_name <- paste0(names(epi_ls)[i], race_prefix[subs_pos])
      epi_val <- epi_ls[[i]]
      dat <- set_epi(dat, epi_name, at, epi_val)
    }
  }

  return(dat)
}

global_epis <- function(dat) {
  at <- get_current_timestep(dat)
  # Make a `data.frame` of attributes used for `epi`s
  d <- get_attr_list(
    dat,
    c(
      "gono.rect", "gono.rect.inf.last", "gono.uret", "gono.uret.inf.last",
      "gono.dx", "gono.tx",
      "chla.rect", "chla.rect.inf.last", "chla.uret", "chla.uret.inf.last",
      "chla.dx", "chla.tx",
      "syph.inf", "syph.inf.last", "syph.dx", "syph.tx"
    )
  ) |>
    as.data.frame()
  # Store the `epi`s in a list
  epi_ls <- list()

  # Gonorrhea and Chlamydia
  for (sti in c("gono", "chla")) {
    # uretral inf + incid
    uret_ids <- which(d[[paste0(sti, ".uret")]] == 1L)
    epi_ls[[paste0(sti, ".uret.inf")]] <- length(uret_ids)
    epi_ls[[paste0(sti, ".uret.incid")]] <- sum(
      d[[paste0(sti, ".uret.inf.last")]][uret_ids] == at
    )
    # rectal inf + incid
    rect_ids <- which(d[[paste0(sti, ".rect")]] == 1L)
    epi_ls[[paste0(sti, ".rect.inf")]] <- length(rect_ids)
    epi_ls[[paste0(sti, ".rect.incid")]] <- sum(
      d[[paste0(sti, ".rect.inf.last")]][rect_ids] == at
    )
    # global inf + incid
    sti_ids <- union(rect_ids, uret_ids)
    epi_ls[[paste0(sti, ".inf")]] <- length(sti_ids)
    epi_ls[[paste0(sti, ".incid")]] <- sum(
      d[[paste0(sti, ".rect.inf.last")]][sti_ids] == at |
        d[[paste0(sti, ".uret.inf.last")]][sti_ids] == at
    )
  }
  # Syphilis
  syph_ids <- which(d$syph.inf == 1L)
  epi_ls[["syph.inf"]] <- length(syph_ids)
  epi_ls[["syph.incid"]] <- sum(d$syph.inf.last[syph_ids] == at)

  # Write the `epi`s to `dat`
  for (i in seq_along(epi_ls)) {
    epi_name <- names(epi_ls)[i]
    epi_val <- epi_ls[[i]]
    dat <- set_epi(dat, epi_name, at, epi_val)
  }

  return(dat)
}

stigma_epis <- function(dat) {
  at <- get_current_timestep(dat)

  # Attributes
  race         <- get_attr(dat, "race")
  age          <- get_attr(dat, "age")
  hc.stigma    <- get_attr(dat, "hc.stigma")
  hiv.inf      <- get_attr(dat, "hiv.inf")
  hiv.inf.time <- get_attr(dat, "hiv.inf.time")
  hiv.dx       <- get_attr(dat, "hiv.dx")
  hiv.tx       <- get_attr(dat, "hiv.tx")
  hiv.vl       <- get_attr(dat, "hiv.vl")

  # Subgroup flags
  is_hss   <- hc.stigma == 1L
  is_ybmsm <- race == 1L & age < 35
  is_ymsm  <- age < 35

  # Subgroup population sizes
  num_hss       <- sum(is_hss)
  num_ybmsm     <- sum(is_ybmsm)
  num_ymsm      <- sum(is_ymsm)
  num_ybmsm_hss <- sum(is_ybmsm & is_hss)

  dat <- set_epi(dat, "num.hss", at, num_hss)
  dat <- set_epi(dat, "num.ybmsm", at, num_ybmsm)
  dat <- set_epi(dat, "num.ymsm", at, num_ymsm)
  dat <- set_epi(dat, "num.ybmsm.hss", at, num_ybmsm_hss)

  # HIV prevalence by subgroup
  hiv_pos <- hiv.inf == 1L
  dat <- set_epi(dat, "i.prev.hss", at,
                 sum(is_hss & hiv_pos) / num_hss)
  dat <- set_epi(dat, "i.prev.ybmsm", at,
                 sum(is_ybmsm & hiv_pos) / num_ybmsm)
  dat <- set_epi(dat, "i.prev.ymsm", at,
                 sum(is_ymsm & hiv_pos) / num_ymsm)
  dat <- set_epi(dat, "i.prev.ybmsm.hss", at,
                 sum(is_ybmsm & is_hss & hiv_pos) / num_ybmsm_hss)

  # Diagnosed prevalence by subgroup
  hiv_dx <- hiv.dx == 1L
  dat <- set_epi(dat, "i.prev.dx.hss", at,
                 sum(is_hss & hiv_dx) / num_hss)
  dat <- set_epi(dat, "i.prev.dx.ybmsm", at,
                 sum(is_ybmsm & hiv_dx) / num_ybmsm)
  dat <- set_epi(dat, "i.prev.dx.ymsm", at,
                 sum(is_ymsm & hiv_dx) / num_ymsm)
  dat <- set_epi(dat, "i.prev.dx.ybmsm.hss", at,
                 sum(is_ybmsm & is_hss & hiv_dx) / num_ybmsm_hss)

  # Care cascade by subgroup (among HIV+)
  hiv_on_tx <- hiv.tx == 1L
  vl_supp   <- hiv_on_tx & hiv.vl < 2.301

  # Overall care cascade
  n_pos <- sum(hiv_pos)
  dat <- set_epi(dat, "cc.dx", at, sum(hiv_pos & hiv_dx) / n_pos)
  dat <- set_epi(dat, "cc.art", at, sum(hiv_pos & hiv_on_tx) / n_pos)
  dat <- set_epi(dat, "cc.vs", at, sum(hiv_pos & vl_supp) / n_pos)

  # HSS care cascade
  n_pos_hss <- sum(hiv_pos & is_hss)
  dat <- set_epi(dat, "cc.dx.hss", at,
                 sum(hiv_pos & is_hss & hiv_dx) / n_pos_hss)
  dat <- set_epi(dat, "cc.art.hss", at,
                 sum(hiv_pos & is_hss & hiv_on_tx) / n_pos_hss)
  dat <- set_epi(dat, "cc.vs.hss", at,
                 sum(hiv_pos & is_hss & vl_supp) / n_pos_hss)

  # YBMSM care cascade
  n_pos_ybmsm <- sum(hiv_pos & is_ybmsm)
  dat <- set_epi(dat, "cc.dx.ybmsm", at,
                 sum(hiv_pos & is_ybmsm & hiv_dx) / n_pos_ybmsm)
  dat <- set_epi(dat, "cc.art.ybmsm", at,
                 sum(hiv_pos & is_ybmsm & hiv_on_tx) / n_pos_ybmsm)
  dat <- set_epi(dat, "cc.vs.ybmsm", at,
                 sum(hiv_pos & is_ybmsm & vl_supp) / n_pos_ybmsm)

  # YMSM care cascade
  n_pos_ymsm <- sum(hiv_pos & is_ymsm)
  dat <- set_epi(dat, "cc.dx.ymsm", at,
                 sum(hiv_pos & is_ymsm & hiv_dx) / n_pos_ymsm)
  dat <- set_epi(dat, "cc.art.ymsm", at,
                 sum(hiv_pos & is_ymsm & hiv_on_tx) / n_pos_ymsm)
  dat <- set_epi(dat, "cc.vs.ymsm", at,
                 sum(hiv_pos & is_ymsm & vl_supp) / n_pos_ymsm)

  # YBMSM + HSS care cascade
  n_pos_ybmsm_hss <- sum(hiv_pos & is_ybmsm & is_hss)
  dat <- set_epi(dat, "cc.dx.ybmsm.hss", at,
                 sum(hiv_pos & is_ybmsm & is_hss & hiv_dx) / n_pos_ybmsm_hss)
  dat <- set_epi(dat, "cc.art.ybmsm.hss", at,
                 sum(hiv_pos & is_ybmsm & is_hss & hiv_on_tx) / n_pos_ybmsm_hss)
  dat <- set_epi(dat, "cc.vs.ybmsm.hss", at,
                 sum(hiv_pos & is_ybmsm & is_hss & vl_supp) / n_pos_ybmsm_hss)

  # HIV incidence by subgroup (computed from hiv.inf.time == at)
  new_hiv <- hiv_pos & hiv.inf.time == at
  incid_hss       <- sum(new_hiv & is_hss)
  incid_ybmsm     <- sum(new_hiv & is_ybmsm)
  incid_ymsm      <- sum(new_hiv & is_ymsm)
  incid_ybmsm_hss <- sum(new_hiv & is_ybmsm & is_hss)

  dat <- set_epi(dat, "hiv.incid.hss", at, incid_hss)
  dat <- set_epi(dat, "hiv.incid.ybmsm", at, incid_ybmsm)
  dat <- set_epi(dat, "hiv.incid.ymsm", at, incid_ymsm)
  dat <- set_epi(dat, "hiv.incid.ybmsm.hss", at, incid_ybmsm_hss)

  # Subgroup incidence rates (per 100 person-years)
  time_unit <- get_param(dat, "time.unit")
  py_scale <- time_unit / 365 * 100

  n_atrisk_hss       <- num_hss - sum(hiv_pos & is_hss)
  n_atrisk_ybmsm     <- num_ybmsm - sum(hiv_pos & is_ybmsm)
  n_atrisk_ymsm      <- num_ymsm - sum(hiv_pos & is_ymsm)
  n_atrisk_ybmsm_hss <- num_ybmsm_hss - sum(hiv_pos & is_ybmsm & is_hss)

  dat <- set_epi(dat, "ir100.hss", at,
                 incid_hss / n_atrisk_hss * py_scale)
  dat <- set_epi(dat, "ir100.ybmsm", at,
                 incid_ybmsm / n_atrisk_ybmsm * py_scale)
  dat <- set_epi(dat, "ir100.ymsm", at,
                 incid_ymsm / n_atrisk_ymsm * py_scale)
  dat <- set_epi(dat, "ir100.ybmsm.hss", at,
                 incid_ybmsm_hss / n_atrisk_ybmsm_hss * py_scale)

  return(dat)
}
