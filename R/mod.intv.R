#' @title Intervention Setup Module
#'
#' @description One-time intervention setup at the intervention start timestep.
#'   Handles imperfect stigma screening (Block F) and adjusted stigma
#'   prevalence (Block G).
#'
#' @inheritParams aging_msm
#'
#' @details
#' This module runs every timestep but only performs actions at the intervention
#' start. It handles:
#' - Block F: Assigns `intv.screen.positive` based on probabilistic screening
#'   with defined sensitivity and specificity.
#' - Block G: Adjusts HC stigma prevalence for NHB <35 agents by flipping
#'   randomly selected non-stigma agents to stigma status.
#'
#' @return The `dat` object with updated attributes.
#'
#' @export
intv_msm <- function(dat, at) {

  intv_start <- get_param(dat, "intv.start")
  if (at != intv_start) return(dat)

  # Block F: Imperfect stigma screening
  intv_screen_sens <- get_param(dat, "intv.screen.sens")
  if (intv_screen_sens > 0) {
    dat <- assign_screen_positive(dat)
  }

  # Block G: Adjusted stigma prevalence for NHB <35
  intv_adj_prev <- get_param(dat, "intv.adj.stigma.prev")
  if (intv_adj_prev > 0) {
    dat <- adjust_stigma_prevalence(dat, intv_adj_prev)
  }

  return(dat)
}


#' Assign imperfect screening results to all active agents
#'
#' @inheritParams aging_msm
#'
#' @details
#' For each active agent, assigns `intv.screen.positive` based on their true
#' `hc.stigma` status and the screening sensitivity/specificity parameters.
#' Agents with `hc.stigma == 1` test positive with probability = sensitivity.
#' Agents with `hc.stigma == 0` test positive with probability = 1 - specificity.
#'
#' @return The `dat` object with updated `intv.screen.positive` attribute.
assign_screen_positive <- function(dat) {
  sens <- get_param(dat, "intv.screen.sens")
  spec <- get_param(dat, "intv.screen.spec")

  hc_stigma <- get_attr(dat, "hc.stigma")
  active <- get_attr(dat, "active")
  active_ids <- which(active == 1L)

  screen_pos <- get_attr(dat, "intv.screen.positive")
  n_active <- length(active_ids)

  # True positives (stigma == 1): detected with probability = sensitivity
  stigma_ids <- active_ids[hc_stigma[active_ids] == 1L]
  screen_pos[stigma_ids] <- as.integer(
    runif(length(stigma_ids)) < sens
  )

  # False positives (stigma == 0): misclassified with probability = 1 - spec
  no_stigma_ids <- active_ids[hc_stigma[active_ids] == 0L]
  screen_pos[no_stigma_ids] <- as.integer(
    runif(length(no_stigma_ids)) < (1 - spec)
  )

  dat <- set_attr(dat, "intv.screen.positive", screen_pos)
  return(dat)
}


#' Adjust HC stigma prevalence for NHB <35 agents
#'
#' @inheritParams aging_msm
#' @param target_prev Target stigma prevalence for NHB <35
#'
#' @details
#' At intervention start, increases the HC stigma prevalence among NH Black
#' agents aged <35 by randomly flipping some `hc.stigma == 0` agents to
#' `hc.stigma == 1`. This tests sensitivity to potential selection bias in
#' stigma self-report data.
#'
#' @return The `dat` object with updated `hc.stigma` attributes.
adjust_stigma_prevalence <- function(dat, target_prev) {
  race      <- get_attr(dat, "race")
  age       <- get_attr(dat, "age")
  hc_stigma <- get_attr(dat, "hc.stigma")
  active    <- get_attr(dat, "active")

  # NHB <35 active agents
  nhb_young_ids <- which(active == 1L & race == 1L & age < 35)
  n_nhb_young <- length(nhb_young_ids)

  n_stigma_current <- sum(hc_stigma[nhb_young_ids] == 1L)
  n_stigma_target <- round(target_prev * n_nhb_young)
  n_to_flip <- n_stigma_target - n_stigma_current

  if (n_to_flip > 0) {
    # Select agents to flip from hc.stigma == 0 to hc.stigma == 1
    flip_pool <- nhb_young_ids[hc_stigma[nhb_young_ids] == 0L]
    n_to_flip <- min(n_to_flip, length(flip_pool))
    flip_ids <- sample(flip_pool, n_to_flip)
    dat <- set_attr(dat, "hc.stigma", 1L, posit_ids = flip_ids)
  }

  return(dat)
}
