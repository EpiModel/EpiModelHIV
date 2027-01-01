
#' @title Initialization Module
#'
#' @description This function initializes the main `netsim_dat` class data
#'              object, simulates the initial state of the network, and
#'              simulates disease status and other attributes.
#'
#' @param x An \code{EpiModel} object of class [`netest`].
#' @param param An \code{EpiModel} object of class [`param_msm`].
#' @param init An \code{EpiModel} object of class [`init_msm`].
#' @param control An \code{EpiModel} object of class [`control_msm`].
#' @param s Simulation number, used for restarting dependent simulations.
#'
#' @return
#' This function returns the `netsim_dat` object with the initialized values for
#' demographics and disease-related variables.
#'
#' @export
#'
initialize_msm <- function(x, param, init, control, s) {

  ## Master Data List Setup ##
  dat <- create_dat_object(param, init, control)

  ## network and stats initialization
  dat <- init_nets(dat, x)

  ## Initialize all remaining attributes
  dat <- init_attrs(dat)
  dat <- overwrite_attrs(dat)

  # simulate first time step
  dat <- sim_nets_t1(dat)
  dat <- summary_nets(dat, at = 1L)

  num <- length(get_posit_ids(dat))
  # Store the number of node at beginning of simulation
  dat$run[["initial_num"]] <- num

  # Time Unit
  time.unit <- param$epistats$time.unit
  dat <- set_param(dat, "time.unit", time.unit)

  # N Nodes Tracking
  dat <- set_epi(dat, "num", at = 1,  num)

  return(dat)
}

#' @title Initialize the HIV status of persons in the network
#'
#' @description Sets the initial individual-level disease status of persons
#'              in the network, as well as disease-related attributes for
#'              infected persons.
#'
#' @param dat `netsim_dat` class data object created in initialization module.
#'
#' @export
#'
init_status_msm <- function(dat) {

  # Attributes
  # Sub in hiv.dx from model for hiv status
  status <- get_attr(dat, "hiv.dx")
  age    <- get_attr(dat, "age")

  # Parameters
  netstats             <- get_param(dat, "netstats")
  hiv.test.rate        <- get_param(dat, "hiv.test.rate")
  vl.acute.rise.int    <- get_param(dat, "vl.acute.rise.int")
  vl.acute.fall.int    <- get_param(dat, "vl.acute.fall.int")
  vl.aids.onset.int    <- get_param(dat, "vl.aids.onset.int")
  vl.set.point         <- get_param(dat, "vl.set.point")

  demog_ages <- netstats[["demog"]][["ages"]]

  ## Infection-related attributes
  dat <- set_attr(dat, "hiv.inf", status)
  idsInf <- which(status == 1L)

  min.ages <- min(demog_ages)
  nweeks <- 365 / 7
  time.sex.active <- pmax(1, round(nweeks * age[idsInf] - nweeks * min.ages, 0))
  min.hiv.time <- round(vl.acute.rise.int + vl.acute.fall.int)
  max.hiv.time <- vl.aids.onset.int - 2

  time.infected <- round(
    pmax(min.hiv.time,
      pmin(time.sex.active,
        sample(min.hiv.time:max.hiv.time, length(idsInf), TRUE)
      )
    )
  )

  dat <- set_attr(dat, "hiv.inf.time", -as.integer(time.infected), posit_ids = idsInf)
  dat <- set_attr(dat, "hiv.stage", 3L, posit_ids = idsInf)

  hiv.stage <- get_attr(dat, "hiv.stage", posit_ids = idsInf)
  dat <- set_attr(dat, "hiv.dx.stage", as.integer(hiv.stage), posit_ids = idsInf)

  dat <- set_attr(dat, "hiv.vl", vl.set.point, posit_ids = idsInf)

  hiv.inf.time <- get_attr(dat, "hiv.inf.time")
  inf.diag.time <- pmin(1, hiv.inf.time[idsInf] + round(mean(1 / hiv.test.rate)))
  dat <- set_attr(dat, "hiv.dx.time", as.integer(inf.diag.time), posit_ids = idsInf)

  dat <- set_attr(dat, "hiv.tx", 0L, posit_ids = idsInf)
  dat <- set_attr(dat, "hiv.cuml.time.on.tx", 0L, posit_ids = idsInf)
  dat <- set_attr(dat, "hiv.cuml.time.off.tx", as.integer(time.infected), posit_ids = idsInf)

  return(dat)
}

#' @title Re-Initialization Module
#'
#' @description This function reinitializes an epidemic model to restart at a
#'              specified time step given an input `netsim` object.
#'
#' @param x An `EpiModel` object of class `netsim`.
#' @inheritParams initialize_msm
#'
#' @details See \code{\link[EpiModel]{initialize.net}}.
#'
#' @return See \code{\link[EpiModel]{initialize.net}}.
#'
#' @export
#'
reinit_msm <- initialize.net

init_attrs <- function(dat) {
  n_nodes <- sum(get_attr(dat, "active") == 1L)

  # Rename legacy network attributes from old estimation objects
  dat <- migrate_legacy_attrs(dat)

  def_attrs <- get_default_attrs()
  cur_attrs <- get_attr_list(dat)
  missing_args <- names(def_attrs)[!names(def_attrs) %in% names(cur_attrs)]
  for (attr_name in missing_args) {
    dat <- append_attr(dat, attr_name, def_attrs[[attr_name]], n_nodes)
  }

  dat <- make_computed_attrs(dat, n_nodes, post_init = FALSE)

  # HIV-related attributes
  dat <- init_status_msm(dat)

  # STI status
  dat <- gono_chla_init(dat, "gono")
  dat <- gono_chla_init(dat, "chla")
  dat <- syph_init(dat)

  return(dat)
}

#' Migrate legacy attribute names from old network estimation objects
#'
#' @details
#' Network estimation objects created before the v3.2.x attribute reworks
#' may contain vertex attributes under their old names (e.g., `diag.status`
#' instead of `hiv.dx`). This function renames them to the current names so
#' that the simulation modules can find them. The old attribute is removed
#' after renaming.
#'
#' @inheritParams aging_msm
#'
migrate_legacy_attrs <- function(dat) {
  legacy_renames <- list(
    "diag.status" = "hiv.dx"
  )

  cur_attrs <- get_attr_list(dat)
  for (old_name in names(legacy_renames)) {
    new_name <- legacy_renames[[old_name]]
    if (old_name %in% names(cur_attrs) && !new_name %in% names(cur_attrs)) {
      dat <- set_attr(dat, new_name, cur_attrs[[old_name]])
      dat$run$attr[[old_name]] <- NULL
    }
  }

  return(dat)
}


#' @title Helper to use a `data.frame` to initialize some attributes
#'
#' @description Uses `dat$init$init_attr` to overwrite some attributes of the
#' nodes at initialization
#'
#' @details
#' If an `init_attr` `data.frame` is present in `dat$init`, use it to overwrite
#' the attributes it contains.
#' `init_attr` must have a number of rows equal to the number of nodes in the
#' model as the attributes will be overwritten one to one, ensuring the correct
#' ordering.
#' `init_attr` columns MUST have a corresponding attribute already initialized.
#' See "R/default_attributes.R" for adding new attributes to the model.
#' `init_attr` is removed from `dat$init` at the end of the function to free up
#' its memory.
#'
#' @inheritParams aging_msm
#'
overwrite_attrs <- function(dat) {
  init_attr <- get_init(dat, "init_attr", override.null.error = TRUE)
  if (is.null(init_attr)) {
    return(dat)
  }
  message("init_attr used for initialization of attributes")

  hiv.inf <- get_attr(dat, "hiv.inf")
  if (nrow(init_attr) != length(hiv.inf)) {
    stop("init_attr should contains the same number of nodes as the model")
  }

  new_attrs <- setdiff(names(init_attr), names(get_attr_list(dat)))
  if (length(new_attrs) > 0) {
    stop(
      "Some attributes in `init_attr` are not present in `dat`: ",
      paste0(new_attrs, collapse = " ,")
    )
  }

  core_attrs <- c("active", "entrTime", "exitTime", "unique_id")
  for (attr_name in setdiff(names(init_attr), core_attrs)) {
    dat <- set_attr(dat, attr_name, init_attr[[attr_name]])
  }

  dat$init$init_attr <- NULL
  dat
}
