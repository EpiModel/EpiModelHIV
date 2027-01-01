#' Mutate the Calibration Variables
#'
#' This function is to be used on the `data.frame` version of a `netsim` object.
#' It mutate the variables that are to be matched with calibration targets
#'
#' @param d A `data.frame` representation of a `netsim` object
#' @param year_steps How many time steps constitute a year (default = 52)
#'
#' @return a `tibble` with the calibration variables added
#'
#' @export
mutate_calibration_targets <- function(d, year_steps = 52) {
  ir100mult <- year_steps * 100
  dplyr::mutate(d,
    cc.dx.B         = .data$hiv.dx.B / .data$hiv.inf.B,
    cc.dx.H         = .data$hiv.dx.H / .data$hiv.inf.H,
    cc.dx.W         = .data$hiv.dx.W / .data$hiv.inf.W,
    cc.vsupp.B      = .data$hiv.supp.B / .data$hiv.dx.B,
    cc.vsupp.H      = .data$hiv.supp.H / .data$hiv.dx.H,
    cc.vsupp.W      = .data$hiv.supp.W / .data$hiv.dx.W,
    ir100.gono      = ir100mult * .data$gono.incid /
      (.data$num - .data$gono.inf + .data$gono.incid),
    ir100.chla      = ir100mult * .data$chla.incid /
      (.data$num - .data$chla.inf + .data$chla.incid),
    ir100.syph      = ir100mult * .data$syph.incid /
      (.data$num - .data$syph.inf + .data$syph.incid),
    i.prev.dx.B     = .data$hiv.dx.B / .data$num.B,
    i.prev.dx.H     = .data$hiv.dx.H / .data$num.H,
    i.prev.dx.W     = .data$hiv.dx.W / .data$num.W,
    cc.prep.B       = .data$prep.B / .data$prep.indic.B,
    cc.prep.H       = .data$prep.H / .data$prep.indic.H,
    cc.prep.W       = .data$prep.W / .data$prep.indic.W,
    disease.mr100   = .data$departures.AIDS / .data$hiv.inf * 100 * year_steps
  )
}

#' Return the calibration targets for the current model
#'
#' @return a named vector of calibration targets
#'
#' @export
get_calibration_targets <- function() {
  c(
    # 1st calibration set (all independant)
    cc.dx.B         = 0.847,
    cc.dx.H         = 0.818,
    cc.dx.W         = 0.862,
    # 2nd calibration set (all independant)
    cc.vsupp.B      = 0.602,
    cc.vsupp.H      = 0.620,
    cc.vsupp.W      = 0.712,
    # STIs
    ir100.gono        = 12.81,
    ir100.chla        = 14.59,
    ir100.syph        = 1,
    # 3rd calibration set
    i.prev.dx.B     = 0.33,
    i.prev.dx.H     = 0.127,
    i.prev.dx.W     = 0.084,
    cc.prep.B       = 0.199,
    cc.prep.H       = 0.229,
    cc.prep.W       = 0.321,
    cc.prep         = 0.203,
    disease.mr100   = 0.273
  )
}

#' Mutate the Calibration Distances From the Targets
#'
#' This function is to be used on the `data.frame` version of a `netsim` object.
#' It mutate the variables that are to be matched with calibration targets. It
#' then substract for each of this variable the target value.
#'
#' @param d A `data.frame` representation of a `netsim` object
#' @param year_steps How many time steps constitute a year (default = 52)
#'
#' @return a `tibble` with the calibration distances added
#' @export
mutate_calibration_distances <- function(d, year_steps = 52L) {
  d <- mutate_calibration_targets(d, year_steps)
  targets <- get_calibration_targets()
  for (t_name in intersect(names(targets), names(d)))
    d[[t_name]] <- d[[t_name]] - targets[[t_name]]
  return(d)
}
