#' Determine which agents are targeted by the current intervention
#'
#' @param intv_target Integer target code:
#'   0 = overall (all agents),
#'   1 = YBMSM (NH Black, age < 35),
#'   2 = HSS (hc_stigma == 1),
#'   3 = YMSM (age < 35, all races),
#'   4 = YBMSM+HSS (NH Black, age < 35, hc_stigma == 1),
#'   5 = screen-positive (intv.screen.positive == 1)
#' @param race Integer vector of race values for eligible agents
#' @param age Numeric vector of ages for eligible agents
#' @param hc_stigma Integer vector of hc.stigma values for eligible agents
#' @param screen_positive Integer vector of intv.screen.positive values
#'   (only needed when intv_target == 5). Default NULL.
#'
#' @return Logical vector (same length as race) indicating which eligible
#'   agents the intervention applies to.
#'
#' @export
get_intv_applies <- function(intv_target, race, age, hc_stigma,
                             screen_positive = NULL) {
  if (intv_target == 0L) {
    rep(TRUE, length(race))
  } else if (intv_target == 1L) {
    race == 1 & age < 35
  } else if (intv_target == 2L) {
    hc_stigma == 1
  } else if (intv_target == 3L) {
    age < 35
  } else if (intv_target == 4L) {
    race == 1 & age < 35 & hc_stigma == 1
  } else if (intv_target == 5L) {
    if (is.null(screen_positive)) {
      rep(FALSE, length(race))
    } else {
      screen_positive == 1
    }
  } else {
    rep(FALSE, length(race))
  }
}
