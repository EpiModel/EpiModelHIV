#' @title Cleanup Module
#'
#' @description Module function for cleaning up the main `netsim_dat` data
#' object at the end of a simulation step.
#'
#' @inheritParams aging_msm
#'
#' @return
#' This function returns `dat` after having cleaned up the `temp` list.
#'
#' @export
#'
cleanup_msm <- function(dat, at) {
  dat$temp <- list()
  #
  # Check the types if the unlisted "check.attrs.types" is TRUE
  check.types <-
    get_control(dat, "check.attrs.types", override.null.error = TRUE)
  if (!is.null(check.types) && check.types) {
    check_attrs_types(dat)
  }

  return(dat)
}
