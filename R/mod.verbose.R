verbose_msm <- function(x, type, s = 1, at = 2) {

  if (type == "startup" && x$ncores == 1) {
    if (x$verbose == TRUE) {
      cat("\nStarting Network Simulation...")
    }
  }

  if (type == "progress" && x$control$ncores == 1) {
    if (x$control$verbose) {
      if (x$control$verbose.int == 0L && at == x$control$nsteps) {
        cat("\nSim = ", s, "/", x$control$nsims, sep = "")
      }
      if (x$control$verbose.int > 0L && (at %% x$control$verbose.int == 0L)) {
        hiv.inf   <- get_attr(x, "hiv.inf")
        gono.rect <- get_attr(x, "gono.rect")
        gono.uret <- get_attr(x, "gono.uret")
        chla.rect <- get_attr(x, "chla.rect")
        chla.uret <- get_attr(x, "chla.uret")
        syph.inf  <- get_attr(x, "syph.inf")

        cat("\014")
        cat("\nEpidemic Simulation")
        cat("\n----------------------------")
        cat("\nSimulation: ", s, "/", x$control$nsims, sep = "")
        cat("\nTimestep: ", at, "/", x$control$nsteps, sep = "")
        cat("\nPopulation Size:", length(hiv.inf))
        cat("\nHIV:", sum(hiv.inf))
        cat(", Gono:", sum(gono.rect + gono.uret > 0L))
        cat(", Chla:", sum(chla.rect + chla.uret > 0L))
        cat(", Syph:", sum(syph.inf))
        cat("\n----------------------------")
      }
    }
  }

}
