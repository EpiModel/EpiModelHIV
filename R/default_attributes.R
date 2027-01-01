#' Get the list the attributes used by the model with their default value
#'
#' @details
#' This list must be exhaustive. All attributes should get a default value (even
#' NA) here.
#' For effiency, favor integers and access them with integers litteral (e.g.
#' `1L`) throughout the code.
#'
#' @return A named list of all the attributes with default values.
#'
#' TODO: document all the attributes
#'
#' @export
get_default_attrs <- function() {
  list(
    active.sex = 1L,
    deg.casl = 0L,
    deg.main = 0L,
    deg.tot = 0L,
    ## HIV
    hiv.inf = 0L,
    hiv.inf.time = -1e8L,
    hiv.stage = 0L, # 1, 2, 3 or 4. 0 is when not infected
    hiv.vl = 0,
    hiv.usupp.last = -1e8L,
    hiv.test.last = -1e8L,
    hiv.dx = 0L,
    hiv.dx.time = -1e8L,
    hiv.dx.stage = 0L, # 1, 2, 3 or 4. 0 is when not diagnosed
    hiv.tx = 0L,
    hiv.cuml.time.on.tx = 0L,
    hiv.cuml.time.off.tx = 0L,
    ## PrEP
    prep = 0L,
    prep.start.last = -1e8L,
    prep.start.count = 0L,
    prep.indic = 0L,
    prep.risk.last = -1e8L,
    act.last = -1e8L,
    uai.last = -1e8L,
    usupp.partner.last = -1e8L,
    unknown.partner.last = -1e8L,
    ## Gonorrhea
    gono.rect = 0L,
    gono.uret = 0L,
    gono.rect.sympt = 0L,
    gono.uret.sympt = 0L,
    gono.rect.inf.last = -1e8L,
    gono.uret.inf.last = -1e8L,
    gono.rect.inf.count = 0L,
    gono.uret.inf.count = 0L,
    gono.dx = 0L,
    gono.dx.last = -1e8L,
    gono.tx = 0L,
    ## Chlamidya
    chla.rect = 0L,
    chla.uret = 0L,
    chla.rect.sympt = 0L,
    chla.uret.sympt = 0L,
    chla.rect.inf.last = -1e8L,
    chla.uret.inf.last = -1e8L,
    chla.rect.inf.count = 0L,
    chla.uret.inf.count = 0L,
    chla.dx = 0L,
    chla.dx.last = -1e8L,
    chla.tx = 0L,
    ## Syphilis
    syph.inf = 0L,
    syph.sympt = 0L,
    syph.inf.last = -1e8L,
    syph.inf.count = 0L,
    syph.dx = 0L,
    syph.dx.last = -1e8L,
    syph.tx = 0L,
    syph.stage = 0L, # 1:6; 0 when not infected
    #
    # computed upon arrival
    age = 0,
    sqrt.age = 0,
    race = 0L,
    risk.grp = 0L, # 1:5 - more one offs partnerships with higher groups
    circ = 0L,
    age.grp = 0L,
    ins.quot = 0, # probability of insertive if versatile
    role.class = 0L, # 0 = insertive, 1 = receptive, 2 = versatile
    prep.class = 0L, # adherence level on PrEP: 1 = low, 2 = medium, 3 = high
    ## Healthcare stigma
    hc.stigma = 0L,
    ## Imperfect stigma screening result (Block F)
    intv.screen.positive = 0L
  )
}

#' Update the attributes requiring computation for new nodes
#'
#' @inheritParams aging_msm
#' @param n_new The number of new nodes to update
#' @param post_init logical flag, TRUE if not called by the initialization
#' module.
#'
#' @details
#' This function takes care of all the attributes requiring some computations.
#' This includes the random assignment for race or the calculation of the
#' age groups. New attributes that need special assignment should be set here
#' AS WELL AS in the `get_default_attrs` function.
#'
#' @return
#' This function returns the `dat` object with updated attributes for the new
#' nodes.
make_computed_attrs <- function(dat, n_new, post_init) {
  new_nodes_pid <- length(get_attr(dat, "active")) - n_new + seq_len(n_new)
  ns <- get_param(dat, "netstats")
  age_breaks <- ns$demog$age.breaks
  race_dist <- prop.table(table(ns$attr$race))
  race_lvls <- as.integer(names(race_dist))

  n_attr <- list()
  if (post_init) {
    n_attr$race <- sample(race_lvls, n_new, TRUE, race_dist)
    n_attr$role.class <- make_role_class(dat, n_attr$race, race_lvls)
    n_attr$risk.grp <- sample(5, n_new, TRUE)
    n_attr$age <- rep(get_param(dat, "arrival.age"), n_new)
    n_attr$sqrt.age <- sqrt(n_attr$age)
  } else {
    n_attr$race <- get_attr(dat, "race", posit_ids = new_nodes_pid)
    n_attr$role.class <- get_attr(dat, "role.class", posit_ids = new_nodes_pid)
    n_attr$risk.grp <- get_attr(dat, "risk.grp", posit_ids = new_nodes_pid)
    n_attr$age <- get_attr(dat, "age", posit_ids = new_nodes_pid)

  }

  hc_stigma_vals <- make_hc_stigma(dat, n_attr$race, n_attr$age)

  n_attr <- c(n_attr, list(
    circ        = make_circ(dat, n_attr$race, race_lvls),
    age.grp     = cut(n_attr$age, age_breaks, labels = FALSE, right = FALSE),
    hc.stigma   = hc_stigma_vals,
    ins.quot    = make_ins_quot(n_attr$role.class),
    prep.class  = make_prep_class(dat, length(n_attr$race)),
    intv.screen.positive = make_screen_positive(
      dat, hc_stigma_vals, post_init
    )
  ))

  for (attr_name in names(n_attr)) {
    dat <- set_attr(dat, attr_name, n_attr[[attr_name]], new_nodes_pid)
  }

  return(dat)
}

# Generate the `ins.quot` attributes
make_ins_quot <- function(role.class) {
  # If `role.class %in% c(0L, 1L)`, `ins.quot` is c(0, 1)
  ins_quot <- as.numeric(role.class)
  ins_quot[role.class == 2L]  <- runif(sum(role.class == 2L))
  return(ins_quot)
}

# Generate the `circ` attributes
make_circ <- function(dat, race, race_lvls) {
  hiv.circ.prob <- get_param(dat, "hiv.circ.prob")
  circ <- logical(length(race))
  for (cur_race in race_lvls) {
    race_ids <- which(race == cur_race)
    circ[race_ids] <- runif(length(race_ids)) < hiv.circ.prob[cur_race]
  }
  return(as.integer(circ))
}

# Generate the `role.class` attributes
make_role_class <- function(dat, race, race_lvls) {
  ns <- get_param(dat, "netstats")$attr
  role_class <- integer(length(race))
  for (cur_race in race_lvls) {
    race_ids <- which(race == cur_race)
    rc_probs <- prop.table(table(ns$role.class[ns$race == cur_race]))
    role_class[race_ids] <- sample(0:2, length(race_ids), TRUE, rc_probs)
  }
  return(role_class)
}

make_prep_class <- function(dat, n_new) {
  prep.class <- sample(3, n_new, TRUE, get_param(dat, "prep.adhr.dist"))
  return(prep.class)
}

# Generate the `intv.screen.positive` attribute for new agents
# During intervention period with imperfect screening enabled, new agents
# are screened probabilistically. Before intervention, all agents get 0.
make_screen_positive <- function(dat, hc_stigma, post_init) {
  n <- length(hc_stigma)
  sens <- get_param(dat, "intv.screen.sens")
  at <- get_current_timestep(dat)
  intv_start <- get_param(dat, "intv.start")

  # Only screen new agents during intervention with imperfect screening

  if (!post_init || sens <= 0 || at < intv_start) {
    return(rep(0L, n))
  }

  spec <- get_param(dat, "intv.screen.spec")
  screen_pos <- integer(n)

  stigma_ids <- which(hc_stigma == 1L)
  screen_pos[stigma_ids] <- as.integer(
    runif(length(stigma_ids)) < sens
  )

  no_stigma_ids <- which(hc_stigma == 0L)
  screen_pos[no_stigma_ids] <- as.integer(
    runif(length(no_stigma_ids)) < (1 - spec)
  )

  return(screen_pos)
}

# Generate the `hc.stigma` attribute (binary healthcare stigma)
# Prevalence is race x age stratified: hc.stigma.prev is a 6-element vector
# indexed by (race - 1) * 2 + age_bin
# where race: 1=Black, 2=Hispanic, 3=White; age_bin: 1=<35, 2=35+
make_hc_stigma <- function(dat, race, age) {
  hc_stigma_prev <- get_param(dat, "hc.stigma.prev")
  age_bin <- ifelse(age < 35, 1, 2)
  idx <- (race - 1) * 2 + age_bin
  as.integer(runif(length(race)) < hc_stigma_prev[idx])
}

#' Checks the Attributes Types Against the Defaults
#'
#' @inheritParams aging_msm
#'
#' @details
#' Errors if any of the attributes' type is different from the ones on the
#' default attributes.
#'
#' @return If no error, returns TRUE invisibly
#'
check_attrs_types <- function(dat) {
  def_class <- lapply(get_default_attrs(), class)
  cur_class <- lapply(get_attr_list(dat, names(def_class)), class)
  changed <- which(mapply(\(a, b) a != b, def_class, cur_class))
  if (length(changed) > 0) {
    stop("The following `attributes` have not the same type as the default: \n",
         paste0("    `", names(changed), "`: ",
                def_class[changed], " -> ", cur_class[changed], "\n"))
  }
  invisible(TRUE)
}
