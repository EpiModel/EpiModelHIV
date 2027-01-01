#
# Structural integrity tests for model_parameters.csv
# Most inputs are defined by the "testthat/setup.R" file
#

test_that("CSV is well-formed", {
  csv <- read.csv(system.file("model_parameters.csv", package = "EpiModelHIV"))

  # No empty parameter names
  expect_true(all(nzchar(csv$param)),
              info = "All rows must have a non-empty param name")

  # No empty values
  expect_true(all(!is.na(csv$value) & nzchar(as.character(csv$value))),
              info = "All rows must have a non-empty value")

  # No empty types
  expect_true(all(!is.na(csv$type) & nzchar(csv$type)),
              info = "All rows must have a non-empty type")

  # Types are only "numeric" or "character"
  expect_true(all(csv$type %in% c("numeric", "character")),
              info = "Type must be 'numeric' or 'character'")

  # Numeric-typed parameters parse as numeric
  numeric_rows <- csv$type == "numeric"
  parsed <- suppressWarnings(as.numeric(csv$value[numeric_rows]))
  bad_rows <- which(numeric_rows)[is.na(parsed)]
  expect_true(length(bad_rows) == 0,
              info = paste("Non-numeric values in numeric params:",
                           paste(csv$param[bad_rows], collapse = ", ")))

  # No duplicate parameter names
  expect_true(!any(duplicated(csv$param)),
              info = "Parameter names must be unique")
})

test_that("All get_param() calls have matching CSV entries", {
  csv <- read.csv(system.file("model_parameters.csv", package = "EpiModelHIV"))
  csv_base_names <- unique(sub("_[0-9]+$", "", csv$param))

  # Parameters that are passed at runtime, not from CSV
  runtime_params <- c("netstats", "epistats", "time.unit", "groups")
  # Partner identification module params -- intentionally absent from CSV
  partident_params <- c(
    "part.ident.start", "part.index.window.int", "part.index.degree",
    "part.index.prob", "part.ident.main.window.int",
    "part.ident.casl.window.int", "part.ident.ooff.window.int",
    "part.ident.main.prob", "part.ident.casl.prob", "part.ident.ooff.prob",
    "part.hiv.test.rate", "part.tx.init.rate", "part.tx.reinit.rate",
    "part.prep.start.rate"
  )
  known_exceptions <- c(runtime_params, partident_params)

  # Extract all get_param(dat, "X") calls from R/ source files
  r_files <- list.files("../../R", pattern = "\\.R$", full.names = TRUE)
  code_params <- character(0)
  for (f in r_files) {
    lines <- readLines(f, warn = FALSE)
    matches <- regmatches(lines, gregexpr('get_param\\(dat,\\s*"([^"]+)"\\)', lines))
    for (m in matches) {
      if (length(m) > 0) {
        param_names <- sub('get_param\\(dat,\\s*"([^"]+)"\\)', "\\1", m)
        code_params <- c(code_params, param_names)
      }
    }
  }
  code_params <- unique(code_params)

  # Check each code param has a CSV entry (after removing known exceptions)
  check_params <- setdiff(code_params, known_exceptions)
  missing <- setdiff(check_params, csv_base_names)
  expect_true(length(missing) == 0,
              info = paste("Parameters used in code but missing from CSV:",
                           paste(missing, collapse = ", ")))
})

test_that("Cumulative edgelist", {
  n_steps <- 10
  control <- control_msm(
    nsteps = n_steps,
    cumulative.edgelist = TRUE,
    truncate.el.cuml = Inf,
    save.cumulative.edgelist = TRUE,
    verbose = FALSE
  )

  sim <- netsim(netest, param, init, control)

  # Check that the cumulative edgelist are there
  #  And that start and stop are the correct values (2, nsteps -1)
  expect_equal(min(sim$cumulative.edgelist$sim1$start, na.rm = TRUE), 2)
  expect_equal(max(sim$cumulative.edgelist$sim1$stop, na.rm = TRUE), n_steps - 1)
})
