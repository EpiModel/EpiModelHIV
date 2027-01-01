## EpiModelHIV 3.3.0

### NEW FEATURES

- A `verbose_msm` function, derived from `EpiModel::verbose.net` is added to report the prevalence of all 4 diseases in the model.

### OTHER

- Coerce attributes to `integer` when possible. This yields a 25-30% reduction in runtime and 10-15% reduction in RAM usage.
- Rename `hiv` related attributes to `hiv.xxx` for consistency with Gonorrhea, Chlamydia and Syphilis.
- Rename attributes storing time values so they end with either `.time` or `.last`. This permits an automated used of the new `EpiModel::make_restart_point()` function.
- Initialize attributes storing time values to `-1e8L`. This represent an integer time point far in the past, but do not lead to `integer` overflow when doing computations.
- remove the `tt.traj` and `late.tester` attributes and code pathways. These 2 processes have been unused for some years and are now completely removed.
- simplify the `glm` calls on `acts_msm` and `condoms_msm`.

## EpiModelHIV 3.2.0

### NEW FEATURES

- The Syphilis processes now are closer to the Tuite et al 2020 paper

### OTHER

- Refactor of the PrEP module. Update the indication to the 2021 guidelines and enforce consistent naming conventions
- The "Partner Services" modules is now disable by default. See "R/mod.partident.R" for information on how to enable it.
- The modules have been re-ordered to simplify the handling of competitiveness between processes.
- The STI modules have been deprecated in favor of a single `sti.FUN` module that calls the Gonorrhea, Chlamydia and Syphilis process functions.
- The attributes and parameters names for all STIs have been standardized

## EpiModelHIV 3.1.0

### NEW FEATURES

- default parameters of the model as well as there definition and sources are
now defined in "inst/model_parameters.xlsx"
- ability to overwrite some node attributes with a `data.frame`. See
`?EpiModelHIV:::overwrite_attributes`

### DEPRECATION

- `param_msm` has been deprecated in favor of the more generic `EpiModel::param.net`.

### OTHER

- `init_msm` default values for STIs prevalence were removed. In order to make
no STI models a conscious choice.
