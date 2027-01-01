## About this branch

This branch is a frozen snapshot of the EpiModelHIV engine used in:

> Jenness SM, Rao A, Le Guillou A, Onwubiko UN, Chen M, Sanchez T, Baral SD. The Population Impact of Healthcare Stigma on the HIV Care Continuum among Men Who Have Sex with Men: A Modeling Analysis. _Ann Epidemiol._ 2026; 110352. Online ahead of print. https://doi.org/10.1016/j.annepidem.2026.110352

- Analysis code: https://github.com/EpiModel/HealthcareStigma
- Release: https://github.com/EpiModel/EpiModelHIV/releases/tag/HCStigma-AEP
- Install: `pak::pak("EpiModel/EpiModelHIV@HCStigma-AEP")`

It is not maintained. It is a copy of EpiModelHIV-p `HealthcareStigma` at `c049a1c` (March 26, 2026), the version all of the paper's scenarios ran on. The private ARTnetData package is only suggested, and pak installs the engine without it. `remotes::install_github()` stops with a 404 error unless you have access to ARTnetData.

The subgroup incidence rate trackers added for this paper (`ir100.hss`, `ir100.ymsm`, `ir100.ybmsm`, and `ir100.ybmsm.hss`) are scaled by 7/365 instead of 365/7, so their values are too small by a constant factor. Ratios between rates are not affected, and the analysis code accounts for the scale.

EpiModelHIV
===============

Modules for simulating HIV/STI transmission dynamics among men who have sex with men and heterosexual populations, developed as an extension to our general network-based epidemic modeling platform, [EpiModel](http://www.epimodel.org).

`EpiModel` and `EpiModelHIV` use the statistical framework of temporal exponential-family random graph models to fit and simulate models of dynamic networks. These [statistical methods](https://rss.onlinelibrary.wiley.com/doi/abs/10.1111/rssb.12014) have been developed and implemented as open-source software, building on the extensive efforts of the [Statnet](https://statnet.org/) research group to build software tools for the representation, analysis, and visualization of complex network data.

These packages combine these Statnet methods with an agent-based epidemic modeling engine to simulate HIV transmission over networks, allowing for complex dependencies between the network, epidemiological, and demographic changes in the simulated populations. Readers new to these methods are recommended to consult our [EpiModel](http://www.epimodel.org) resources, including our main methods paper [Vignette](https://doi.org/10.18637/jss.v084.i08) describing the theory and implementation.

## Installation

```r
install.packages("pak")
pak::pak("EpiModel/EpiModelHIV@HCStigma-AEP")
```

`ARTnetData` is private and is needed only to estimate networks from the ARTnet data. See details about access [here](https://github.com/EpiModel/ARTnet).

## TODO / Changes

- [ ] rework `hivtrans` modules
- [ ] explain in template the computation for linked1m
