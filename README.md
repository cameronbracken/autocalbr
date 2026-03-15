# autocalbr

Automated calibration framework for [National Weather Service River Forecast System (NWSRFS)](https://www.weather.gov/owp/oh_hrl_nwsrfs_users_manual_htm_xrfsdocpdf) hydrologic models using Evolving Dynamically Dimensioned Search (EDDS).

This R package provides objective functions, model wrappers, and postprocessing tools for simultaneous calibration of NWSRFS models across multiple zones, including: **SAC-SMA**, **SNOW-17**, **Unit Hydrograph**, **LAG-K**, **CHANLOSS**, and **CONS_USE**.

Developed in collaboration between the [Northwest River Forecast Center (NWRFC)](https://www.nwrfc.noaa.gov/rfc/) and [Pacific Northwest National Laboratory (PNNL)](https://www.pnnl.gov/).

## Installation

```r
# Install the nwsrfsr dependency (requires a Fortran compiler)
devtools::install("NOAA-NWRFC/nwsrfs-hydro-models:nwsrfs_r")

# Install autocalbr from Codeberg
devtools::install("git::codeberg.org/waterology/autocalbr.git")
```

## Quick Start

```r
library(autocalbr)

# Period-of-record calibration
run_calibration(
  dir = "runs/2zone",
  basin = "WGCM8",
  objfun = "lognse_kge"
)

# Cross-validation fold
run_calibration(
  dir = "runs/2zone",
  basin = "WGCM8",
  objfun = "lognse_kge",
  cvfold = 1
)

# Postprocessing and CV plots
postprocess_results(dir = "runs/2zone", basins = "WGCM8")
cv_plots(dir = "runs/2zone", basins = "WGCM8")
```

CLI scripts are also included for batch workflows:

```bash
Rscript -e 'system.file("scripts/run-controller.R", package = "autocalbr")' \
  --dir runs/2zone --objfun lognse_kge --basin WGCM8
```

## Features

- **EDDS optimizer** -- Evolving Dynamically Dimensioned Search with parallel evaluation
- **14+ objective functions** -- KGE, NSE, log-NSE, percent bias, and composite metrics for daily and/or instantaneous flow
- **Multi-zone calibration** -- simultaneous optimization across elevation zones
- **Cross-validation** -- built-in support for k-fold CV with stationary bootstrap comparison
- **Climatological forcing corrections** -- optional optimization of monthly adjustment factors for MAP, MAT, PTPS, and PET
- **Postprocessing** -- automated simulation output, goodness-of-fit statistics, and diagnostic plots

## Objective Functions

Objective functions follow the naming convention `<daily_metric>_<instant_metric>`:

| Function | Description |
|---|---|
| `nselognse_NULL` | NSE + log-NSE (daily only, default) |
| `kge_NULL` | KGE (daily only) |
| `lognse_kge` | log-NSE (daily) + KGE (instantaneous) |
| `NULL_nselognse` | NSE + log-NSE (instantaneous only) |
| `NULL_kge` | KGE (instantaneous only) |

Use `NULL` to indicate that a flow type is not used. See `?kge_NULL_obj` and the other `*_obj` help pages for the full list.

## Required Input Structure

```
<basin>/
  pars_default.csv                          # parameters (-99 = optimize)
  pars_limits.csv                           # bounds for optimized parameters
  forcing_por_<basin>-<zone>.csv            # forcing data per zone (MAP, MAT, PTPS)
  flow_daily_<basin>.csv                    # daily observed flow
  flow_instantaneous_<basin>.csv            # instantaneous observed flow (optional)
  forcing_validation_cv_<fold>_<basin>-<zone>.csv  # CV forcing (optional)
  upflow_<upstream_lid>.csv                 # upstream flow for LAG-K (optional)
```

## Dependencies

- [nwsrfsr](https://github.com/NOAA-NWRFC/nwsrfs-hydro-models) -- Fortran implementations of NWSRFS models
- [hydroGOF](https://cran.r-project.org/package=hydroGOF) -- goodness-of-fit metrics
- [data.table](https://cran.r-project.org/package=data.table), [dplyr](https://cran.r-project.org/package=dplyr), [ggplot2](https://cran.r-project.org/package=ggplot2), and others (see `DESCRIPTION`)

## Notes

- Uses fork-based parallelism; **not compatible with Windows**
- Tested with a **6-hour timestep** only
- The optimizer runs 5,000 iterations (2,500 with `lite = TRUE`) based on extensive convergence testing
- Increasing cores does not speed up wall time but may improve solution quality

## Citation

```
Walters, G., Bracken, C., et al. (2026). A comprehensive calibration framework
for the Northwest River Forecast Center. Journal of the American Water Resources
Association (JAWRA). https://eartharxiv.org/repository/view/8993/
```

## License

Apache License 2.0 -- see [LICENSE](LICENSE).

---

[NOAA](https://www.noaa.gov) | [National Weather Service](https://www.weather.gov/) | [Northwest River Forecast Center](https://www.nwrfc.noaa.gov/rfc/)
