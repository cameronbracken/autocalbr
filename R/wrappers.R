# Written by Cameron Bracken and Geoffrey Walters (2025)
# Please see the LICENSE file for license information

#' @importFrom stats runif rnorm setNames
#' @importFrom dplyr filter select summarise group_by ungroup mutate lead
#'   right_join bind_rows
#' @importFrom data.table as.data.table data.table merge.data.table copy
#'   rbindlist nafill
#' @importFrom tibble as_tibble
#' @importFrom tidyr fill
#' @importFrom parallel makeCluster clusterSetRNGStream clusterCall
#'   nextRNGStream stopCluster
#' @importFrom hydroGOF NSE pbias rPearson KGE
#' @importFrom nwsrfsr sac_snow_uh sac_snow_uh_lagk lagk chanloss consuse
#'   fa_nwrfc
NULL

#' Update parameters with current iteration values
#'
#' Merges optimized parameter values into the default parameter table.
#'
#' @param p Named numeric vector of parameter values
#' @param p_names Character vector of parameter names (format: name_zone)
#' @param default_pars data.table of default parameters with columns name, zone, value
#' @return Updated data.table of parameters ordered by zone and name
#' @export
update_params = function(p, p_names, default_pars) {
  updated_pars = copy(default_pars)
  updated_pars[, p_name := paste0(name, "_", zone)]
  updated_pars2 = merge.data.table(updated_pars,
    data.table(updated = p, p_name = p_names),
    by = "p_name", all.x = TRUE
  )
  updated_pars2[!is.na(updated), value := updated]
  updated_pars2$updated = NULL
  updated_pars2[order(zone, name)]
}

#' Update consumptive use zone parameters
#'
#' Copies zone 1 parameters to consumptive use zones, preserving zone area
#' and monthly peadj values.
#'
#' @param pars data.table of parameters
#' @param zone1_name Character name of the primary zone
#' @param cu_zones Character vector of consumptive use zone names
#' @return Updated data.table of parameters
#' @export
update_cu_params = function(pars, zone1_name, cu_zones) {
  zone1_pars = pars[zone == zone1_name]

  for (cu_zone_name in cu_zones) {
    cu_zone_pars = copy(zone1_pars[!(substr(name, 1, 6) == "peadj_")])
    cu_zone_area = pars[zone == cu_zone_name & name == "zone_area"]$value
    cu_zone_peadj = pars[substr(name, 1, 6) == "peadj_" & zone == cu_zone_name & type == "sac"]

    cu_zone_pars[, zone := cu_zone_name]
    cu_zone_pars[, p_name := paste0(name, "_", zone)]

    pars = rbind(pars[zone != cu_zone_name | type == "consuse"], cu_zone_pars, cu_zone_peadj)
    pars[zone == cu_zone_name & name == "zone_area", value := cu_zone_area]
  }
  pars[order(zone, name)]
}

#' Convert instantaneous to period-average flow
#'
#' Computes 6-hour average from instantaneous simulated flow values,
#' optionally aggregating to daily.
#'
#' @param forcing List of forcing data frames (uses first element for timestamps)
#' @param sim_flow_cfs Numeric vector of instantaneous simulated flow in cfs
#' @param agg_to_daily Logical, if TRUE aggregate to daily means
#' @return data.table with year, month, day, (hour), and sim_flow_cfs columns
#' @export
inst_to_ave = function(forcing, sim_flow_cfs, agg_to_daily = FALSE) {
  sim = as.data.table(forcing[[1]][, c("year", "month", "day", "hour")])

  sim[, next_sim := dplyr::lead(sim_flow_cfs)]
  sim[, sim_flow_cfs := (sim_flow_cfs + next_sim) / 2]
  sim$next_sim = NULL

  sim[, sim_flow_cfs := nafill(sim_flow_cfs, "locf")]

  if (agg_to_daily) {
    simd = sim[, list(sim_flow_cfs = mean(sim_flow_cfs)), by = .(year, month, day)]
    return(simd)
  } else {
    return(sim)
  }
}

#' Run hydrologic model and compute objective function
#'
#' Wrapper that updates parameters, runs the SAC-SMA/Snow-17/UH/routing model,
#' handles consumptive use adjustments, and evaluates the objective function.
#'
#' @param p Named numeric vector of parameter values
#' @param p_names Character vector of parameter names
#' @param dt_hours Numeric timestep in hours (typically 6)
#' @param default_pars data.table of default parameters
#' @param obs_daily data.table of observed daily flow
#' @param obs_inst data.table of observed instantaneous flow (or NULL)
#' @param forcing_raw List of raw forcing data tables by zone
#' @param upflow List of upstream flow data (or NULL)
#' @param obj_fun Character name of the objective function (without "_obj" suffix)
#' @param n_zones Integer number of model zones
#' @param cu_zones Character vector of consumptive use zone names
#' @param return_flow Logical, if TRUE return flow data instead of objective value
#' @return Named numeric vector with objective function score, or data.table of
#'   daily flow if return_flow is TRUE
#' @export
model_wrapper = function(p, p_names, dt_hours, default_pars, obs_daily, obs_inst,
                         forcing_raw, upflow, obj_fun, n_zones, cu_zones,
                         return_flow = FALSE) {
  pars = update_params(p, p_names, default_pars)

  cu = ifelse(length(cu_zones) > 0, TRUE, FALSE)
  if (cu) {
    zone1_name = names(forcing_raw)[1]
    pars = update_cu_params(pars, zone1_name, cu_zones)
  }

  if (n_zones > 0) {
    forcing_adj = fa_nwrfc(dt_hours, forcing_raw, pars)
  } else {
    forcing_adj = forcing_raw
  }

  if (is.null(upflow)) {
    sim = sac_snow_uh(dt_hours, forcing_adj, pars)
  } else if (n_zones == 0) {
    sim = lagk(dt_hours, upflow, pars)
    sim = chanloss(sim, forcing_adj, dt_hours, pars)
  } else {
    sim = sac_snow_uh_lagk(dt_hours, forcing_adj, upflow, pars)
  }

  sim_inst = as.data.table(forcing_adj[[1]][, c("year", "month", "day", "hour")])
  sim_inst[, sim_flow_cfs := sim]

  sim_per_avg = inst_to_ave(forcing_adj, sim)

  if (cu) {
    sim_per_avg$pet = forcing_adj[[1]] |>
      mutate(pet_mm = lead(pet_mm)) |>
      as_tibble() |>
      fill(pet_mm) |>
      select(pet_mm)

    sim_daily = sim_per_avg[, list(flow = mean(sim_flow_cfs), pet = sum(pet)), by = .(year, month, day)]
    cu_out = consuse(sim_daily, pars)

    if (length(cu_zones) > 1) {
      cu_out = rbindlist(cu_out, .id = "zone") |>
        group_by(month, day, year) |>
        summarise(
          qadj = sum(qadj),
          qdiv = sum(qdiv),
          qrfout = sum(qrfout),
          .groups = "drop"
        ) |>
        as.data.table()
    }

    sim_daily$sim_flow_cfs = cu_out$qadj
    sim_daily = subset(sim_daily, select = -c(flow, pet))

    sim_inst = cu_out |>
      as_tibble() |>
      mutate(qnetdiv = qdiv - qrfout) |>
      select(year, month, day, qnetdiv) |>
      right_join(sim_inst, by = c("year", "month", "day")) |>
      mutate(qnetdiv = lag(qnetdiv)) |>
      fill(qnetdiv, .direction = "up") |>
      mutate(sim_flow_cfs = sim_flow_cfs - qnetdiv) |>
      select(-qnetdiv) |>
      as.data.table()
  } else {
    sim_daily = sim_per_avg[, list(sim_flow_cfs = mean(sim_flow_cfs)), by = .(year, month, day)]
  }

  if (!is.null(obs_inst)) {
    results_inst = merge(sim_inst, as.data.table(obs_inst), by = c("year", "month", "day", "hour"))[-(1:365 * 4)]
  }
  results_daily = merge(sim_daily, as.data.table(obs_daily), by = c("year", "month", "day"))[-(1:365)]

  obj_fun_fn = get(paste0(obj_fun, "_obj"), envir = asNamespace("autocalbr"))
  obj = obj_fun_fn(results_daily, results_inst)

  if (return_flow) results_daily else c(obj_fun = obj)
}

#' Run EDDS optimization controller
#'
#' Sets up and runs the Evolving Dynamically Dimensioned Search optimization.
#'
#' @param lower Named numeric vector of lower parameter bounds
#' @param upper Named numeric vector of upper parameter bounds
#' @param basin Character basin identifier
#' @param dt_hours Numeric timestep in hours
#' @param default_pars data.table of default parameters
#' @param obs_daily data.table of observed daily flow
#' @param obs_inst data.table of observed instantaneous flow (or NULL)
#' @param forcing List of forcing data tables
#' @param upflow List of upstream flow data (or NULL)
#' @param obj_fun Character objective function name
#' @param n_zones Integer number of zones
#' @param cu_zones Character vector of consumptive use zone names
#' @param n_cores Integer number of parallel cores
#' @param lite Logical, if TRUE use half the iterations (2500 vs 5000)
#' @return List with f_best, p_best, f_trace, p_trace, and seeds
#' @export
run_controller_edds = function(lower, upper, basin, dt_hours, default_pars,
                               obs_daily, obs_inst, forcing, upflow = NULL,
                               obj_fun = "rmse", n_zones, cu_zones = character(0),
                               n_cores, lite = FALSE) {
  t_iter = ifelse(lite, 2500, 5000)

  out = ep_dds(
    fn = model_wrapper,
    p_bounds = data.frame(name = names(lower), min = unname(lower), max = unname(upper)),
    t_iter = t_iter,
    n_cores = n_cores,
    r = 0.2,
    p_names = names(lower),
    dt_hours = dt_hours,
    default_pars = default_pars,
    obs_daily = obs_daily,
    obs_inst = obs_inst,
    forcing_raw = forcing,
    upflow = upflow,
    obj_fun = obj_fun,
    n_zones = n_zones,
    cu_zones = cu_zones
  )

  out
}


#' Evolving Parallel Dynamically Dimensioned Search (EP-DDS)
#'
#' Parallel implementation of DDS that distributes iterations across multiple
#' cores with evolving check-in frequency.
#'
#' @param fn Objective function to minimize
#' @param p_bounds Data frame with columns name, min, max defining parameter bounds
#' @param t_iter Total number of iterations
#' @param n_cores Number of parallel cores
#' @param r Perturbation parameter (fraction of parameter range)
#' @param ... Additional arguments passed to fn
#' @return List with f_best, p_best, f_trace, p_trace, and seeds
#' @export
ep_dds = function(fn, p_bounds, t_iter = 1000, n_cores = 4, r = 0.2, ...) {
  list2env(list(...), environment())

  my_cluster = makeCluster(n_cores, type = "FORK")
  RNGkind("L'Ecuyer-CMRG")
  clusterSetRNGStream(cl = my_cluster, iseed = NULL)
  set.seed(sample.int(.Machine$integer.max, 1))
  (stream = globalenv()$.Random.seed)

  if (!is.function(fn)) {
    stop(paste0("'fn' must be a function"))
  }
  if (!is.data.frame(p_bounds)) {
    stop("parameters must be given as a data frame")
  }
  required = c("name", "min", "max")
  if (is.null(names(p_bounds)) || (!all(required %in% colnames(p_bounds)))) {
    stop(paste0(
      "missing column names in data frame of parameters,",
      " expecting '", paste(required, collapse = "', '"), "'"
    ))
  }
  if (any(p_bounds$max < p_bounds$min) || any(p_bounds$max < p_bounds$default) ||
    any(p_bounds$min > p_bounds$default)) {
    stop("parameter ranges not reasonable")
  }

  i = 0
  p_bounds$initial = apply(
    data.frame(p_bounds$min, p_bounds$max), 1,
    function(x) runif(1, x[1], x[2])
  )
  p_best = setNames(p_bounds$initial, p_bounds$name)
  f_best = fn(p_best, ...)
  if (any(is.na(f_best))) {
    stop("'fn' returns NA for initial parameter set")
  }
  if (is.null(names(f_best)) || (any(names(f_best) == ""))) {
    stop("'fn' must return a named vector")
  }

  p_trace = data.frame(matrix(p_best, nrow = 1))
  names(p_trace) = names(p_best)
  f_trace = data.frame(matrix(f_best, nrow = 1))
  names(f_trace) = names(f_best)

  message("                                                                                ")
  message("===============================================================================================")
  message("                                     Running optimization                     ")
  message("===============================================================================================")
  message("* Daily Flow Metrics Displayed                                                   ")

  sim = model_wrapper(p = p_best, ..., return_flow = TRUE)[-(1:365 * 4)]
  nse_best = NSE(sim$sim_flow_cfs, sim$flow_cfs)
  pbias_best = pbias(sim$sim_flow_cfs, sim$flow_cfs)
  R2_best = rPearson(sim$sim_flow_cfs, sim$flow_cfs)^2
  kge_best = KGE(sim$sim_flow_cfs, sim$flow_cfs)

  message(
    "iter:", format(i, width = nchar(t_iter) + 1, justify = "right"),
    "  Fbest:", format(round(f_best, ifelse(f_best <= -100, 2, 3)), width = 9, nsmall = 3, justify = "right"),
    "  Piter_Len:", format(as.integer(1), width = 6, nsmall = 2, justify = "right"),
    "  Pbias:", format(round(pbias_best, 2), width = 8, nsmall = 2, justify = "right"), "%",
    "  R2:", format(round(R2_best, 2), width = 6, nsmall = 2, justify = "right"),
    "  NSE:", format(round(nse_best, 2), width = 6, nsmall = 2, justify = "right"),
    "  KGE:", format(round(kge_best, 2), width = 6, nsmall = 2, justify = "right")
  )

  worker_seeds_list = list()

  while (i < t_iter) {
    if (t_iter == 5000) {
      if (i < round(2 / 5 * t_iter, -2)) {
        p_iter = 1000
      } else if (i < round(7 / 10 * t_iter, -2)) {
        p_iter = 500
      } else if (i < round(9 / 10 * t_iter, -2)) {
        p_iter = 100
      } else {
        p_iter = 10
      }
    } else {
      if (i < round(2 / 5 * t_iter, -2)) {
        p_iter = 1000
      } else if (i < round(1 / 2 * t_iter, -2)) {
        p_iter = 500
      } else if (i < round(4 / 5 * t_iter, -2)) {
        p_iter = 100
      } else {
        p_iter = 10
      }
    }

    ep_dds_results = clusterCall(
      cl = my_cluster,
      dds,
      fn = model_wrapper,
      p_bounds = p_bounds[, c("name", "max", "min")],
      f_best = f_best,
      p_best = p_best,
      f_trace = f_trace,
      p_trace = p_trace,
      c_iter = i,
      t_iter = t_iter,
      p_iter = p_iter,
      r = 0.2,
      p_names = p_names,
      dt_hours = dt_hours,
      default_pars = default_pars,
      obs_daily = obs_daily,
      obs_inst = obs_inst,
      forcing_raw = forcing_raw,
      upflow = upflow,
      obj_fun = obj_fun,
      n_zones = n_zones,
      cu_zones = cu_zones
    )

    f_best_values = sapply(ep_dds_results, function(x) x$f_best)
    par_best = which.min(f_best_values)
    f_best = ep_dds_results[[par_best]]$f_best
    p_best = ep_dds_results[[par_best]]$p_best
    p_trace = ep_dds_results[[par_best]]$p_trace
    f_trace = ep_dds_results[[par_best]]$f_trace

    worker_seeds = lapply(ep_dds_results, function(x) x$seed)
    worker_seeds_list[[as.character(i)]] = unlist(worker_seeds)

    i = i + p_iter
    nextRNGStream(stream)

    if (i %% 100 == 0) {
      sim = model_wrapper(p = p_best, ..., return_flow = TRUE)[-(1:365 * 4)]

      nse_best = NSE(sim$sim_flow_cfs, sim$flow_cfs)
      pbias_best = pbias(sim$sim_flow_cfs, sim$flow_cfs)
      R2_best = rPearson(sim$sim_flow_cfs, sim$flow_cfs)^2
      kge_best = KGE(sim$sim_flow_cfs, sim$flow_cfs)

      message(
        "iter:", format(i, width = nchar(t_iter) + 1, justify = "right"),
        "  Fbest:", format(round(f_best, ifelse(f_best <= -100, 2, 3)), width = 9, nsmall = 3, justify = "right"),
        "  Piter_Len:", format(as.integer(p_iter), width = 6, nsmall = 2, justify = "right"),
        "  Pbias:", format(round(pbias_best, 2), width = 8, nsmall = 2, justify = "right"), "%",
        "  R2:", format(round(R2_best, 2), width = 6, nsmall = 2, justify = "right"),
        "  NSE:", format(round(nse_best, 2), width = 6, nsmall = 2, justify = "right"),
        "  KGE:", format(round(kge_best, 2), width = 6, nsmall = 2, justify = "right")
      )
    }
  }
  stopCluster(cl = my_cluster)
  return(list(
    f_best = f_best, p_best = p_best, f_trace = f_trace, p_trace = p_trace, seeds = worker_seeds_list
  ))
}

#' Dynamically Dimensioned Search (DDS)
#'
#' Implementation of the DDS algorithm for stochastic optimization. The algorithm
#' gradually shifts from global to local search.
#'
#' @author David Kneis \email{david.kneis@@tu-dresden.de}
#'   https://github.com/dkneis/mcu/blob/master/R/dds.r
#'
#' @references Tolson, B. A. and Shoemaker, C. A. (2007): Dynamically
#'   dimensioned search algorithm for computationally efficient watershed model
#'   calibration, Water Resources Research, 43, W01413,
#'   doi:10.1029/2005WR004723.
#'
#' @param fn Objective function to minimize
#' @param p_bounds Data frame with columns name, max, min
#' @param f_best Current best objective function value
#' @param p_best Current best parameter set
#' @param f_trace Data frame of objective function trace
#' @param p_trace Data frame of parameter trace
#' @param c_iter Current iteration count
#' @param t_iter Total iterations
#' @param p_iter Iterations per parallel chunk
#' @param r Perturbation parameter
#' @param ... Additional arguments passed to fn
#' @return List with f_best, p_best, f_trace, p_trace, seed
#' @export
dds = function(fn, p_bounds, f_best, p_best, f_trace, p_trace, c_iter,
               t_iter = 10000, p_iter = 100, r = 0.2, ...) {
  i = 1
  worker_seed = globalenv()$.Random.seed

  while (i < (p_iter + 1)) {
    inds_perturb = which(runif(nrow(p_bounds)) <= (1 - log(i + c_iter) / log(t_iter)))
    if (length(inds_perturb) == 0) {
      inds_perturb = sample.int(n = nrow(p_bounds), size = 1)
    }

    p_new = p_best
    p_new[inds_perturb] = p_best[inds_perturb] +
      r * (p_bounds$max[inds_perturb] - p_bounds$min[inds_perturb]) *
        rnorm(n = length(inds_perturb), mean = 0, sd = 1)

    inds_out = inds_perturb[p_new[inds_perturb] < p_bounds$min[inds_perturb]]
    if (length(inds_out) > 0) {
      p_new[inds_out] = p_bounds$min[inds_out] + (p_bounds$min[inds_out] - p_new[inds_out])
      inds_out = inds_out[p_new[inds_out] > p_bounds$max[inds_out]]
      if (length(inds_out) > 0) {
        p_new[inds_out] = p_bounds$min[inds_out]
      }
    }
    inds_out = inds_perturb[p_new[inds_perturb] > p_bounds$max[inds_perturb]]
    if (length(inds_out) > 0) {
      p_new[inds_out] = p_bounds$max[inds_out] - (p_new[inds_out] - p_bounds$max[inds_out])
      inds_out = inds_out[p_new[inds_out] < p_bounds$min[inds_out]]
      if (length(inds_out) > 0) {
        p_new[inds_out] = p_bounds$max[inds_out]
      }
    }

    f_new = fn(p_new, ...)
    if (!is.na(f_new[1])) {
      if (f_new[1] <= f_best[1]) {
        f_best = f_new
        p_best = p_new
      }
    }

    i = i + 1
    p_trace = rbind(p_trace, p_best)
    f_trace = rbind(f_trace, f_best)
  }
  return(list(
    f_best = f_best, p_best = p_best, f_trace = f_trace, p_trace = p_trace, seed = worker_seed
  ))
}
