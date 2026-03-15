# Written by Cameron Bracken and Geoffrey Walters (2025)
# Please see the LICENSE file for license information

#' @importFrom stats quantile
#' @importFrom dplyr filter
#' @importFrom hydroGOF NSE pbias rPearson KGE KGElf KGEnp
NULL

# Instructions for Creating Objective Functions in the Calibration Program
#
# Below are the core guidelines for defining objective functions used by the
# calibration program:
#
# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# DEVIATION FROM THESE NAMING CONVENTION MAY RESULT IN UNEXPECTED RESULTS
# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#
# objective function naming convention is as follows:
#           <daily_metric>_<inst_metric>_obj
#
# 1. Clear Naming:
#    - Name your objective function explicitly so that other calibrators can
#      easily understand the general construct of the metric being used for
#      daily or subdaily data.
#
#    - The name must always end with "_obj" (e.g., nse_obj or custom_metric_obj).
#
# 2. Function Inputs:
#    - Your function must accept the following inputs: results_daily, results_inst.
#    - These inputs represent daily and instantaneous (subdaily) results,
#      respectively.
#
# 3. Optimization Direction:
#    - The optimizer minimizes the objective function score.
#    - For metrics like NSE or KGE, reverse their sign (e.g., multiply by -100)
#      to ensure the optimizer works correctly.
#
# 4. Weighting Considerations:
#    - Experiment with adjusting the weights of individual metrics within your
#      objective function.
#    - Consider the relative importance of daily versus instantaneous (subdaily)
#      data when assigning weights.
#
# 5. Filtering Considerations:
#    - Experiment with filtering out data based on threshold/quantiles
#    - Filters can also be applied to focus on certain times of the year
#
# Available Metrics (sign has already been reversed for all of these functions)
# nse_fun = Nash-Sutcliffe Efficiency
# lognse_fun = Log Nash-Sutcliffe Efficiency
# kge_fun = Kling-Gupta Efficiency (Kling et al. 2012)
# kgelf_fun = Kling-Gupta Efficiency (Kling et al. 2012) - low flow focus
# npbias_fun = 1-abs(%bias)/100
# r2_fun =  correlation correlation coefficient (r^2)
#
# Examples of Objective Function Names:
#
# 1. NSE for daily data and KGE for instantaneous data
#
#    nse_kge_obj
#
# 2. NSE + logNSE for daily data and no instantaneous data
#    "NULL" specifies that instantaneous data is not used.
#
#    nselognse_NULL_obj
#
# 3. No daily data and KGE for instantaneous data
#    "NULL" specifies that daily data is not used.
#
#    NULL_kge_obj
#
# 4. NSE for daily data and KGE with a 95th percentile focus for instantaneous data
#    "th" specifies the use of percentiles.
#
#    nse_kge95th_obj
#
# 4. KGE for daily data and NPBIAS with a 1,000 cfs focus for instantaneous data
#    "q" specifies the use of a flow threshold.
#
#    kge_npbias1000q_obj
#
# 5. NPBias for daily data (May-July) and KGE with a 95th percentile focus for
#    instantaneous data.
#    Months are specified with leading zeros and followed by "m".
#    "th" specifies the use of percentiles.
#
#    npbias050607m_kge95th_obj
#
# 6. NSE for daily data (weighted 25%) and KGE for instantaneous data (weighted 75%)
#    "W" specifies weighting as a fraction. Ensure that Daily W + Inst W = 1.
#
#    nse.25W_kge.75W_obj
#
# 7. Combined daily metrics: 0.2 NSE + 0.8 logNSE (weighted 40% overall)
#    and KGE for instantaneous data (weighted 60%)
#    "w" specifies the weighting between daily metrics (as fractions).
#    "W" specifies the weighting between daily and instantaneous data (as fractions).
#    Ensure that Daily W + Inst W = 1 and Daily metric#1 w + Daily metric#2 w = 1.
#
#    nse.2wlognse.8w.4W_kge.6W_obj
#
# Note:
# If no "W" or "w" appears in the function name, it is assumed that no weighting
# is used.

###############################################################################
#################### standard/example objective functions #####################
###############################################################################

#' NSE + log-NSE daily, no instantaneous objective function
#' @param results_daily Daily results data frame with sim_flow_cfs and flow_cfs columns
#' @param results_inst Instantaneous results (unused)
#' @return Objective function score (minimized)
#' @export
nselognse_NULL_obj = function(results_daily, results_inst) {
  return(nse_fun(results_daily) + lognse_fun(results_daily))
}

#' NSE + normalized PBIAS daily objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
nsenpbias_NULL_obj = function(results_daily, results_inst) {
  return(nse_fun(results_daily) + npbias_fun(results_daily))
}

#' KGE daily objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
kge_NULL_obj = function(results_daily, results_inst) {
  return(kge_fun(results_daily))
}

#' NSE + log-NSE instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
NULL_nselognse_obj = function(results_daily, results_inst) {
  return(nse_fun(results_inst) + lognse_fun(results_inst))
}

#' KGE instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
NULL_kge_obj = function(results_daily, results_inst) {
  return(kge_fun(results_inst))
}

#' Log-NSE daily + NSE instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
lognse_nse_obj = function(results_daily, results_inst) {
  return(lognse_fun(results_daily) + nse_fun(results_inst))
}

#' Log-NSE daily + KGE instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
lognse_kge_obj = function(results_daily, results_inst) {
  return(lognse_fun(results_daily) + kge_fun(results_inst))
}

#' Log-NSE daily + R-squared instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
lognse_r2_obj = function(results_daily, results_inst) {
  return(lognse_fun(results_daily) + r2_fun(results_inst))
}

#' KGE low-flow daily + KGE instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
kgelf_kge_obj = function(results_daily, results_inst) {
  return(kgelf_fun(results_daily) + kge_fun(results_inst))
}

#' Log-NSE daily + normalized PBIAS 95th percentile instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
lognse_npbias95th_obj = function(results_daily, results_inst) {
  daily_obj = lognse_fun(results_daily)

  filter_th = 0.95
  inst_obj = npbias_fun(results_inst |>
    filter(quantile(flow_cfs, filter_th, na.rm = TRUE) < flow_cfs))

  return(daily_obj + inst_obj)
}

#' KGE daily + normalized PBIAS >2000 cfs instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
kge_npbias2000q_obj = function(results_daily, results_inst) {
  daily_obj = kge_fun(results_daily)

  inst_obj = npbias_fun(results_inst |>
    filter(2000 < flow_cfs))

  return(daily_obj + inst_obj)
}

#' Normalized PBIAS May-July daily + KGE instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
npbias050607m_kge_obj = function(results_daily, results_inst) {
  filter_mths = c(5, 6, 7)
  daily_obj = npbias_fun(results_daily |>
    filter(month %in% filter_mths))

  inst_obj = kge_fun(results_inst)

  return(daily_obj + inst_obj)
}

#' Weighted NSE/log-NSE daily + normalized PBIAS 99th percentile instantaneous
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
nse.25wlognse.75w_npbias99th_obj = function(results_daily, results_inst) {
  daily_obj = 0.25 * nse_fun(results_daily) +
    0.75 * lognse_fun(results_daily)

  filter_th = 0.99
  inst_obj = npbias_fun(results_inst |>
    filter(quantile(flow_cfs, filter_th, na.rm = TRUE) < flow_cfs))

  return(daily_obj + inst_obj)
}

#' Weighted log-NSE daily + NSE winter months instantaneous objective function
#' @inheritParams nselognse_NULL_obj
#' @return Objective function score
#' @export
lognse.4W_nse1112010203m.6W_obj = function(results_daily, results_inst) {
  daily_obj = 0.4 * lognse_fun(results_daily)

  filter_mths = c(11, 12, 1, 2, 3)
  inst_obj = 0.6 * nse_fun(results_inst |>
    filter(month %in% filter_mths))

  return(daily_obj + inst_obj)
}

###############################################################################
######## These are metric functions for use in the objective function #########
###############################################################################

#' Nash-Sutcliffe Efficiency metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @return Negative NSE * 100
#' @export
nse_fun = function(result) {
  with(result, NSE(sim_flow_cfs, flow_cfs)) * -100
}

#' Log Nash-Sutcliffe Efficiency metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @return Negative log-NSE * 100
#' @export
lognse_fun = function(result) {
  with(result, NSE(log(sim_flow_cfs + 1), log(flow_cfs + 1))) * -100
}

#' Kling-Gupta Efficiency metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @param s Scaling factors for KGE components
#' @return Negative KGE * 100
#' @export
kge_fun = function(result, s = c(1, 1, 1)) {
  with(result, KGE(sim_flow_cfs, flow_cfs, method = "2012"), s = s) * -100
}

#' Kling-Gupta Efficiency low-flow metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @param s Scaling factors for KGE components
#' @return Negative KGElf * 100
#' @export
kgelf_fun = function(result, s = c(1, 1, 1)) {
  with(result, KGElf(sim_flow_cfs, flow_cfs, method = "2012"), s = s) * -100
}

#' Non-parametric KGE metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @return Negative KGEnp * 100
#' @export
kgenp_fun = function(result) {
  with(result, KGEnp(sim_flow_cfs, flow_cfs)) * -100
}

#' Normalized percent bias metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @return Normalized PBIAS score
#' @export
npbias_fun = function(result) {
  (1 - abs(with(result, pbias(sim_flow_cfs, flow_cfs))) / 100) * -100
}

#' R-squared metric (sign reversed for minimization)
#' @param result Data frame with sim_flow_cfs and flow_cfs columns
#' @return Negative R-squared * 100
#' @export
r2_fun = function(result) {
  with(result, rPearson(sim_flow_cfs, flow_cfs))^2 * -100
}
