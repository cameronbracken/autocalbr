#!/usr/bin/env Rscript

# CLI wrapper for autocalbr::run_calibration()
# Usage: Rscript run-controller.R --dir <path> --basin <name> [options]

library(argparser)
library(autocalbr)

parser = arg_parser("Auto-calibration run controller", hide.opts = TRUE)
parser = add_argument(parser, "--dir", help = "Input directory path")
parser = add_argument(parser, "--basin", help = "Basin name")
parser = add_argument(parser, "--objfun", default = "nselognse_NULL", help = "Objective function name")
parser = add_argument(parser, "--optimizer", default = "edds", help = "Optimizer to use {edds [default]}")
parser = add_argument(parser, "--cvfold", default = NA_integer_, help = "CV fold to run (integer 1-4)")
parser = add_argument(parser, "--num_cores", default = "FULL", help = "Number of cores to allocate for run, FULL uses all available cores -2")
parser = add_argument(parser, "--por", flag = TRUE, help = "Do a period of record run [default]")
parser = add_argument(parser, "--overwrite", flag = TRUE, help = "Don't create new results dir, overwrite the first existing one", short = "-ov")
parser = add_argument(parser, "--lite", flag = TRUE, help = "Testing run with 1/2 the total optimizer iterations")

args = parse_args(parser)

run_calibration(
  dir = args$dir,
  basin = args$basin,
  objfun = args$objfun,
  optimizer = args$optimizer,
  cvfold = args$cvfold,
  num_cores = args$num_cores,
  por = args$por,
  overwrite = args$overwrite,
  lite = args$lite
)
