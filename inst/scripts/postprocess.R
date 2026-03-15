#!/usr/bin/env Rscript

# CLI wrapper for autocalbr::postprocess_results()
# Usage: Rscript postprocess.R --dir <path> [--basins <names>] [--run <dirs>]

library(argparser)
library(autocalbr)

parser = arg_parser("Auto-calibration postprocessor", hide.opts = TRUE)
parser = add_argument(parser, "--dir", help = "Input directory path containing basin directories")
parser = add_argument(parser, "--basins", default = NA_character_, help = "Basins to run", nargs = Inf)
parser = add_argument(parser, "--run", default = NA_character_, help = "Output directories to postprocess", nargs = Inf)

args = parse_args(parser)

postprocess_results(
  dir = args$dir,
  basins = args$basins,
  run = args$run
)
