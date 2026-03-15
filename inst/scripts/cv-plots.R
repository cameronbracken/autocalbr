#!/usr/bin/env Rscript

# CLI wrapper for autocalbr::cv_plots()
# Usage: Rscript cv-plots.R --dir <path> [--basins <names>] [--cleanup]

library(argparser)
library(autocalbr)

parser = arg_parser("Create CV Plots", hide.opts = TRUE)
parser = add_argument(parser, "--dir", help = "Input directory path containing basin directories")
parser = add_argument(parser, "--basins", default = NA_character_, help = "Basins to run", nargs = Inf)
parser = add_argument(parser, "--cleanup", flag = TRUE, help = "Option to delete results directories which are not used for CV analysis")

args = parse_args(parser)

cv_plots(
  dir = args$dir,
  basins = args$basins,
  cleanup = args$cleanup
)
