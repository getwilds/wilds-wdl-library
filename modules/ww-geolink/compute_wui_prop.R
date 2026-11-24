#!/usr/bin/env Rscript
library(optparse)
library(dplyr)
library(lubridate)
library(readr)
library(purrr)
library(tidyr)

option_list <- list(
  make_option("--inputs", dest="inputs", type="character", help="Comma-separated list of daily extract CSVs"),
  make_option("--pctile", dest="pctile", type="numeric", default=0.90, help="Percentile for smoke-wave threshold"),
  make_option("--min_days", dest="min_days", type="integer", default=2, help="Min days for smoke wave"),
  make_option("--weekly_threshold", dest="weekly_threshold", type="numeric", default=5, help="Weekly mean threshold for counting high-exposure weeks"),
  make_option("--lag_years", dest="lag_years", type="integer", default=3, help="Number of prior years averaged for the lagged annual mean"),
  make_option("--out", dest="out", type="character", help="Output CSV path")
)
opt <- parse_args(OptionParser(option_list=option_list))