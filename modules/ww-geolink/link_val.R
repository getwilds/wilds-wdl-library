#!/usr/bin/env Rscript
library(optparse)
library(terra)
library(sf)
library(data.table)

option_list <- list(
  make_option("--points", dest="points", type="character", help="Path to points CSV (patientID, longitude, latitude)"),
  make_option("--shapefile", dest="shapefile", type="character", help="Path to shapefile"),
  #make_option("--buffer", dest="buffer", type="numeric", default=0.0, help="Buffer distance in meters"),
  make_option("--fun", dest="fun", type="character", default="mean", help="Summary function"),
  make_option("--out", dest="out", type="character", help="Output CSV path")
)
opt <- parse_args(OptionParser(option_list=option_list))