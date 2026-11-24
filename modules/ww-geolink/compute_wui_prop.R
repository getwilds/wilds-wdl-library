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

calculate_wui_proportions <- function(
    buffers,
    wui,
    id_col,
    year_cols,
    area_crs = albers
  ) {
    
    # Keep only the buffer identifier and geometry.
    # Use an internal identifier so the remaining code works
    # regardless of the identifier's original column name.
    buffers_area <- buffers %>%
      select(all_of(id_col)) %>%
      rename(buffer_id = all_of(id_col)) %>%
      st_transform(area_crs) %>%
      st_make_valid()
    
    # Each buffer must have a unique, nonmissing identifier.
    stopifnot(
      !anyNA(buffers_area$buffer_id),
      !anyDuplicated(buffers_area$buffer_id)
    )
    
    # Keep only the WUI classification fields and geometry.
    wui_area <- wui %>%
      select(all_of(unname(year_cols))) %>%
      st_transform(area_crs) %>%
      st_make_valid()
    
    # Record the total area of each buffer before intersection.
    buffer_areas <- buffers_area %>%
      mutate(buffer_area_m2 = as.numeric(st_area(geometry))) %>%
      st_drop_geometry()
    
    # Retain only WUI polygons that intersect at least one buffer.
    # This reduces the size of the subsequent overlay.
    wui_area <- st_filter(wui_area, buffers_area)
    
    # Clip the WUI polygons to each buffer.
    # Overlapping buffers remain separate because they retain
    # their individual buffer IDs.
    pieces <- st_intersection(buffers_area, wui_area)
    
    # Measure each clipped piece, then remove the geometry.
    # Zero-area intersections, such as boundary touches, contribute
    # no area and are removed.
    pieces_table <- pieces %>%
      mutate(piece_area_m2 = as.numeric(st_area(geometry))) %>%
      st_drop_geometry() %>%
      filter(piece_area_m2 > 0)
    
    # Convert the four WUI columns to long format.
    # Each intersected piece now has one record per year.
    pieces_long <- pieces_table %>%
      pivot_longer(
        cols = all_of(unname(year_cols)),
        names_to = "wui_field",
        values_to = "wui_code"
      ) %>%
      mutate(
        year = as.integer(
          names(year_cols)[match(wui_field, unname(year_cols))]
        ),
        wui_code = as.integer(as.character(wui_code))
      )
    
    # Sum intersection area for each known WUI category.
    # Missing or unexpected codes are not treated as non-WUI.
    class_areas <- pieces_long %>%
      filter(wui_code %in% c(0L, 1L, 2L)) %>%
      group_by(buffer_id, year, wui_code) %>%
      summarise(
        area_m2 = sum(piece_area_m2),
        .groups = "drop"
      )
    
    # Explicitly include every buffer, year, and category.
    # An absent category receives area = 0.
    result <- expand_grid(
      buffer_id = buffer_areas$buffer_id,
      year = as.integer(names(year_cols)),
      wui_code = 0:2
    ) %>%
      left_join(
        class_areas,
        by = c("buffer_id", "year", "wui_code")
      ) %>%
      mutate(area_m2 = replace_na(area_m2, 0)) %>%
      left_join(buffer_areas, by = "buffer_id") %>%
      group_by(buffer_id, year) %>%
      mutate(
        classified_area_m2 = sum(area_m2),
        
        # Fraction of the total buffer with a known classification.
        coverage_prop = classified_area_m2 / buffer_area_m2,
        
        # Main measure: category area / entire buffer area.
        # Return NA if the buffer has no classified coverage.
        prop_buffer = if_else(
          classified_area_m2 > 0,
          area_m2 / buffer_area_m2,
          NA_real_
        ),
        
        # Alternative measure: category area / classified area.
        prop_classified = if_else(
          classified_area_m2 > 0,
          area_m2 / classified_area_m2,
          NA_real_
        ),
        
        wui_class = case_when(
          wui_code == 0L ~ "non_wui",
          wui_code == 1L ~ "intermix",
          wui_code == 2L ~ "interface"
        )
      ) %>%
      ungroup() %>%
      select(
        buffer_id, year, wui_code, wui_class,
        area_m2, buffer_area_m2, classified_area_m2,
        coverage_prop, prop_buffer, prop_classified
      )
    
    return(result)
  }