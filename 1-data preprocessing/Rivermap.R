# ============================================================
# RIVER PRESSURE LAYER PREPARATION
#
# Goal:
# Identify river mouths entering the Mediterranean Sea.
#
# Inputs:
#   1. HydroRIVERS Europe
#   2. World EEZ
#   3. Natural Earth coastline
#
# Output:
#   Mediterranean river-mouth points
# ============================================================

library(terra)


# ============================================================
# 1. FILES
# ============================================================

Riversfile <- "datasets/rivers/HydroRIVERS_v10_eu.gdb"
eezfile <- "datasets/EEZ_land_union_v4_202410/EEZ_land_union_v4_202410.shp"
coastfile <- "datasets/coastline/ne_10m_coastline/ne_10m_coastline.shp"


# ============================================================
# 2. LOAD DATA
# ============================================================

rivers <- vect(Riversfile)
eez <- vect(eezfile)
coast <- vect(coastfile)


# ============================================================
# 3. MEDITERRANEAN COUNTRIES
# ============================================================

med_iso3 <- c(
  "ESP", "FRA", "MCO", "ITA", "SVN",
  "HRV", "BIH", "MNE", "ALB", "GRC",
  "TUR", "CYP", "MLT", "SYR", "LBN",
  "ISR", "PSE", "EGY", "LBY", "TUN",
  "DZA", "MAR"
)

eez_med_country <- eez[
  eez$ISO_SOV1 %in% med_iso3,
]


# ============================================================
# 4. BROAD MEDITERRANEAN WINDOW
# ============================================================

med_window <- as.polygons(
  ext(-6, 37, 30, 46),
  crs = crs(eez)
)


# ============================================================
# 5. CREATE MEDITERRANEAN EEZ MASK
# ============================================================

# Crop EEZs to broad Mediterranean window
eez_med <- crop(
  eez_med_country,
  med_window
)

# Exclusion: Bay of Biscay / Atlantic
biscay <- as.polygons(
  ext(-6, 1.9, 43, 46),
  crs = crs(eez)
)

# Exclusion: Black Sea
black_sea <- as.polygons(
  ext(27, 40, 41, 46),
  crs = crs(eez)
)

# Remove excluded regions
eez_med <- erase(
  eez_med,
  biscay
)

eez_med <- erase(
  eez_med,
  black_sea
)

# Check
eez_med
sum(!is.valid(eez_med))


# ============================================================
# 6. PROJECT MEDITERRANEAN MASK
# ============================================================

eez_med_3035 <- project(
  eez_med,
  "EPSG:3035"
)

sum(!is.valid(eez_med_3035))


# ============================================================
# 7. CROP RIVERS TO BROAD MEDITERRANEAN WINDOW
# ============================================================

rivers_med <- crop(
  rivers,
  med_window
)

nrow(rivers_med)


# ============================================================
# 8. FIND TERMINAL RIVER SEGMENTS
# ============================================================

# NEXT_DOWN = 0 means the segment has no downstream
# HydroRIVERS segment

rivers_outlet <- rivers_med[
  rivers_med$NEXT_DOWN == 0,
]

nrow(rivers_outlet)


# ============================================================
# 9. CROP COASTLINE
# ============================================================

coast_med <- crop(
  coast,
  med_window
)


# ============================================================
# 10. PROJECT RIVERS AND COASTLINE
# ============================================================

rivers_outlet_3035 <- project(
  rivers_outlet,
  "EPSG:3035"
)

coast_med_3035 <- project(
  coast_med,
  "EPSG:3035"
)


# ============================================================
# 11. DISSOLVE COASTLINE
# ============================================================

coast_med_3035 <- aggregate(
  coast_med_3035
)


# ============================================================
# 12. CREATE 500 m COASTLINE BUFFER
# ============================================================

coast_buffer_3035 <- buffer(
  coast_med_3035,
  width = 500
)


# ============================================================
# 13. IDENTIFY TERMINAL SEGMENTS NEAR COAST
# ============================================================

mouth_idx <- relate(
  rivers_outlet_3035,
  coast_buffer_3035,
  relation = "intersects"
)

mouth_segments <- rivers_outlet_3035[
  mouth_idx,
]

nrow(mouth_segments)

# ============================================================
# 14. EXTRACT DOWNSTREAM ENDPOINTS
# ============================================================

g <- geom(
  mouth_segments,
  df = TRUE
)

head(g)

mouth_coords <- g[
  !duplicated(g$geom, fromLast = TRUE),
]


mouth_points <- vect(
  mouth_coords[, c("x", "y")],
  geom = c("x", "y"),
  crs = crs(mouth_segments)
)

values(mouth_points) <- values(mouth_segments)

plot(
  coast_med_3035,
  main = "Candidate Mediterranean River Mouths"
)

plot(
  mouth_points,
  add = TRUE,
  pch = 16,
  cex = 0.5
)

# ============================================================
# 16. KEEP ONLY MEDITERRANEAN MOUTHS
# ============================================================

mouth_inside <- relate(
  mouth_points,
  eez_med_3035,
  relation = "intersects"
)

mouth_idx <- apply(
  mouth_inside,
  1,
  any
)

mouths_med <- mouth_points[
  mouth_idx,
]

nrow(mouths_med)


plot(
  eez_med_3035,
  main = "Final Mediterranean River Mouths"
)

plot(
  mouths_med,
  add = TRUE,
  pch = 16,
  cex = 0.5
)

# ============================================================
# 17. SAVE FINAL MEDITERRANEAN RIVER MOUTHS
# ============================================================

writeVector(
  mouths_med,
  "processed_datasets/rivers/mediterranean_river_mouths.gpkg",
  filetype = "GPKG",
  overwrite = TRUE)
  
  file.exists(
    "processed_datasets/rivers/mediterranean_river_mouths.gpkg"
  )
