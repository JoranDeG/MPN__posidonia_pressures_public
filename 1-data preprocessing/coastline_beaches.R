# ============================================================
# COASTAL URBAN ZONES LAYER PREPARATION
#
# Goal:
# Identify urbanisation / artificial land use within 100 m
# of the Mediterranean coastline.
#
# Inputs:
#   1. EU Coastal Zones land-use map
#   2. World EEZ
#   3. Natural Earth coastline
#
# Outputs:
#   1. Coastal construction layer
#   2. Beach layer
#
# CRS:
#   EPSG:3035 (ETRS89-extended / LAEA Europe)
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

library(terra)


# ============================================================
# 2. FILES
# ============================================================

Coastalfile <- "datasets/coastalconstruction/Coastal_MED.gpkg"
eezfile <- "datasets/EEZ_land_union_v4_202410/EEZ_land_union_v4_202410.shp"
coastfile <- "datasets/coastline/ne_10m_coastline/ne_10m_coastline.shp"


# ============================================================
# 3. LOAD DATA
# ============================================================

buildings <- vect(Coastalfile)
eez <- vect(eezfile)
coast <- vect(coastfile)


# ============================================================
# 4. CHECK ORIGINAL CRSs
# ============================================================

crs(buildings)
crs(eez)
crs(coast)


# ============================================================
# 5. TARGET CRS
# ============================================================

target_crs <- "EPSG:3035"


# ============================================================
# 6. PROJECT DATA TO EPSG:3035
# ============================================================

# Coastal Zones dataset is already EPSG:3035,
# but make this explicit/check it.

if (!same.crs(buildings, target_crs)) {
  buildings <- project(
    buildings,
    target_crs
  )
}

# EEZ is normally EPSG:4326
if (!same.crs(eez, target_crs)) {
  eez <- project(
    eez,
    target_crs
  )
}

# Natural Earth coastline is normally EPSG:4326
if (!same.crs(coast, target_crs)) {
  coast <- project(
    coast,
    target_crs
  )
}


# ============================================================
# 7. CHECK FINAL CRSs
# ============================================================

crs(buildings)
crs(eez)
crs(coast)


construction <- buildings[
  buildings$CODE_3_18 %in% c(
    111, 112,     # urbanisation
    121, 122,     # industry / transport
    123,          # ports
    124           # airports
  ),
]

nrow(construction)

sort(
  table(construction$CODE_3_18),
  decreasing = TRUE
)

# ============================================================
# COASTLINE — RESTRICT TO MEDITERRANEAN STUDY AREA
# ============================================================

coast_med <- crop(
  coast,
  ext(construction) + 100
)

nrow(coast_med)
ext(coast_med)


# ============================================================
# 1000 m COASTAL BUFFER
# ============================================================

coast_100m <- buffer(
  coast_med,
  width = 1000
)

nrow(coast_100m)

coast_100m <- aggregate(coast_100m)

nrow(coast_100m)

# ============================================================
# SAVE FILTERED CONSTRUCTION
# ============================================================

writeVector(
  construction,
  "processed_datasets/coastalconstruction/construction_urban_roads_industry_3035.gpkg",
  overwrite = TRUE
)

# ============================================================
# SAVE 100 m COASTAL BUFFER
# ============================================================

writeVector(
  coast_100m,
  "processed_datasets/coastalconstruction/coast_1000m_buffer_3035.gpkg",
  overwrite = TRUE
)
# ============================================================
# CLIP CONSTRUCTION TO 1000 m COASTAL BUFFER
# ============================================================

coast_100m <- aggregate(coast_100m)  # single dissolved polygon, simpler for predicates

hit    <- is.related(construction, coast_100m, "intersects")
inside <- is.related(construction, coast_100m, "within")

construction_in   <- construction[inside, ]
construction_edge <- construction[hit & !inside, ]

edge_clipped <- terra::intersect(construction_edge, coast_100m)
construction_coastal <- rbind(construction_in, edge_clipped)

# Save clipped construction
writeVector(
  construction_coastal,
  "processed_datasets/coastalconstruction/Construction_urban_CLIPPEDTOCOAST.gpkg",
  overwrite = TRUE
)

# Check number of features
nrow(construction_coastal)

####FILTERING FOR BEACHES


##load cropped dataset

# ============================================================
# 1. LOAD COASTAL DATA
# ============================================================

coastal <- vect("datasets/coastalconstruction/Coastal_MED.gpkg")

# Basic checks
nrow(coastal)
names(coastal)
crs(coastal)

# ============================================================
# 2. INSPECT CLASSIFICATION
# ============================================================

head(coastal)

summary(coastal)

sort(
  table(coastal$CODE_3_18),
  decreasing = TRUE
)

# ============================================================
# BEACH LAYER
# 6211 = Sandy beaches
# 6212 = Shingle beaches
# ============================================================

beaches <- coastal[
  coastal$CODE_4_18 %in% c(6211, 6212),
]

# Check
nrow(beaches)

sort(
  table(beaches$CODE_4_18),
  decreasing = TRUE
)


# PROJECT TO EPSG:3035
# ============================================================

beaches_3035 <- project(
  beaches,
  "EPSG:3035"
)

# Checks
crs(beaches_3035)
nrow(beaches_3035)
sum(!is.valid(beaches_3035))

writeVector(
  beaches_3035,
  "processed_datasets/beaches/beaches_med_3035.gpkg",
  overwrite = TRUE
)