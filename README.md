# Posidonia oceanica in the EU Mediterranean: pressure grid and quick-win conservation areas

R workflow that combines expert survey weights with nine human-pressure layers on a 4 × 4 km grid (EPSG:3035) to find where pressure reduction would give the largest, most feasible gains for *Posidonia oceanica*. Results are computed for the whole EU and for each EU Mediterranean country.

Pressures: wastewater, desalination, finfish aquaculture, ports, river mouths, trawling, beaches, coastal construction, anchoring.

## Structure

Run everything from the project root (an `.Rproj` is recommended; the Rmd uses `here::here()`).

```
analysis_survey.R                  # 1. survey weights
coastline_beaches.R                # 2a. construction + beach layers
Rivermap.R                         # 2b. river-mouth points
Posidonia_quickwin_analysis_V2.Rmd # 3. grid, scoring, spatial analysis, sensitivity
datasets/                          # raw inputs (section 2)
processed_datasets/                # intermediate layers written by the scripts
analysis_survey/                   # survey figures and tables
GridProcessing/                    # raw and scored grids
output_spatial_analysis/<run_tag>/ # statistics, tables, figures per configuration
output_maps/                       # final maps and GeoPackages
```

## Requirements

R ≥ 4.2 with `readxl`, `dplyr`, `tidyr`, `ggplot2`, `boot`, `terra`, `sf`, `spdep`, `tidyterra`, `rnaturalearth`, `biscale`, `patchwork`, `here`, `knitr`, `rmarkdown` (plus LaTeX for PDF output). GDAL with the OpenFileGDB driver is needed for `.gdb` files. The first knit downloads Natural Earth city labels (set `show_cities <- FALSE` to skip).

## 2. Input data

Fill in the `TODO` cells. Paths are relative to the project root.

| # | Dataset | Path | Used for | Source / version / access date / licence |
|---|---|---|---|---|
| 1 | Expert survey | `datasets/survey/Posidonia pressure MPN weighting.xlsx` | Impact and feasibility weights. Columns 6–14 impact (9 pressures), 15–22 feasibility (8, no desalination), 23–24 confidence; column 5 country (blank = Türkiye) | TODO (n respondents, date) |
| 2 | Posidonia distribution | `datasets/posidonia/Posidonia_oceanica_Mediterranean.gdb` (layer of same name) | Defines grid cells; cover % per cell | TODO |
| 3 | EEZ + land union v4 (2024-10) | `datasets/EEZ_land_union_v4_202410/EEZ_land_union_v4_202410.shp` | EU mask and country per cell (`ISO_TER1`); Mediterranean mask for rivers (`ISO_SOV1`) | TODO (Marine Regions; add DOI) |
| 4 | Natural Earth coastline 1:10m | `datasets/coastline/ne_10m_coastline/ne_10m_coastline.shp` | Coastal buffers (500 m rivers, 1000 m construction) | Natural Earth, public domain; TODO version |
| 5 | EU Coastal Zones land cover/use | `datasets/coastalconstruction/Coastal_MED.gpkg` | Construction (`CODE_3_18` = 111, 112, 121–124); beaches (`CODE_4_18` = 6211, 6212) | TODO (likely Copernicus Coastal Zones 2018; confirm; how was it cut to the Med?) |
| 6 | HydroRIVERS v1.0 Europe | `datasets/rivers/HydroRIVERS_v10_eu.gdb` | River mouths (`NEXT_DOWN == 0`, ≤ 500 m from coast) | HydroSHEDS (Lehner & Grill 2013); TODO access date |
| 7 | Trawling effort raster | `datasets/trawling/F6 - georeferenced.tif` | Trawling (hours), ~0.2° resolution, read at cell centroid | TODO (original publication, unit, period, georeferencing method) |
| 8 | Wastewater treatment plants | `datasets/wastewater treatment/EMODnet_HA_WasteDisposal_UWWTD_TreatmentPlants_20250821/…Locations_20250821.shp` | Count per cell (ID `uwwCode`, 5 km) | EMODnet Human Activities; TODO DOI, filters applied |
| 9 | Desalination plants | `datasets/desalination plants/desalination.gdb` | Count per cell (ID `ID`, 5 km) | TODO |
| 10 | Main ports | `datasets/ports/EMODnet_HA_MainPorts_Traffic_20251210/EMODnet_HA_MainPorts_Ports2025_20251210.shp` | Count per cell (ID `PORT_ID`, 5 km) | EMODnet Human Activities; TODO DOI |
| 11 | Finfish aquaculture | `datasets/finfish/finfish.gdb` | Count per cell (ID `SITE_ID`, 5 km) | TODO |
| 12 | Anchoring | `datasets/anchoring/raster_ancoraggi_finale.gdb` | `total_hour` summed per cell | TODO (origin, AIS?, period, unit) |

Natural Earth countries and populated places are downloaded automatically and used only for map backdrops.

**Derived layers** (written by the scripts):

| File | Written by | Read by |
|---|---|---|
| `processed_datasets/output_survey/survey_weights.csv` | `analysis_survey.R` | Rmd |
| `processed_datasets/coastalconstruction/Construction_urban_CLIPPEDTOCOAST.gpkg` | `coastline_beaches.R` | Rmd |
| `processed_datasets/beaches/beaches_med_3035.gpkg` | `coastline_beaches.R` | Rmd |
| `processed_datasets/rivers/mediterranean_river_mouths.gpkg` | `Rivermap.R` | Rmd |
| `GridProcessing/grid_4km_seagrass_pressures_raw.gpkg` | Rmd Stage 1 | Rmd Stage 2 |

## Running

```r
source("analysis_survey.R")      # survey weights
source("coastline_beaches.R")    # construction + beaches
source("Rivermap.R")             # river mouths

# Rmd: first run builds the raw grid (slow)
rmarkdown::render("Posidonia_quickwin_analysis_V2.Rmd",
                  params = list(run_pipeline = TRUE, exclude_pressures = "trawl"))
# later runs reuse it (fast)
rmarkdown::render("Posidonia_quickwin_analysis_V2.Rmd",
                  params = list(run_pipeline = FALSE, exclude_pressures = ""))
```

Each pressure configuration writes to its own `output_spatial_analysis/<run_tag>/` folder (`all_pressures` or `excl_trawl`, etc.).

## Method

Per cell and pressure *i* (intensities and Posidonia cover scaled 0–1 by the EU maximum):

- impact *i* = Posidonia score × intensity *i* × impact weight *i*
- recoverable *i* = impact *i* × feasibility weight *i*
- **quick-win score** = Σ recoverable; **ease** = quick-win / Σ impact; **lead action** = largest recoverable pressure

Weights come from survey means: impact normalised to sum to 1, feasibility = mean / 5 (desalination gets the mean of the others).

Spatial analysis (EU and per country): Moran's I, Getis-Ord Gi\* (12 km, rank-based, BH-corrected), moving windows (8/16/32 km), priority areas (top-quartile 16 km window mean and high-priority share, ≥ 3 contiguous cells), bivariate ease × impact classes. Sensitivity: alternative weights, feasibility scalings and intensity transformations, Monte Carlo weight perturbation (±50%, 500 runs), and a delineation-parameter grid.

## Key parameters

| Parameter | Default | Meaning |
|---|---|---|
| `run_pipeline` | `true` | Rebuild the raw grid |
| `exclude_pressures` | `"trawl"` | Comma-separated keys; `""` = all |
| `moran_nsim` | 999 | Moran's I permutations |
| `feasibility_scaling` | `"mean5"` | or `minus1over4`, `squared` |
| `gi_distance_km` / `delineation_km` | 12 / 16 | Gi\* band / window for delineation |
| `min_area_cells` | 3 | Smallest priority area |

All other settings are in the `config` chunk. New pressures are added in `pressure_registry`.

## Outputs

- `analysis_survey/`: weight tables, bootstrap CIs, region comparison, 3 figures
- `GridProcessing/`: raw and scored grids
- `output_spatial_analysis/<run_tag>/`: per-scope GeoPackages, Moran's I, priority-area tables, figures, `sensitivity/` results
- `output_maps/<scope>/`: final PDF/PNG maps and `<scope>_quickwin_analysis.gpkg`

## Known issues to check

1. `coastline_beaches.R` says "100 m" in comments and variable names but buffers by **1000 m**.
2. The Rmd text says `run_pipeline` defaults to `FALSE`; the YAML sets `true`.
3. The R scripts don't create output folders; create `analysis_survey/` and the `processed_datasets/*` subfolders first.
4. Beaches are not clipped to the coastal buffer; construction is.

## Authors, licence, citation

TODO. Input datasets keep their original licences (see section 2).