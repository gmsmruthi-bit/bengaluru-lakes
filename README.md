# Where Bengaluru's lakes went

**Live site:** https://gmsmruthi-bit.github.io/bengaluru-lakes/

A satellite study of how Bengaluru's lakes changed between 1989 and 2025, built from 561 Landsat scenes in Google Earth Engine and presented as a scrolling map story.

![Lake status map](results/lake_status_check_map.png)

## Key findings (first pass, accuracy check in progress)

| | |
|---|---|
| Lake bed, 1989–98 | **3,412 ha** |
| Lake bed, 2005–12 (low point) | **1,885 ha** (−45%) |
| Lake bed, 2019–25 | **2,677 ha** (−22% vs 1989–98) |
| Water bodies ≥ 2 ha traced | 262: 137 stable, 61 shrunk, 42 lost, 22 new |
| Lost lake bed outside Hoskote | 1,350 ha: 843 vegetation, 248 water (per Dynamic World), 236 built up, 24 bare |

- **Small lakes vanished; big lakes shrank.** Lakes under 25 ha were about five times as likely to disappear as larger ones.
- **Drought doesn't explain the 2005–12 low:** that period includes 2005, the wettest year in the 1990–2025 CHIRPS rainfall series.
- **Most lost water turned green, not grey.** "Vegetation" covers both weed-choked water and beds converted to grass or farmland. Separating these is the next step.

## Method

1. **Imagery:** Landsat 5/7/8/9 Collection 2 Level-2 surface reflectance, October–May, with clouds and shadows masked (QA_PIXEL).
2. **Water:** MNDWI = (Green − SWIR1) / (Green + SWIR1) > 0 on every image, using one fixed threshold so periods are comparable.
3. **Lake bed:** for each 30 m pixel, water frequency = water looks ÷ clear looks, per period (1989–98, 1999–2004, 2005–12, 2013–18, 2019–25). A pixel counts as lake bed at ≥ 20% frequency with ≥ 5 clear looks. Slopes > 8° (SRTM) and patches < 5 pixels are removed.
4. **Lake status:** each water body's 2019–25 area compared with its larger 1989–98 or 1999–2004 area. Under 10% = lost, under 70% = shrunk.
5. **Replacement:** the most frequent Dynamic World class (Oct 2023 – May 2025) on lost pixels.
6. **Context:** CHIRPS annual rainfall 1990–2025; JRC Global Surface Water for visual cross-checking.

## Limitations

- Lakes lost before 1989 are outside the satellite record, so the losses here are a minimum.
- Water hyacinth makes open water read as land, so weed-choked lakes such as Bellandur and Varthur may show as shrunk.
- Hoskote is a rain-fed reservoir that swings from about 820 ha to under 10 ha, so it's kept out of the city totals.
- The accuracy assessment (about 300 hand-labelled points) and matching lake names to OpenStreetMap are in progress. Map labels are placed by location.

## Repository

```
index.html, lakes.json        the website (GitHub Pages serves these)
gee/01_water_timeseries.js    Earth Engine: single-season water maps, 1995–2025 and Sentinel-2 2019–25
gee/02_lake_extent_and_status.js  Earth Engine: water frequency, lake status, replacement, rainfall
gee/03_prep_site_data.py      Python: packs the exported rasters into lakes.json
results/                      per-lake status table, period statistics, status map
```

To reproduce, paste the scripts into the [Earth Engine Code Editor](https://code.earthengine.google.com), run them, and export from the Tasks tab.

## Data sources

USGS Landsat Collection 2 · Copernicus Sentinel-2 (with Cloud Score+) · NASA SRTM · Google Dynamic World V1 · CHIRPS (UCSB Climate Hazards Center) · JRC Global Surface Water 1.4. All accessed through Google Earth Engine.

## Next

- Weed cover inside each lake from Sentinel-2 NDVI (choked vs drained)
- Accuracy assessment
- Lake names from OpenStreetMap
- Broken tank cascades traced from SRTM drainage
- Esri StoryMap version

---
Smruthi · MSc Geospatial Data Science and GeoAI, University of Glasgow
