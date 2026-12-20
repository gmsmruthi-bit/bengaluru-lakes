/*******************************************************************
 * WHERE DID BENGALURU'S LAKES GO?  —  Step 2: Lake extent, status,
 * what replaced lost water, and rainfall context
 * Google Earth Engine (JavaScript Code Editor)
 *
 * Why this replaces the single-season approach (Step 1)
 *  Step 1 found that some years had only 0–1 usable Landsat images,
 *  and total water area mostly followed rainfall. So here:
 *   - Every clear Landsat image (Oct–May, all sensors incl. Landsat-7)
 *     inside a multi-year PERIOD is used
 *   - Each pixel gets a WATER FREQUENCY = share of clear looks that were
 *     water. A pixel that is water >= 20% of the time = lake bed.
 *   - One FIXED MNDWI threshold for every image, so periods compare
 *     fairly (Step 1's Otsu values ranged −0.095 to +0.045)
 *
 * Outputs
 *   Console : images per period, lake-bed area per period, rainfall
 *             chart, area of lost water by what replaced it
 *   Map     : water frequency per period, lake status, lost-water cover
 *   Tasks   : per-lake table (CSV + SHP), frequency + extent rasters,
 *             change/replacement raster
 *******************************************************************/

// ---------------- 0. SETTINGS ----------------
var aoi = ee.Geometry.Rectangle([77.45, 12.82, 77.80, 13.15]);

var THRESH   = 0.0;   // MNDWI > 0 = water (fixed for all images)
var MIN_FREQ = 0.2;   // water in >= 20% of clear looks = lake bed
var MIN_OBS  = 5;     // need >= 5 clear looks to trust a pixel
var MIN_LAKE_HA = 2;  // ignore water bodies smaller than 2 ha

var PERIODS = [
  {id: 'P1', label: '1989–1998', start: '1989-01-01', end: '1999-01-01'},
  {id: 'P2', label: '1999–2004', start: '1999-01-01', end: '2005-01-01'},
  {id: 'P3', label: '2005–2012', start: '2005-01-01', end: '2013-01-01'},
  {id: 'P4', label: '2013–2018', start: '2013-01-01', end: '2019-01-01'},
  {id: 'P5', label: '2019–2025', start: '2019-01-01', end: '2026-01-01'}
];

var BANDS = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2'];
Map.centerObject(aoi, 11);
Map.setOptions('SATELLITE');

// ---------------- 1. HELPER LAYERS ----------------
var flat = ee.Terrain.slope(ee.Image('USGS/SRTMGL1_003')).lt(8);

// ---------------- 2. LANDSAT (all sensors, Oct–May) ----------------
function maskLandsat(img) {
  var qa = img.select('QA_PIXEL');
  return qa.bitwiseAnd(1 << 1).eq(0)
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0));
}
function prepL457(img) {
  return img.select(['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','SR_B7'], BANDS)
    .multiply(0.0000275).add(-0.2).updateMask(maskLandsat(img))
    .copyProperties(img, ['system:time_start']);
}
function prepL89(img) {
  return img.select(['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6','SR_B7'], BANDS)
    .multiply(0.0000275).add(-0.2).updateMask(maskLandsat(img))
    .copyProperties(img, ['system:time_start']);
}
function col(id, prep) {
  return ee.ImageCollection(id).filterBounds(aoi)
    .filter(ee.Filter.lt('CLOUD_COVER', 70))
    .filter(ee.Filter.calendarRange(10, 5, 'month'))   // Oct → May
    .map(prep);
}
// Landsat-7 after 2003 has stripes; the frequency method simply treats
// the stripe gaps as "no look", so it is safe to include.
var landsat = col('LANDSAT/LT05/C02/T1_L2', prepL457)
  .merge(col('LANDSAT/LE07/C02/T1_L2', prepL457))
  .merge(col('LANDSAT/LC08/C02/T1_L2', prepL89))
  .merge(col('LANDSAT/LC09/C02/T1_L2', prepL89));

function toWater(img) {
  var mndwi = img.normalizedDifference(['green', 'swir1']);
  return mndwi.gt(THRESH).rename('w');     // keeps cloud mask
}

// ---------------- 3. PER-PERIOD FREQUENCY + LAKE EXTENT ----------------
function cleanSpecks(binary) {
  var keep = binary.selfMask().connectedPixelCount(10, true).gte(5).unmask(0);
  return binary.and(keep);
}

var results = PERIODS.map(function (p) {
  var c     = landsat.filterDate(p.start, p.end);
  var water = c.map(toWater);
  var freq  = water.mean().rename('freq_' + p.id);        // 0–1
  var nObs  = water.count().rename('nobs_' + p.id);
  var valid = nObs.gte(MIN_OBS);
  var ext   = cleanSpecks(freq.gte(MIN_FREQ).and(valid).and(flat))
                .unmask(0).clip(aoi).rename(p.id).toByte();

  var areaHa = ext.multiply(ee.Image.pixelArea()).divide(1e4)
    .reduceRegion({reducer: ee.Reducer.sum(), geometry: aoi,
                   scale: 30, maxPixels: 1e10}).get(p.id);
  var coverage = valid.unmask(0).reduceRegion({
    reducer: ee.Reducer.mean(), geometry: aoi, scale: 90, maxPixels: 1e10
  }).get('nobs_' + p.id);

  return {
    p: p, freq: freq.clip(aoi), nObs: nObs.clip(aoi), ext: ext,
    stats: ee.Feature(null, {period: p.label, id: p.id, n_images: c.size(),
                             lake_bed_ha: areaHa, pct_area_trusted: coverage})
  };
});

var periodStats = ee.FeatureCollection(results.map(function (r) { return r.stats; }));
print('Per period: images used, lake-bed area, share of area with >= ' +
      MIN_OBS + ' clear looks', periodStats);

print(ui.Chart.feature.byFeature(periodStats, 'period', ['lake_bed_ha'])
  .setChartType('ColumnChart')
  .setOptions({title: 'Lake-bed area (water >= 20% of clear looks), ha',
               legend: 'none', vAxis: {title: 'ha'}}));

// ---------------- 4. RAINFALL CONTEXT (CHIRPS) ----------------
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY');
var rain = ee.FeatureCollection(ee.List.sequence(1990, 2025).map(function (y) {
  y = ee.Number(y);
  var total = chirps.filterDate(ee.Date.fromYMD(y, 1, 1),
                                ee.Date.fromYMD(y.add(1), 1, 1)).sum();
  var mm = total.reduceRegion({reducer: ee.Reducer.mean(), geometry: aoi,
                               scale: 5566}).get('precipitation');
  return ee.Feature(null, {year: y, rain_mm: mm});
}));
print(ui.Chart.feature.byFeature(rain, 'year', ['rain_mm'])
  .setChartType('ColumnChart')
  .setOptions({title: 'Annual rainfall over study area (CHIRPS), mm',
               hAxis: {format: '####'}, legend: 'none'}));

// ---------------- 5. LOST / NEW / STABLE WATER ----------------
// "Early" = lake bed in P1 or P2 (P1 alone may have few images)
var early = results[0].ext.or(results[1].ext);
var late  = results[results.length - 1].ext;
var lateValid = results[results.length - 1].nObs.gte(MIN_OBS).unmask(0);

var lost   = early.and(late.not()).and(lateValid);
var gained = early.not().and(late);
var stable = early.and(late);
var change = lost.multiply(1).add(gained.multiply(2)).add(stable.multiply(3))
  .selfMask().rename('change').toByte();       // 1 lost, 2 new, 3 stable

// ---------------- 6. WHAT REPLACED THE LOST WATER? ----------------
// Dynamic World (10 m) most common class, Oct 2023 – May 2025 dry seasons
var dwMode = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1')
  .filterBounds(aoi).filterDate('2023-10-01', '2025-06-01')
  .filter(ee.Filter.calendarRange(10, 5, 'month'))
  .select('label').reduce(ee.Reducer.mode());
// DW: 0 water,1 trees,2 grass,3 flooded veg,4 crops,5 shrub,6 built,7 bare,8 snow
// -> 1 built over, 2 bare/drained, 3 vegetated (weeds, grass, crops), 4 water by DW
var replaced = dwMode.remap([0, 1, 2, 3, 4, 5, 6, 7, 8],
                            [4, 3, 3, 3, 3, 3, 1, 2, 2]).rename('replaced');
var lostBy = replaced.updateMask(lost);

var lostByClass = ee.Image.pixelArea().divide(1e4).addBands(lostBy)
  .reduceRegion({
    reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'class'}),
    geometry: aoi, scale: 30, maxPixels: 1e10
  });
print('Lost lake bed (ha) by what is there now — class 1 built, ' +
      '2 bare/drained, 3 vegetated, 4 water per Dynamic World', lostByClass);

// ---------------- 7. PER-LAKE STATUS ----------------
var everLake = ee.Image(0);
results.forEach(function (r) { everLake = everLake.or(r.ext); });

var lakePolys = everLake.selfMask().toInt().reduceToVectors({
  geometry: aoi, scale: 30, geometryType: 'polygon',
  eightConnected: true, labelProperty: 'v', maxPixels: 1e10
}).map(function (f) {
  return f.set('foot_ha', f.geometry().area(1).divide(1e4));
}).filter(ee.Filter.gte('foot_ha', MIN_LAKE_HA));

var areaStack = ee.Image.cat(results.map(function (r) { return r.ext; }))
  .multiply(ee.Image.pixelArea()).divide(1e4);   // bands P1..P5, ha

var STATUS_COLOURS = ee.Dictionary({
  lost: 'e8443a', shrunk: 'ff9800', stable: '1565c0', 'new': '00e5ff'
});

var lakes = areaStack.reduceRegions({
  collection: lakePolys, reducer: ee.Reducer.sum(), scale: 30
}).map(function (f) {
  var e = ee.Number(f.get('P1')).max(f.get('P2'));
  var l = ee.Number(f.get('P5'));
  var ratio = l.divide(e.max(0.01));
  var status = ee.String(ee.Algorithms.If(e.lt(1), 'new',
                 ee.Algorithms.If(ratio.lt(0.1), 'lost',
                 ee.Algorithms.If(ratio.lt(0.7), 'shrunk', 'stable'))));
  var c = STATUS_COLOURS.get(status);
  return f.set({
    lake_id: f.id(), early_ha: e, late_ha: l, ratio: ratio,
    status: status,
    lon: f.geometry().centroid(1).coordinates().get(0),
    lat: f.geometry().centroid(1).coordinates().get(1),
    style: {color: c, fillColor: ee.String(c).cat('88'), width: 1}
  });
});

print('Lakes by status (count)', lakes.aggregate_histogram('status'));
print('Largest lakes (by early area)', lakes.sort('early_ha', false).limit(15));

// ---------------- 8. MAP LAYERS ----------------
var freqVis = {min: 0, max: 1, palette: ['ffffff00', 'b3e5fc', '0288d1', '01579b']};
Map.addLayer(results[0].freq.selfMask(), freqVis, 'Water frequency ' + PERIODS[0].label, false);
Map.addLayer(results[4].freq.selfMask(), freqVis, 'Water frequency ' + PERIODS[4].label, false);
Map.addLayer(change, {min: 1, max: 3, palette: ['e8443a', '4fc3f7', '1565c0']},
  'Change early→2019–25 (red lost / light new / blue stable)');
Map.addLayer(lostBy, {min: 1, max: 4, palette: ['ff1744', 'ffd54f', '66bb6a', '7e57c2']},
  'Lost water now: red built / yellow bare / green vegetated / purple water(DW)', false);
Map.addLayer(lakes.style({styleProperty: 'style'}), {}, 'Lake status');

// ---------------- 9. EXPORTS (Tasks tab) ----------------
var lakeCols = ['lake_id', 'status', 'foot_ha', 'early_ha', 'late_ha',
                'ratio', 'P1', 'P2', 'P3', 'P4', 'P5',
                'lon', 'lat'];

Export.table.toDrive({collection: lakes, description: 'BLR_lakes_status_csv',
  folder: 'BLR_lakes', fileFormat: 'CSV', selectors: lakeCols});
Export.table.toDrive({collection: lakes.select(lakeCols), description: 'BLR_lakes_status_shp',
  folder: 'BLR_lakes', fileFormat: 'SHP'});
Export.table.toDrive({collection: periodStats, description: 'BLR_period_stats',
  folder: 'BLR_lakes', fileFormat: 'CSV'});
Export.table.toDrive({collection: rain, description: 'BLR_rainfall_chirps',
  folder: 'BLR_lakes', fileFormat: 'CSV', selectors: ['year', 'rain_mm']});

Export.image.toDrive({
  image: ee.Image.cat(results.map(function (r) { return r.freq; })).multiply(100).toByte(),
  description: 'BLR_water_frequency_pct_by_period', folder: 'BLR_lakes',
  region: aoi, scale: 30, crs: 'EPSG:32643', maxPixels: 1e10
});
Export.image.toDrive({
  image: ee.Image.cat(results.map(function (r) { return r.ext; })),
  description: 'BLR_lake_extent_by_period', folder: 'BLR_lakes',
  region: aoi, scale: 30, crs: 'EPSG:32643', maxPixels: 1e10
});
Export.image.toDrive({
  image: change.unmask(0).addBands(lostBy.unmask(0).toByte()),
  description: 'BLR_change_and_replacement', folder: 'BLR_lakes',
  region: aoi, scale: 30, crs: 'EPSG:32643', maxPixels: 1e10
});
