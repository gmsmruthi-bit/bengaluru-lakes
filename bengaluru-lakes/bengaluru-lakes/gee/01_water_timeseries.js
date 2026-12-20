/*******************************************************************
 * WHERE DID BENGALURU'S LAKES GO?  —  Step 1: Water time series
 * Google Earth Engine (JavaScript Code Editor)
 *
 * What this does
 *  1. Builds cloud-free post-monsoon composites (Oct–Jan) for:
 *       - Landsat 5/7/8/9, every 5 years, 1995–2025  (30 m, long history)
 *       - Sentinel-2, every year, 2019–2025          (20 m, recent detail)
 *  2. Computes MNDWI = (Green − SWIR1) / (Green + SWIR1)
 *  3. Picks a water threshold automatically per year (Otsu method),
 *     sampled only around known lakes so water/land are balanced
 *  4. Cleans the mask (removes steep slopes + specks < 5 pixels)
 *  5. Charts total water area through time, maps lost / gained / stable
 *     water, and exports the masks + a stats CSV to Google Drive
 *
 * How to run
 *  - Open https://code.earthengine.google.com, paste this, click Run
 *  - Check the Console: every year should show n_images > 0
 *    (Landsat-5 coverage of India in the 1990s can be patchy; if a
 *     year shows 0, change it in LANDSAT_YEARS, e.g. 1995 -> 1996)
 *  - Tasks tab -> Run the exports
 *
 * Author: Smruthi  |  github.com/gmsmruthi-bit
 *******************************************************************/

// ---------------- 0. SETTINGS ----------------
// Study area: rectangle around BBMP (Greater Bengaluru) limits.
// Later: replace with an uploaded BBMP boundary shapefile (Assets -> New).
var aoi = ee.Geometry.Rectangle([77.45, 12.82, 77.80, 13.15]);

var LANDSAT_YEARS = [1995, 2000, 2005, 2010, 2015, 2020, 2025];
var S2_YEARS      = [2019, 2020, 2021, 2022, 2023, 2024, 2025];

// Season: 1 Oct of YEAR to 31 Jan of YEAR+1 (lakes full after monsoon,
// skies clearer than Jun–Sep)
function seasonStart(y) { return ee.Date.fromYMD(y, 10, 1); }
function seasonEnd(y)   { return ee.Date.fromYMD(y + 1, 2, 1); }

var BANDS = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2'];

Map.centerObject(aoi, 11);
Map.setOptions('SATELLITE');

// ---------------- 1. HELPER LAYERS ----------------
// SRTM slope: real lakes sit on flat ground; removes hill/terrain shadow
var srtm  = ee.Image('USGS/SRTMGL1_003');
var flat  = ee.Terrain.slope(srtm).lt(8);

// JRC Global Surface Water (1984–2021): used to (a) sample the Otsu
// threshold around known water, (b) visually check our maps
var jrc = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var nearWater = jrc.select('max_extent').unmask(0)
  .focalMax({radius: 300, units: 'meters'}).gt(0);

// ---------------- 2. SENSOR PREP ----------------
// Landsat Collection 2 Level-2: scale to reflectance + mask clouds/shadows
function maskLandsat(img) {
  var qa = img.select('QA_PIXEL');
  return qa.bitwiseAnd(1 << 1).eq(0)        // dilated cloud
    .and(qa.bitwiseAnd(1 << 3).eq(0))       // cloud
    .and(qa.bitwiseAnd(1 << 4).eq(0));      // cloud shadow
}
function prepL457(img) {
  return img.select(['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','SR_B7'], BANDS)
    .multiply(0.0000275).add(-0.2)
    .updateMask(maskLandsat(img))
    .copyProperties(img, ['system:time_start']);
}
function prepL89(img) {
  return img.select(['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6','SR_B7'], BANDS)
    .multiply(0.0000275).add(-0.2)
    .updateMask(maskLandsat(img))
    .copyProperties(img, ['system:time_start']);
}

function getLandsat(year) {
  var s = seasonStart(year), e = seasonEnd(year);
  function col(id, prep) {
    return ee.ImageCollection(id).filterBounds(aoi).filterDate(s, e)
      .filter(ee.Filter.lt('CLOUD_COVER', 60)).map(prep);
  }
  var merged = col('LANDSAT/LT05/C02/T1_L2', prepL457)
    .merge(col('LANDSAT/LC08/C02/T1_L2', prepL89))
    .merge(col('LANDSAT/LC09/C02/T1_L2', prepL89));
  // Landsat-7 only before its 2003 scan-line failure (avoids striping)
  if (year < 2003) {
    merged = merged.merge(col('LANDSAT/LE07/C02/T1_L2', prepL457));
  }
  return merged;
}

// Sentinel-2 surface reflectance + Cloud Score+ masking
var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
function getS2(year) {
  return ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(aoi).filterDate(seasonStart(year), seasonEnd(year))
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 60))
    .linkCollection(csPlus, ['cs'])
    .map(function (img) {
      return img.updateMask(img.select('cs').gte(0.6))
        .select(['B2','B3','B4','B8','B11','B12'], BANDS)
        .divide(10000)
        .copyProperties(img, ['system:time_start']);
    });
}

// ---------------- 3. OTSU THRESHOLD ----------------
function otsu(histogram) {
  histogram = ee.Dictionary(histogram);
  var counts = ee.Array(histogram.get('histogram'));
  var means  = ee.Array(histogram.get('bucketMeans'));
  var size   = means.length().get([0]);
  var total  = counts.reduce(ee.Reducer.sum(), [0]).get([0]);
  var sum    = means.multiply(counts).reduce(ee.Reducer.sum(), [0]).get([0]);
  var mean   = sum.divide(total);
  var indices = ee.List.sequence(1, size.subtract(1));
  var bss = indices.map(function (i) {
    var aCounts = counts.slice(0, 0, i);
    var aCount  = aCounts.reduce(ee.Reducer.sum(), [0]).get([0]);
    var aMeans  = means.slice(0, 0, i);
    var aMean   = aMeans.multiply(aCounts).reduce(ee.Reducer.sum(), [0])
                    .get([0]).divide(aCount);
    var bCount  = total.subtract(aCount);
    var bMean   = sum.subtract(aCount.multiply(aMean)).divide(bCount);
    return aCount.multiply(aMean.subtract(mean).pow(2))
      .add(bCount.multiply(bMean.subtract(mean).pow(2)));
  });
  return means.slice(0, 0, size.subtract(1)).sort(bss).get([-1]);
}

// ---------------- 4. WATER MAPPING (one epoch) ----------------
var EMPTY = ee.Image.constant([0, 0, 0, 0, 0, 0]).rename(BANDS).updateMask(0);

function mapWater(col, year, sensor, scale) {
  var n = col.size();
  var composite = ee.Image(ee.Algorithms.If(n.gt(0), col.median(), EMPTY))
    .clip(aoi);
  var mndwi = composite.normalizedDifference(['green', 'swir1']).rename('mndwi');

  var hist = mndwi.updateMask(nearWater).reduceRegion({
    reducer: ee.Reducer.histogram(255, 0.01),
    geometry: aoi, scale: scale, maxPixels: 1e10, bestEffort: true
  }).get('mndwi');

  // Otsu value, kept within a physically sensible range
  var thr = ee.Number(ee.Algorithms.If(n.gt(0), otsu(hist), 0))
    .max(-0.15).min(0.3);

  var water = mndwi.gt(thr).and(flat);
  // drop specks smaller than 5 connected pixels
  var keep = water.selfMask().connectedPixelCount(10, true).gte(5).unmask(0);
  water = water.and(keep).unmask(0).clip(aoi).rename('water').toByte();

  var areaHa = water.multiply(ee.Image.pixelArea()).divide(1e4)
    .reduceRegion({reducer: ee.Reducer.sum(), geometry: aoi,
                   scale: scale, maxPixels: 1e10}).get('water');

  var stats = ee.Feature(null, {
    year: year, sensor: sensor, n_images: n,
    threshold: thr, water_ha: areaHa
  });
  return {composite: composite, mndwi: mndwi, water: water, stats: stats};
}

// ---------------- 5. RUN ALL EPOCHS ----------------
var landsat = LANDSAT_YEARS.map(function (y) {
  return mapWater(getLandsat(y), y, 'Landsat', 30);
});
var s2 = S2_YEARS.map(function (y) {
  return mapWater(getS2(y), y, 'Sentinel-2', 20);
});

var statsL  = ee.FeatureCollection(landsat.map(function (r) { return r.stats; }));
var statsS2 = ee.FeatureCollection(s2.map(function (r) { return r.stats; }));
print('Landsat epochs (check n_images > 0)', statsL);
print('Sentinel-2 epochs', statsS2);

print(ui.Chart.feature.byFeature(statsL, 'year', ['water_ha'])
  .setChartType('LineChart')
  .setOptions({title: 'Open water in Bengaluru, Landsat 1995–2025 (ha)',
               hAxis: {title: 'Post-monsoon season', format: '####'},
               vAxis: {title: 'Water area (ha)'}, pointSize: 5, legend: 'none'}));

print(ui.Chart.feature.byFeature(statsS2, 'year', ['water_ha'])
  .setChartType('ColumnChart')
  .setOptions({title: 'Open water, Sentinel-2 2019–2025 (ha)',
               hAxis: {format: '####'}, legend: 'none'}));

// ---------------- 6. MAP LAYERS ----------------
var first = landsat[0], last = landsat[landsat.length - 1];
var tc = {bands: ['red', 'green', 'blue'], min: 0, max: 0.25};

Map.addLayer(first.composite, tc, 'True colour ' + LANDSAT_YEARS[0], false);
Map.addLayer(last.composite,  tc, 'True colour ' + LANDSAT_YEARS[LANDSAT_YEARS.length - 1], false);
Map.addLayer(jrc.select('occurrence').clip(aoi),
  {min: 0, max: 100, palette: ['ffffff', '0000ff']}, 'JRC water occurrence (check)', false);

// 1 = lost, 2 = new, 3 = stable
var change = first.water.add(last.water.multiply(2)).selfMask();
Map.addLayer(change,
  {min: 1, max: 3, palette: ['e8443a', '4fc3f7', '1565c0']},
  'Water change ' + LANDSAT_YEARS[0] + '→' + LANDSAT_YEARS[LANDSAT_YEARS.length - 1] +
  ' (red lost / light new / blue stable)');

Map.addLayer(s2[s2.length - 1].water.selfMask(), {palette: ['00e5ff']},
  'Sentinel-2 water ' + S2_YEARS[S2_YEARS.length - 1], false);

// ---------------- 7. EXPORTS (Tasks tab) ----------------
Export.table.toDrive({
  collection: statsL.merge(statsS2),
  description: 'BLR_water_stats', folder: 'BLR_lakes', fileFormat: 'CSV'
});

var stackL = ee.Image.cat(landsat.map(function (r, i) {
  return r.water.rename('water_' + LANDSAT_YEARS[i]);
}));
Export.image.toDrive({
  image: stackL, description: 'BLR_water_landsat_1995_2025', folder: 'BLR_lakes',
  region: aoi, scale: 30, crs: 'EPSG:32643', maxPixels: 1e10
});

var stackS2 = ee.Image.cat(s2.map(function (r, i) {
  return r.water.rename('water_' + S2_YEARS[i]);
}));
Export.image.toDrive({
  image: stackS2, description: 'BLR_water_s2_2019_2025', folder: 'BLR_lakes',
  region: aoi, scale: 20, crs: 'EPSG:32643', maxPixels: 1e10
});
