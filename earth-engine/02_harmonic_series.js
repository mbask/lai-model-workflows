/*
  Copyright (C) 2018 - 2026 Marco Bascietto <marco.bascietto@crea.gov.it>

  This file is released under the MIT License; see the LICENSE file in the
  root of this repository for the full text.

  Daily NDVI, EVI or SL2P LAI series over the study plots for one year.
  For each pixel, a harmonic regression (intercept plus three annual
  harmonics, ordinary least squares against day of year) is fitted to all
  valid observations of the year and predicted for every day of the year.
  Pixels with fewer than MIN_TS_POINTS valid observations are masked.
  The predicted values are averaged over each plot and exported to Google
  Drive as a CSV table, one column per day of year
  (<doy index>_interpolated_<INDEX>, values x OUTPUT_MULTIPLIER).

  NDVI and EVI are computed from Sentinel-2 SR Harmonized. LAI is read from
  the daily SL2P assets produced by 01_sl2p_lai.js.
*/

/*--------------------------------------------------------------------------*/
/* PARAMETERS                                                               */
/*--------------------------------------------------------------------------*/

// 'calibration' (YEAR 2019, 2020 or 2021) or 'validation' (YEAR 2022)
var DATASET = 'calibration';
var YEAR    = 2019;
var INDEX   = 'NDVI'; // 'NDVI', 'EVI' or 'LAI'

// ASSET_FOLDER used in 01_sl2p_lai.js (only needed for INDEX = 'LAI')
var LAI_ASSET_FOLDER = 'projects/<your-project>/assets/S2_LAI';

var SITES = {
  calibration: {
    asset:      'projects/<your-project>/assets/plots_calibration',
    name:       '51_shapes',
    file:       'Y',
    lai_prefix: 'S2_SL2P_LAI_'
  },
  validation: {
    asset:      'projects/<your-project>/assets/plots_validation',
    name:       'ITagrofor08',
    file:       'V',
    lai_prefix: 'S2_SL2P_LAI_VAL_'
  }
}[DATASET];

var MIN_TS_POINTS     = 30;    // minimum valid observations per pixel and year
var SCALE             = 10;    // m
var OUTPUT_MULTIPLIER = 10000; // exported values are UInt16 x 10000

var START_DATE = YEAR + '-01-01';
var END_DATE   = YEAR + '-12-31'; // inclusive

var sites_fc = ee.FeatureCollection(SITES.asset);
var roi_g    = sites_fc.geometry();

/*--------------------------------------------------------------------------*/
/* VEGETATION INDEX COLLECTION                                              */
/*--------------------------------------------------------------------------*/

// Sentinel-2 QA60 cloud and cirrus mask, adapted from the Earth Engine
// example script (Apache License 2.0). unmask() is needed because QA60 was
// a masked band in early (2015-2016) images.
var maskS2Clouds = function(image) {
  var qa = image.select('QA60').unmask();
  var mask = qa.bitwiseAnd(1 << 10).eq(0)
    .and(qa.bitwiseAnd(1 << 11).eq(0));
  return image.updateMask(mask);
};

var getNDVI = function(image) {
  return image
    .normalizedDifference(['nir', 'red'])
    .rename(INDEX)
    .copyProperties(image, ['system:time_start']);
};

var getEVI = function(image) {
  return image.expression(
      'G * (nir - red) / (nir + C1 * red - C2 * blue + L)', {
        G: 2.5, C1: 6.0, C2: 7.5, L: 1.0,
        nir:  image.select('nir').divide(1e4),
        red:  image.select('red').divide(1e4),
        blue: image.select('blue').divide(1e4)
      })
    .rename(INDEX)
    .copyProperties(image, ['system:time_start']);
};

var buildS2IndexCollection = function() {
  var s2_ic = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filter(ee.Filter.date(START_DATE, ee.Date(END_DATE).advance(1, 'day')))
    .filter(ee.Filter.bounds(roi_g))
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 80))
    .filter(ee.Filter.lt('CLOUD_SHADOW_PERCENTAGE', 80))
    .filter(ee.Filter.lt('THIN_CIRRUS_PERCENTAGE', 80))
    .map(maskS2Clouds)
    .select(['B8', 'B4', 'B2'], ['nir', 'red', 'blue']);

  return s2_ic.map(INDEX === 'NDVI' ? getNDVI : getEVI);
};

// Daily SL2P LAI assets named <lai_prefix>YYYYMMDD, rescaled to LAI units
var buildLaiCollection = function() {
  var startMs = Date.parse(START_DATE);
  var endMs   = Date.parse(END_DATE);

  var images = (ee.data.listAssets(LAI_ASSET_FOLDER).assets || [])
    .filter(function(a) { return a.type === 'IMAGE'; })
    .map(function(a) {
      var base = a.id.split('/').pop();
      var d = base.indexOf(SITES.lai_prefix) === 0 ?
        base.slice(SITES.lai_prefix.length, SITES.lai_prefix.length + 8) : '';
      if (!/^\d{8}$/.test(d)) return null;
      var date = d.slice(0, 4) + '-' + d.slice(4, 6) + '-' + d.slice(6, 8);
      return {id: a.id, date: date, millis: Date.parse(date)};
    })
    .filter(function(a) { return a !== null && a.millis >= startMs && a.millis <= endMs; })
    .sort(function(a, b) { return a.millis - b.millis; })
    .map(function(a) {
      return ee.Image(a.id)
        .select(['LAI_x1000'], [INDEX])
        .multiply(0.001)
        .toFloat()
        .set('system:time_start', ee.Date(a.date).millis());
    });

  return ee.ImageCollection.fromImages(images).filterBounds(roi_g);
};

var veg_ic = INDEX === 'LAI' ? buildLaiCollection() : buildS2IndexCollection();
print('Number of ' + INDEX + ' images', veg_ic.size());

/*--------------------------------------------------------------------------*/
/* HARMONIC REGRESSION                                                      */
/*--------------------------------------------------------------------------*/

var COEFS = ['alfa', 'beta_1', 'gamma_1', 'beta_2', 'gamma_2', 'beta_3', 'gamma_3'];
var HARMONICS = (COEFS.length - 1) / 2;
var interp_name = 'interpolated_' + INDEX;

// Day of year (1 = January 1st)
var addDoy = function(image) {
  var date = ee.Date(image.get('system:time_start'));
  var doy = date
    .difference(ee.Date.fromYMD(date.get('year'), 1, 1), 'day')
    .toInt16()
    .add(1);
  return image.set('doy', doy);
};

// Intercept, cos and sin terms of the annual harmonics for one day of year
var harmonicTerms = function(doy) {
  var t = ee.Number(doy).divide(365).multiply(2).multiply(Math.PI);
  var terms = ee.Image(1);
  for (var k = 1; k <= HARMONICS; k++) {
    var phase = t.multiply(k);
    terms = terms
      .addBands(ee.Image(phase.cos()))
      .addBands(ee.Image(phase.sin()));
  }
  return terms.float().rename(COEFS);
};

var coefficients_i = veg_ic
  .map(addDoy)
  .map(function(image) {
    return harmonicTerms(image.get('doy')).addBands(image);
  })
  .reduce(ee.Reducer.linearRegression(COEFS.length, 1))
  .select('coefficients')
  .arrayProject([0])
  .arrayFlatten([COEFS]);

var predicted_ic = ee.ImageCollection(
  ee.List.sequence(1, 365, 1).map(function(doy) {
    return harmonicTerms(doy)
      .multiply(coefficients_i)
      .reduce('sum')
      .rename(interp_name)
      .set('doy', doy);
  })
);

/*--------------------------------------------------------------------------*/
/* MASK AND EXPORT                                                          */
/*--------------------------------------------------------------------------*/

var count_i = veg_ic.select([INDEX]).count();
var min_points_i = count_i.updateMask(count_i.gte(MIN_TS_POINTS));

var predicted_i = predicted_ic
  .toBands()
  .multiply(OUTPUT_MULTIPLIER)
  .toUint16()
  .updateMask(min_points_i);

// File name expected by the R scripts, e.g.
// Y-2019_ROI-51_shapes_NDVI_REGR-on_model_coefficients_values.csv
Export.table.toDrive({
  collection: predicted_i.reduceRegions({
    reducer:    ee.Reducer.mean(),
    collection: sites_fc,
    scale:      SCALE,
    tileScale:  4
  }),
  description: SITES.file + '-' + YEAR + '_ROI-' + SITES.name + '_' + INDEX +
               '_REGR-on_model_coefficients_values',
  fileFormat:  'CSV'
});
