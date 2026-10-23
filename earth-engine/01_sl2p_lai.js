/*
  Daily Sentinel-2 SL2P LAI over the study plots, exported to Earth Engine
  assets (one image per acquisition day). Run before 02_harmonic_series.js.

  Derived from LEAF-Toolbox-SL2P V0.1, the Google Earth Engine implementation
  of the Simplified Level 2 Processor (SL2P) of Weiss and Baret (2016):
  Fernandes, R. et al., 2021, "LEAF Toolbox", Canada Centre for Remote Sensing,
  https://github.com/rfernand387/LEAF-Toolbox, DOI: 10.5281/zenodo.4321298.
  The SL2P networks and helper modules are loaded at run time from the
  Earth Engine repository users/rfernand387/LEAFToolboxModules.

  The original code is Crown Copyright, Government of Canada, distributed
  under the MIT License, reproduced here as required for the portions taken
  from the original (also in earth-engine/LICENSE-LEAF-Toolbox.txt):

  Copyright (c) Her Majesty the Queen in Right of Canada, as represented by
  the Treasury Board of Canada Secretariat, 2018

  Permission is hereby granted, free of charge, to any person obtaining a copy
  of this software and associated documentation files (the "Software"), to deal
  in the Software without restriction, including without limitation the rights
  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
  copies of the Software, and to permit persons to whom the Software is
  furnished to do so, subject to the following conditions:

  The above copyright notice and this permission notice shall be included in all
  copies or substantial portions of the Software.

  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
  SOFTWARE.

  Modifications: Copyright (C) 2026 Marco Bascietto, released under the MIT
  License of this repository (see LICENSE). The SL2P retrieval is unchanged;
  the interactive application was turned into a batch script that:
    - uses a fixed region (bounding box of the plots) and a fixed input
      collection (COPERNICUS/S2_SR_HARMONIZED);
    - merges the granules of each calendar day into one mosaic with
      qualityMosaic('spec_score'), keeping the LEAF quality ranking, and
      runs SL2P once per day;
    - exports each day to an Earth Engine asset named <prefix>_YYYYMMDD,
      in blocks of images to keep the number of tasks manageable.

  Output bands (UInt16): date, QC, spec_score, LAI_x1000 (LAI x 1000),
  LAI_error_x1000 (SL2P uncertainty x 1000), networkID, partition.
*/

/*--------------------------------------------------------------------------*/
/* PARAMETERS                                                               */
/*--------------------------------------------------------------------------*/

// 'calibration' (run for 2019-2021) or 'validation' (run for 2022)
var DATASET    = 'validation';
var START_DATE = '2022-01-01';
var END_DATE   = '2022-12-31'; // inclusive

// Asset folder for the daily LAI images (must exist)
var ASSET_FOLDER = 'projects/<your-project>/assets/S2_LAI';

// Zero-based block of daily images to export: [start, end)
var EXPORT_BLOCK_START = 0;
var EXPORT_BLOCK_END   = 99;

var SITES = {
  calibration: {
    asset:  'projects/<your-project>/assets/plots_calibration',
    prefix: 'S2_SL2P_LAI'
  },
  validation: {
    asset:  'projects/<your-project>/assets/plots_validation',
    prefix: 'S2_SL2P_LAI_VAL'
  }
}[DATASET];

var COLLECTION      = 'COPERNICUS/S2_SR_HARMONIZED';
var MAX_CLOUD_COVER = 70;
var EXPORT_SCALE    = 20;

var geometry = ee.FeatureCollection(SITES.asset).union().geometry().bounds();

/*--------------------------------------------------------------------------*/
/* LEAF TOOLBOX MODULES AND SL2P NETWORKS                                   */
/*--------------------------------------------------------------------------*/

var fc               = require('users/rfernand387/LEAFToolboxModules:feature-collections-SL2P');
var dictionariesSL2P = require('users/rfernand387/LEAFToolboxModules:dictionaries-SL2P');
var Utils            = require('users/rfernand387/LEAFToolboxModules:toolsUtils');
var Nets             = require('users/rfernand387/LEAFToolboxModules:toolsNets');

var colOptions = dictionariesSL2P.make_collection_options(fc)[COLLECTION];
colOptions.name = COLLECTION;

var netOptions = dictionariesSL2P.make_net_options().LAI[COLLECTION];

var numNets = ee.Number(
  ee.Feature(colOptions.Network_Ind.first())
    .propertyNames()
    .remove('Feature Index')
    .remove('system:index')
    .remove('lon')
    .size()
);

var variables  = ee.List.sequence(1, ee.Number(colOptions.numVariables), 1);
var SL2P       = variables.map(Nets.makeNetVars2(colOptions.Collection_SL2P, numNets));
var errorsSL2P = variables.map(Nets.makeNetVars2(colOptions.Collection_SL2Perrors, numNets));

/*--------------------------------------------------------------------------*/
/* HELPERS                                                                  */
/*--------------------------------------------------------------------------*/

// One mosaic per calendar day, keeping the best spec_score per pixel
var mosaicByDay = function(col) {
  var days = ee.List(
    col.aggregate_array('system:time_start')
      .map(function(t) { return ee.Date(t).format('YYYY-MM-dd'); })
  ).distinct().sort();

  return ee.ImageCollection(days.map(function(day) {
    var dayStart = ee.Date(day);
    var dayCol   = col.filterDate(dayStart, dayStart.advance(1, 'day'));
    var first    = ee.Image(dayCol.sort('system:time_start').first());
    var dateCompact = dayStart.format('YYYYMMdd');

    return dayCol
      .qualityMosaic('spec_score')
      .clip(geometry)
      .set('system:time_start', first.get('system:time_start'))
      .set('system:index', dateCompact)
      .set('date_string', dateCompact);
  }));
};

// Apply the SL2P networks of each partition class to one image
var wrapperNNets = function(network, partition, suffixName, imageInput) {
  network    = ee.List(network);
  imageInput = ee.Image(imageInput);
  partition  = ee.Image(partition).clip(imageInput.geometry()).select(['partition']);

  var netList = ee.List(network.get(ee.Number(netOptions.variable).subtract(1)));

  imageInput = imageInput.addBands(
    Nets.makeIndexLayer(partition, colOptions.legend, colOptions.Network_Ind)
  );

  return ee.ImageCollection(
      ee.List.sequence(0, netList.size().subtract(1))
        .map(Nets.selectNet2(imageInput, netList, netOptions.inputBands))
        .map(Nets.applyNet2(suffixName + netOptions.Name))
    )
    .max()
    .addBands(partition)
    .addBands(imageInput.select('networkID'))
    .copyProperties(imageInput, imageInput.propertyNames());
};

/*--------------------------------------------------------------------------*/
/* INPUT: DAILY SENTINEL-2 MOSAICS                                          */
/*--------------------------------------------------------------------------*/

var start   = ee.Date(START_DATE);
var end     = ee.Date(END_DATE).advance(1, 'day');
var midDate = start.millis().add(end.millis()).divide(2);

var raw = ee.ImageCollection(colOptions.name)
  .filterBounds(geometry)
  .filterDate(start, end)
  .filterMetadata(colOptions.Cloudcover, 'less_than', MAX_CLOUD_COVER)
  .filterMetadata(colOptions.Watercover, 'less_than', ee.Number(100))
  .limit(5000)
  .map(Utils.addDate)
  .map(Utils.deltaTime.bind(null, midDate))
  .map(colOptions.tools.MaskClear)
  .map(colOptions.tools.addSpecScore.bind(null, midDate))
  .map(colOptions.tools.addGeometry.bind(null, colOptions));

var daily = mosaicByDay(raw).map(colOptions.tools.MaskLand);

print('Number of Sentinel-2 granules', raw.size());
print('Number of daily mosaics', daily.size());

/*--------------------------------------------------------------------------*/
/* SL2P LAI                                                                 */
/*--------------------------------------------------------------------------*/

var partition = colOptions.partition
  .filterBounds(geometry)
  .mosaic()
  .clip(geometry)
  .rename('partition');

var scaledDaily = daily
  .map(Utils.scaleBands.bind(null, netOptions.inputBands, netOptions.inputScaling, netOptions.inputOffset))
  .map(Nets.invalidInput.bind(null, colOptions.sl2pDomain, netOptions.inputBands));

var estimateLAI = scaledDaily
  .map(wrapperNNets.bind(null, SL2P, partition, 'estimate'))
  .map(function(image) {
    return image
      .select(['estimate' + netOptions.Name])
      .multiply(1000)
      .rename('LAI_x1000')
      .addBands(image.select(['networkID', 'partition']))
      .copyProperties(image, image.propertyNames());
  });

var uncertaintyLAI = scaledDaily
  .map(wrapperNNets.bind(null, errorsSL2P, partition, 'error'))
  .map(function(image) {
    return image
      .select(['error' + netOptions.Name])
      .multiply(1000)
      .rename('LAI_error_x1000')
      .copyProperties(image, image.propertyNames());
  });

var outputCollection = scaledDaily
  .select(['date', 'QC', 'spec_score'])
  .combine(estimateLAI)
  .combine(uncertaintyLAI)
  .map(function(image) {
    var dateCompact = ee.Date(image.get('system:time_start')).format('YYYYMMdd');
    return image
      .select(['date', 'QC', 'spec_score', 'LAI_x1000', 'LAI_error_x1000', 'networkID', 'partition'])
      .clip(geometry)
      .set('system:index', dateCompact)
      .set('date_string', dateCompact)
      .copyProperties(image, image.propertyNames());
  })
  .sort('system:time_start');

/*--------------------------------------------------------------------------*/
/* EXPORT TO ASSETS, ONE TASK PER DAY                                       */
/*--------------------------------------------------------------------------*/

var blockCollection = ee.ImageCollection(
  outputCollection.toList(EXPORT_BLOCK_END - EXPORT_BLOCK_START, EXPORT_BLOCK_START)
);

// Only this short list of dates is evaluated client-side
var dateStrings = blockCollection.aggregate_array('date_string').getInfo();
print('Export dates', dateStrings);

dateStrings.forEach(function(dateString) {
  var exportName = SITES.prefix + '_' + dateString;
  var img = ee.Image(blockCollection.filter(ee.Filter.eq('date_string', dateString)).first());

  Export.image.toAsset({
    image:       img.toUint16(),
    description: exportName,
    assetId:     ASSET_FOLDER + '/' + exportName,
    region:      geometry,
    scale:       EXPORT_SCALE,
    maxPixels:   1e13
  });
});
