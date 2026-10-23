# Earth Engine scripts

Google Earth Engine scripts used to derive the remotely sensed predictors (NDVI, EVI and SL2P LAI) at the calibration (2019-2021) and validation (2022) plots. They produce the CSV tables read by the R workflow.

| Script | Purpose | Output |
|---|---|---|
| `01_sl2p_lai.js` | Daily Sentinel-2 mosaics and SL2P LAI retrieval (LEAF Toolbox) | One Earth Engine image asset per acquisition day |
| `02_harmonic_series.js` | Harmonic regression (intercept plus three annual harmonics) of NDVI, EVI or SL2P LAI, predicted for every day of the year and averaged by plot | One CSV table per dataset, year and index, exported to Google Drive |

## How to run

1. Copy the two scripts into the Earth Engine Code Editor.
2. Upload `plots/plots_calibration.geojson` and `plots/plots_validation.geojson` as table assets, and set their paths in the `SITES` object at the top of both scripts. Create an asset folder for the daily LAI images and set `ASSET_FOLDER` in `01_sl2p_lai.js` and `LAI_ASSET_FOLDER` in `02_harmonic_series.js` to its path.
3. Run `01_sl2p_lai.js` for each dataset and period: `DATASET = 'calibration'` for 2019-2021 and `DATASET = 'validation'` for 2022 (set `START_DATE` and `END_DATE`). Each run creates one export task per day, for the block of days set by `EXPORT_BLOCK_START` and `EXPORT_BLOCK_END`. Run the tasks, then move the block forward until all days are exported.
4. Run `02_harmonic_series.js` for each combination of `DATASET`, `YEAR` and `INDEX` (`NDVI`, `EVI`, `LAI`), and run the export task. `LAI` requires the assets of step 3.

`02_harmonic_series.js` names the CSV files as expected by the R scripts, for example `Y-2019_ROI-51_shapes_NDVI_REGR-on_model_coefficients_values.csv` (calibration) and `V-2022_ROI-ITagrofor08_LAI_REGR-on_model_coefficients_values.csv` (validation). Each table has one row per plot and one column per day of year (`<i>_interpolated_<INDEX>`, day of year `i + 1`), with values multiplied by 10,000. Pixels with fewer than 30 valid observations in the year are masked.

## Plot assets

The `plots/` folder holds the plot locations used in the study (WGS 84), with only the attributes needed by the workflow:

- `plots_calibration.geojson`: the 51 calibration plots (polygons), attribute `plotID`;
- `plots_validation.geojson`: the two external validation plots (points, `AM_003` non-irrigated and `AM_004` irrigated), attributes `plotID` and `project`.

The geometries are those exported by Earth Engine in the original runs. To use other sites, upload your own feature collections with a `plotID` attribute and set their asset IDs in `SITES`.

## Dependencies and license

`01_sl2p_lai.js` loads the SL2P networks and helper modules at run time from the Earth Engine repository `users/rfernand387/LEAFToolboxModules` (LEAF Toolbox, Fernandes et al., 2021, DOI: 10.5281/zenodo.4321298). The portions derived from LEAF Toolbox keep their original MIT license notice (Crown Copyright, Government of Canada), in the script header and in `LICENSE-LEAF-Toolbox.txt`. `02_harmonic_series.js` has no external dependency. Both scripts are released under the MIT License of this repository.
