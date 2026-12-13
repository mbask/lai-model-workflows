# Changelog

All notable changes to this repository are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Changed

- Article published in *Forestry* (doi:10.1093/forestry/cpag103): DOI added to `README.md`, `CITATION.cff` and `.zenodo.json` (related identifier).
- `README.md`: Zenodo title aligned with `.zenodo.json` and `CITATION.cff`.

## [1.0.0] - 2026-10-23

### Added

- `earth-engine/`: Google Earth Engine scripts that derive the remotely sensed predictors at the calibration (2019-2021) and validation (2022) plots:
  - `01_sl2p_lai.js`: daily Sentinel-2 mosaics and SL2P LAI retrieval (LEAF Toolbox), exported to Earth Engine assets;
  - `02_harmonic_series.js`: harmonic regression of NDVI, EVI or SL2P LAI, predicted for every day of the year and averaged by plot, exported as the CSV tables read by the R workflow;
  - `plots/`: calibration (51 polygons) and validation (2 points) plot locations as GeoJSON, with only the attributes needed by the workflow;
  - `README.md`: how to run the scripts;
  - `LICENSE-LEAF-Toolbox.txt`: MIT license of the LEAF Toolbox code adapted in `01_sl2p_lai.js`.
- `CHANGELOG.md`.
- `.zenodo.json`: Zenodo metadata (title, author with ORCID, license, keywords), so that every release is archived with the same metadata.
- `CITATION.cff`: citation metadata, with the article as preferred citation.

### Fixed

- `scripts/validate_PAS.R`: predictions were bound to the validation data by position, while the validation list and the prediction list are in a different order, so the validation metrics were reported under the wrong vegetation index. Predictions are now bound by index name.
- `scripts/validate_PAS.R`, figure: panel E (LAIrs) plotted the EVI data, and the coverage panels had a y axis from 0.5 to 1, which hid coverage values below 0.5. Panel titles now use "LAIrs".

### Changed

- `docs/AML_PAS_readme.md`: references updated to Figure S3 of the Supplementary material and to `models/AML_PAS.rds`.
- `README.md`: article accepted for publication in *Forestry*; repository contents list, Zenodo DOI badge and citation section updated.

## [0.9.3] - 2026-07-01

### Added

- Remotely sensed LAI (SL2P) as a third predictor: fitted AML and PAS models (`models/AML_PAS.rds`), validation data (`data/PAS_validation_dataset.rds`) and validation script.

### Changed

- Models refitted with extinction coefficient k = 0.65.
- Validation dataset renamed to `data/PAS_validation_dataset.rds` and stored at weekly resolution; weekly aggregation removed from `scripts/validate_PAS.R`.
- Validation figure updated.

## [0.9.2] - 2026-02-22

### Added

- Validation data for the non-irrigated plot.
- `scripts/sessionInfo.txt` with the R session information.

### Changed

- `docs/AML_PAS_readme.md`: full reference to the validation data source.

## [0.9.1] - 2026-02-10

### Changed

- Tables and text reformatted in `README.md` and `docs/AML_PAS_readme.md`.

## [0.9] - 2026-02-10

### Added

- First release: fitted AML and PAS models (NDVI, EVI), validation dataset, validation script and documentation.

[Unreleased]: https://github.com/mbask/lai-model-workflows/compare/1.0.0...HEAD
[1.0.0]: https://github.com/mbask/lai-model-workflows/compare/0.9.3...1.0.0
[0.9.3]: https://github.com/mbask/lai-model-workflows/compare/0.9.2...0.9.3
[0.9.2]: https://github.com/mbask/lai-model-workflows/compare/0.9.1...0.9.2
[0.9.1]: https://github.com/mbask/lai-model-workflows/compare/v0.9...0.9.1
[0.9]: https://github.com/mbask/lai-model-workflows/releases/tag/v0.9
