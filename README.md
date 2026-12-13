# Reusable Models and Workflows for LAI Estimation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18598217.svg)](https://doi.org/10.5281/zenodo.18598217)

This repository provides a reference implementation of a model- and workflow-based framework for Leaf Area Index (LAI) estimation in poplar systems. It accompanies the article *Age-dependent canopy development reveals canopy-closure transitions in short-rotation poplar plantations*, published in *Forestry* (https://doi.org/10.1093/forestry/cpag103), and is intended as the first contribution to a shared repository of reusable, uncertainty-aware LAI estimation models.

The repository includes validation data, fitted models, reproducible R workflows and the Google Earth Engine scripts that derive the remotely sensed predictors, designed to facilitate local recalibration and operational application across other forest contexts.

---

## Scope and Objectives

The primary objectives of this repository are to:

- Demonstrate a reproducible workflow for LAI estimation based on Bayesian hierarchical models;
- Provide validated model templates (AML and PAS) that can be reused and adapted to new sites;
- Promote a shift from static vegetation index–LAI parameterizations toward adaptable, data-driven modelling approaches;
- Support transparent uncertainty quantification in operational forest monitoring.

---

## Repository Contents

The repository is organized as follows:

```
models/
  AML_PAS.rds        # Fitted AML and PAS models using NDVI and EVI Vegetation Indexes, and LAI from remote sensing
data/
  PAS_validation_dataset.rds  # Independent validation dataset
scripts/
  validate_PAS.R   # Computation of RMSE, MAE, bias, and coverage on the validation dataset
docs/
  AML_PAS_readme.md    # Description of model structure, prior specification, and validation dataset
earth-engine/
  01_sl2p_lai.js         # Daily Sentinel-2 SL2P LAI exported to Earth Engine assets
  02_harmonic_series.js  # Harmonic daily series of NDVI, EVI and SL2P LAI, averaged by plot (CSV)
  plots/                 # Calibration and validation plot locations (GeoJSON)
  README.md              # How to run the Earth Engine scripts
  LICENSE-LEAF-Toolbox.txt  # MIT license of the LEAF Toolbox code adapted in 01_sl2p_lai.js
CHANGELOG.md             # Changes between versions
CITATION.cff             # Citation metadata
LICENSE                  # MIT license of this repository
```
---

## Intended Use and Extension

This repository is provided as a reference implementation rather than a fixed solution. Users are encouraged to:

- Refit models using local calibration data;
- Adapt prior distributions to site-specific knowledge;
- Extend the workflow to additional forest types or vegetation indices;
- Contribute new validated models following the same structure.

---

## Citation

If you use this repository, please cite both the associated article and the Zenodo archive.

Article:

> Bascietto, M., Bergante, S., Chiarabaglio, P. M., & Chianucci, F. (2026). Age-dependent canopy development reveals canopy-closure transitions in short-rotation poplar plantations. *Forestry: An International Journal of Forest Research*. https://doi.org/10.1093/forestry/cpag103

Zenodo archive (all versions; each release also has its own DOI, listed on the Zenodo page):

> Bascietto, M. *Reusable Bayesian model and workflow for LAI estimation in poplar plantations*. Zenodo. https://doi.org/10.5281/zenodo.18598217

Version 1.0.0 is the version that accompanies the article. GitHub's "Cite this repository" button uses `CITATION.cff`.

---

## License

This repository is released under a MIT license to facilitate reuse and extension. See the LICENSE file for details. The portions of `earth-engine/01_sl2p_lai.js` derived from LEAF Toolbox are distributed under their original MIT license, in `earth-engine/LICENSE-LEAF-Toolbox.txt`.
