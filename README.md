## Unite supernova data release
This repo contains the data, simulations, pipeline inputs, CosmoSIS likelihood and resulting posterior samples from the Unite supernova analysis.


## Repo summary

**0_DATA_AND_SIMS**

Real and simulated (25 realisations) light curves.

**1_LCFIT_MODEL**

The nominal SED time-series model used to fit the light-curves (SALT3.UNITE) and 10 additional models (within SALT3.UNITE-SYS) used to incorporate calibration and LC fitting systematics.

**2_CLASSIFICATION**

The classification probabilities for the DES SNe within the Unite compilation.

**3_DATA_AND_LIKELIHOOD**

The Unite Hubble diagrams and covariance matrices, CosmoSIS likelihood, and a .bibtex file including citations of the foundational analyses and data releases on which Unite is built.

**4_COSMOLOGY**

The posterior samples for the different cosmological models and data combinations presented in [Camilleri et al. 2026.](https://ui.adsabs.harvard.edu/abs/2026arXiv260905053C/abstract)

**PIPPIN_files**

This folder includes the pippin input files needed to reproduce the cosmological analysis.

**base_files**

This folder includes the various files referenced by the pippin input files.

**calib_files**

This folder includes the calibration files referenced by the pippin input files.
