## SALT3 models
This folder includes the different SED time-series models used to fit the light-curves.

#### SALT3.UNITE:
This is the SALT3 model used for the **Nominal** Unite cosmological analysis.

This model has been trained on the same SN sample presented by Kenworthy et al 2021 (https://arxiv.org/abs/2104.07795) with two major differences:
- data have been recalibrated using the Unite cross-calibration, performed with the cross-calibration code DOVEKIE: (https://github.com/bap37/Dovekie/ & https://arxiv.org/abs/2506.05471) with offsets presented in cross_calibration/unite_offsets.dat. A plot comparing Unite & Dovekie magnitude offsets is presented in cross_calibration/offset_comparison.pdf

- we exclude CFA-U band data.

#### SALT3.UNITE-SYS:
These are the 10 SALT3 models (SALT3.MODEL001 to SALT3.MODEL010) used to incorporate Calibration and LC fitting Systematics in the Unite cosmological analysis.
Each model is re-trained applying calibration uncertainties shifts to each filter's zero-point and effective mean wavelength.
The calibration shifts are randoly drawn from the calibration uncertainty covariance matrix presented in cross_calibration/dovekie_unite_COV.npz
The calibration shifts applied to build each of the SALT3 models are within their respective SALT3.INFO files