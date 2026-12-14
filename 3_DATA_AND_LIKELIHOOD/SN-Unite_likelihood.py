"""
The likelihood module for the Unite SN sample.

The `data_path` option should point to the directory containing the Unite Hubble
diagrams and covariance matrices. By default, the likelihood looks for these
files in the `unite_data/` directory distributed with the module.

The likelihood can be run in either of two modes using the `anchor_hd` option:

```
anchor_hd = False
    Uses the nominal, unanchored Unite Hubble diagram. In this case, the
    absolute magnitude M is analytically marginalised over in the
    likelihood, so the supernovae constrain the shape of the Hubble
    diagram but are not anchored to an absolute distance scale.

anchor_hd = True
    Uses the Cepheid-anchored Unite Hubble diagram. Cepheid host galaxies
    are included as distance calibrators, providing an absolute distance
    scale and therefore calibrating M. For the non-calibrator supernovae,
    a minimum redshift of z > 0.0233 is automatically enforced when using
    the anchored option.
```

A redshift cut can be applied using `apply_zcut`. For the unanchored Hubble
diagram, this removes supernovae with z <= apply_zcut. For the anchored
Hubble diagram, the cut is applied only to the non-calibrator supernovae,
while the Cepheid calibrators are retained. In the anchored case, a minimum
cut of z > 0.0233 is enforced regardless of the value supplied.

Note that for cosmology-grade results, BBC should be re-run with the desired
redshift cut applied rather than applying the cut only at the likelihood
stage. If using the Cepheid-anchored Hubble diagram, the z > 0.0233 minimum
also applies because the low-z SN in this case do not include peculiar velocity 
corrections.

"""

from cosmosis.gaussian_likelihood import GaussianLikelihood
from cosmosis.datablock import names
import os
from pathlib import Path
import numpy as np
import pandas as pd 

default_data_path = os.path.join(os.path.split(__file__)[0], "unite_data/")

def load_hubble_diagram(path):
    path   = Path(path)
    is_csv = path.suffix.lower() == ".csv"
    sep = "," if is_csv else r"\s+"
    df  = pd.read_csv(path, sep=sep, engine="python", comment="#")
    return df

def cov_log_likelihood(mu_model, mu, inv_cov):
    """ 
    Computes modified likelihood computation to marginalize offset M 
    from https://arxiv.org/abs/astro-ph/0104009v1, see Equation A9-12 
    """
    delta = np.array([mu_model - mu])
    deltaT = np.transpose(delta)
    chit2 = np.sum(delta @ inv_cov @ deltaT)
    B = np.sum(delta @ inv_cov)
    C = np.sum(inv_cov)
    chi2 = chit2 - (B**2 / C) + np.log(C / (2* np.pi))
    return -0.5*chi2

class UNITESNLikelihood(GaussianLikelihood):
    x_section = names.distances
    x_name = "z"
    y_section = names.distances
    y_name = "D_A"
    like_name = "unitesn"

    def build_data(self):
        """
        Run once at the start to load in the data vectors.

        Returns x, y where x is the independent variable (redshift in this case)
        and y is the Gaussian-distribured measured variable (magnitude in this case).

        """
        self.anchor = self.options.get_bool("anchor_hd", default = False)
        
        self.data_path = self.options.get_string("data_path", default=default_data_path)
        if self.anchor:
            filename = self.data_path + "Unite_ANCHOR_HD.txt" 
        else:
            filename = self.data_path + "Unite_COSMO_HD.txt" 
            
        print("Loading Unite SN data from {}".format(filename))
        data = load_hubble_diagram(filename)
        self.origlen = len(data)
        
        zcut = self.options.get_double("apply_zcut", default = 0.00)

        # The only columns that we actually need here are the redshift,
        # distance modulus and distance modulus error

        if self.anchor:
            zcut = max(zcut, 0.0233)
            print(f"Anchoring Unite Hubble diagram and applying z > {zcut} cut to non-calibrators")
            self.ww = (data['zHD']>zcut) | (np.array(data['IS_CALIBRATOR'],dtype=bool))
            self.is_calibrator = data['IS_CALIBRATOR'][self.ww].fillna(0).astype(bool)
            self.cepheid_distance = data['CEPH_DIST'][self.ww]
            print("Number of calibrators:", self.is_calibrator.sum())
        else:
            print(f"Using the nominal Unite Hubble diagram and applying z > {zcut} cut")
            self.ww = (data['zHD']>zcut) 
        
        # use the vpec corrected redshift for zCMB 
        self.zCMB = data['zHD'][self.ww] 
        self.zHEL = data['zHEL'][self.ww]
        # distance modulus
        if self.anchor:
            self.mu_obs = data['mb_corr'][self.ww]
        else: 
            self.mu_obs = data['MU'][self.ww]

        self.mu_obs_err = data['MUERR'][self.ww] # not used.

        # Return this to the parent class, which will use it
        # when working out the likelihood
        print(f"Found {len(self.zCMB)} Unite supernovae")
        return self.zCMB, self.mu_obs

    def build_covariance(self):
        """Run once at the start to build the covariance matrix for the data"""
        if self.anchor:
            filename = self.data_path + "Unite_ANCHOR_covtot_inv_000.npz" 
        else:
            filename = self.data_path + "Unite_COSMO_covtot_inv_000.npz"        

        print("Loading Unite SN covariance from {}".format(filename))


        d = np.load(filename)
        n = self.origlen
        inv_cov = np.zeros((n, n))
        rows, cols = np.triu_indices(n)
        inv_cov[rows, cols] = d[d.files[1]]
        inv_cov[(cols, rows)] = inv_cov[(rows, cols)]

        # Return the covariance; the parent class knows to invert this
        # later to get the precision matrix that we need for the likelihood.
        C = np.linalg.inv(inv_cov)
        
        C = C[self.ww][:, self.ww]

        return C

    def extract_theory_points(self, block):
        """
        Run once per parameter set to extract the mean vector that our
        data points are compared to.  For the Hubble flow set, we compare to the 
        cosmological model. For the calibrators we compare to the Cepheid distances.
        """
        import scipy.interpolate

        # Pull out theory DA and z from the block.
        theory_x = block[self.x_section, self.x_name]
        theory_y = block[self.y_section, self.y_name]
        theory_ynew = self.zCMB * np.nan

        # Interpolation function of theory so we can evaluate at redshifts of the data
        f = scipy.interpolate.interp1d(theory_x, theory_y, kind=self.kind)

        if self.anchor:
            # Here we use the Cepheid host distances as the "theory". 
            # This is the 2nd rung of the distance ladder and is what calibrates M
            theory_ynew[self.is_calibrator] = self.cepheid_distance[self.is_calibrator]
        
            zcmb = self.zCMB[~self.is_calibrator]
            zhel = self.zHEL[~self.is_calibrator]
        
            # distance modulus
            theory_ynew[~self.is_calibrator] = 5.0*np.log10((1.0+zcmb)*(1.0+zhel)*np.atleast_1d(f(zcmb)))+25.

        else:
            zcmb = self.zCMB
            zhel = self.zHEL
            
            # distance modulus
            theory_ynew = 5.0*np.log10((1.0+zcmb)*(1.0+zhel)*np.atleast_1d(f(zcmb))) +25.

        M = block[names.supernova_params, "M"]
        return theory_ynew  + M

    def do_likelihood(self, block):
        #get data x by interpolation
        x = np.atleast_1d(self.extract_theory_points(block))
        mu = np.atleast_1d(self.data_y)

        #If covariance is a function of parameters, compute the 
        #new one now.
        if not self.constant_covariance:
            self.cov = np.atleast_2d(self.extract_covariance(block))
            self.inv_cov = np.atleast_2d(self.extract_inverse_covariance(block))

        if self.anchor:
            # Gaussian likelihood
            d = x-mu
            chi2 = np.einsum('i,ij,j', d, self.inv_cov, d)
            chi2 = float(chi2)
            like = -0.5*chi2
        else:
            # start modified log-likelihood computation to marginalize offset M
            like = cov_log_likelihood(x, mu, self.inv_cov)
            chi2 = -2.0*like

        #It can be useful to save the chi^2 as well as the likelihood,
        #especially when the covariance is non-constant.
        block[names.data_vector, self.like_name+"_CHI2"] = chi2
        block[names.data_vector, self.like_name+"_N"] = mu.size

        #if the covariance is a function of parameters then we must 
        #account for this in the likelihood.
        if not self.constant_covariance:
            log_det = self.extract_covariance_log_determinant(block)
        else:
            log_det = self.log_det_constant            

        norm = -0.5 * log_det
        like += norm
        block[names.data_vector, self.like_name+"_LOG_DET"] = float(log_det)
        block[names.data_vector, self.like_name+"_NORM"] = float(norm)

        # Numpy has started returning a 0D array in recent versions (1.14).
        # Convert this to a float.
        like = float(like)

        #Now save the resulting likelihood
        block[names.likelihoods, self.like_name+"_LIKE"] = like
        return

# This takes our class and turns it into 
setup, execute, cleanup = UNITESNLikelihood.build_module()
