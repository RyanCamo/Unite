#!/usr/bin/env python
"""
make_genpdf.py

Standalone GENPDF generator. Given a set of BS21 model parameters and their
distributions, writes a GENPDF.DAT file in the format expected by SNANA/SALT2mu.

Usage:
    Edit the params_dict block at the bottom of this file, then run:
        python make_genpdf.py

Three output files are produced per run:
    {output_file}_LOWZ.DAT
    {output_file}_FOUND.DAT
    {output_file}_DES.DAT

Each shares the same parameter PDFs but has a different x1 distribution
appended from the corresponding file:
    LOWZ_G10_X1.DAT
    FOUND_G10_X1.DAT
    DES_G10_X1.DAT
"""

import os
import numpy as np

# ---------------------------------------------------------------------------
# Name mappings
# ---------------------------------------------------------------------------

# Internal parameter name -> SALT2mu subprocess name
SIMDICT = {
    'c':            'SIM_c',
    'x1':           'SIM_x1',
    'RV':           'SIM_RV',
    'EBV':          'SIM_EBV',
    'beta':         'SIM_beta',
    'HOST_LOGMASS': 'HOST_LOGMASS',
    'SIM_ZCMB':     'SIM_ZCMB',
    'HOST_COLOR':   'HOST_COLOR',
}

# SALT2mu subprocess name -> SNANA simulation name
SNANADICT = {
    'SIM_c':        'SALT2c',
    'SIM_RV':       'RV',
    'SIM_EBV':      'EBV',
    'SIM_beta':     'SALT2BETA',
    'HOST_LOGMASS': 'LOGMASS',
    'SIM_ZCMB':     'ZTRUE',
    'HOST_COLOR':   'COLOR',
}

# ---------------------------------------------------------------------------
# Default evaluation arrays for each parameter (from arrdict in original)
# ---------------------------------------------------------------------------
ARRDICT = {
    'c':   np.arange(-0.5, 0.5,  0.001),
    'x1':  np.arange(-5.0, 5.0,  0.1),
    'RV':  np.arange( 0.0, 8.0,  0.1),
    'EBV': np.arange( 0.0, 1.5,  0.02),
}

# Default split arrays (from SPLITARR in the YAML config).
# For SIM_ZCMB the original config used linspace(-2.4, 2.6, 3) which gives
# [-2.4, 0.1, 2.6] — a hacky way of guaranteeing one value clearly below the
# threshold of 0.1 and one clearly above. Replaced here with two clean
# representative values that produce identical binning behaviour.
SPLITARRDICT = {
    'HOST_LOGMASS': np.arange(5, 15, 1.0),    # matches reference output: mass bins 5-14 step 1
    'SIM_ZCMB':     np.linspace(-2.4, 2.6, 3), # original config value: [-2.4, 0.1, 2.6]
    'HOST_COLOR':   np.arange(-0.5, 2.1, 0.1),
}

# Number of shape parameters per distribution type (from shapedict in original)
SHAPEDICT = {
    'Gaussian':        2,  # mu, std
    'Skewed Gaussian': 3,  # mu, std_l, std_r
    'Exponential':     1,  # Tau
    'LogNormal':       2,  # ln_mu, ln_std
    'Double Gaussian': 5,  # a1, mu1, std1, mu2, std2
}

# Mapping from variant tag to x1 file
X1_FILES = {
    'LOWZ':  'LOWZ_G10_X1.DAT',
    'FOUND': 'FOUND_G10_X1.DAT',
    'DES':   'DES_G10_X1.DAT',
}

# ---------------------------------------------------------------------------
# Distribution functions (matching callSALT2mu exactly)
# ---------------------------------------------------------------------------

def get_gaussian(mean, std, arr):
    probs = np.exp(-0.5 * ((arr - mean) / std) ** 2)
    return arr, probs / np.max(probs)

def get_skewed_gaussian(mean, std_l, std_r, arr):
    probs = np.exp(-0.5 * ((arr - mean) / std_l) ** 2)
    probs[arr > mean] = np.exp(-0.5 * ((arr[arr > mean] - mean) / std_r) ** 2)
    return arr, probs / np.max(probs)

def get_exponential(tau, arr):
    probs = (tau ** -1) * np.exp(-arr / tau)
    return arr, probs / np.max(probs)

def get_lognormal(mu, std, arr):
    probs = np.exp(mu + std * arr)
    return arr, probs / np.max(probs)

def shape_assigner(params, shape, arr):
    if shape == 'Gaussian':
        return get_gaussian(params[0], params[1], arr)
    elif shape == 'Skewed Gaussian':
        return get_skewed_gaussian(params[0], params[1], params[2], arr)
    elif shape == 'Exponential':
        return get_exponential(params[0], arr)
    elif shape == 'LogNormal':
        return get_lognormal(params[0], params[1], arr)
    else:
        raise ValueError(f"Unknown shape: '{shape}'")

def shape_interpret(params, shape):
    """Split a flat params list into per-bin chunks based on shape size.
    e.g. a mass-split Gaussian [mu_lo, std_lo, mu_hi, std_hi] -> [[mu_lo, std_lo], [mu_hi, std_hi]]
    """
    n = SHAPEDICT[shape]
    return [params[i * n:(i + 1) * n] for i in range(len(params) // n)]

# ---------------------------------------------------------------------------
# Line formatters (matching write1D/2D/3Dprobs in callSALT2mu exactly)
# ---------------------------------------------------------------------------

def fmt_1d(arr, probs):
    return ''.join('PDF: %.3f %.3f\n' % (a, p) for a, p in zip(arr, probs)) + '\n'

def fmt_2d(arr, sp1, probs):
    return ''.join('PDF: %.3f %.2f %.3f\n' % (a, sp1, p) for a, p in zip(arr, probs))

def fmt_3d(arr, sp1, sp2, probs):
    return ''.join('PDF: %.3f %.2f %.2f %.3f\n' % (a, sp1, sp2, p) for a, p in zip(arr, probs))

# ---------------------------------------------------------------------------
# Documentation block writer
# ---------------------------------------------------------------------------

def write_documentation(f, params_dict, output_file):
    """Write the DOCUMENTATION block at the top of the output file."""
    param_names = ', '.join(params_dict.keys())
    test_name   = output_file.replace('.DAT', '').replace('.dat', '')

    f.write('DOCUMENTATION:\n')
    f.write('    PURPOSE:    Population distributions (stretch, intrinsic color, intrinsic beta, RV, E(B-V)) for Unite.\n')
    f.write('    INTENT:     Validation\n')
    f.write('    USAGE_KEY:  GENPDF_FILE\n')
    f.write('    USAGE_CODE: snlc_sim.exe\n')
    f.write('    VALIDATE_SCIENCE: used in Unite cosmological analysis validating dust2dust\n')
    f.write('    NOTES:\n')
    f.write(f'    - Test type: {test_name}\n')
    f.write(f'    - Parameters are: {param_names}\n')
    f.write('    - For x1 PDF we use either DES-SN5YR_LOWZ_S3_G10.DAT, DES-SN5YR_FOUND_S3_G10.DAT or DES-SN5YR_DES_S3_G10.DAT\n')
    f.write('    VERSIONS:\n')
    f.write('    - DATE: April 2026\n')
    f.write('      AUTHORS: R. Camilleri\n')
    f.write('DOCUMENTATION_END:\n\n')

# ---------------------------------------------------------------------------
# Content builder (shared across all three variants)
# ---------------------------------------------------------------------------

def build_content(params_dict):
    """Build the shared PDF content string (parameters only, no x1)."""
    lines = []

    for inp, cfg in params_dict.items():
        shape  = cfg['shape']
        params = cfg['params']
        splits = cfg.get('splits', {})

        # alpha and beta are written as key-value pairs, not tabulated PDFs
        if inp in ('alpha', 'beta'):
            mean, std = params[0], params[1]
            genrange = '.1 .2' if inp == 'alpha' else '.4 3'
            lines += [
                '\n\n\n',
                f'MAG_OFFSET:  -0.12 \n'
                f'GENPEAK_SALT2ALPHA:  0.15 \n'
                f'GENPEAK_SIM_{inp}: {mean} \n',
                f'GENSIGMA_SIM_{inp}: {std} {std} \n',
                f'GENRANGE_SIM_{inp}: {genrange} \n',
                '\n\n\n',
            ]
            continue

        arr = np.array(cfg.get('arr', ARRDICT[inp]))
        split_keys  = list(splits.keys())
        split_snana = [SIMDICT[k] for k in split_keys]
        split_thres = [splits[k]  for k in split_keys]
        split_arrs  = [np.array(cfg.get(f'arr_{k}', SPLITARRDICT[k])) for k in split_keys]

        # VARNAMES header
        lines.append(f'VARNAMES: {SIMDICT[inp]}')
        for sn in split_snana:
            lines.append(f' {sn}')
        lines.append(' PROB \n')

        n_splits = len(split_keys)

        if n_splits == 0:
            arr_out, probs = shape_assigner(params, shape, arr)
            if inp == 'RV':
                probs[arr_out < 0.4] = 0
            lines.append(fmt_1d(arr_out, probs))

        elif n_splits == 1:
            bin_params = shape_interpret(params, shape)
            for sp1 in split_arrs[0]:
                p = bin_params[0] if sp1 < split_thres[0] else bin_params[1]
                arr_out, probs = shape_assigner(p, shape, arr)
                if inp == 'RV':
                    probs[arr_out < 0.4] = 0
                lines.append(fmt_2d(arr_out, sp1, probs))
                #lines.append('\n')  # blank line after each split bin block
            lines.append('\n')

        elif n_splits == 2:
            bin_params = shape_interpret(params, shape)  # [ll, lh, hl, hh]
            for sp1 in split_arrs[0]:
                sp1_lo = np.around(sp1, 3) < split_thres[0]
                for sp2 in split_arrs[1]:
                    sp2_lo = np.around(sp2, 1) < split_thres[1]
                    idx = (0 if sp1_lo else 2) + (0 if sp2_lo else 1)
                    arr_out, probs = shape_assigner(bin_params[idx], shape, arr)
                    if inp == 'RV':
                        probs[arr_out < 0.4] = 0
                    lines.append(fmt_3d(arr_out, sp1, sp2, probs))
                    #lines.append('\n')  # blank line after each z*mass block
                #lines.append('\n')      # extra blank line after each z group
            lines.append('\n')

        else:
            raise NotImplementedError("Maximum 2 split variables supported.")

    # Apply SNANA name substitutions
    content = ''.join(lines)
    for old, new in SNANADICT.items():
        content = content.replace(old, new)

    return content

# ---------------------------------------------------------------------------
# Main writer
# ---------------------------------------------------------------------------

def write_genpdf(params_dict, output_file='GENPDF.DAT', x1_dir='.'):
    """
    Write three GENPDF variant files (LOWZ, FOUND, DES).

    Output files are named:
        {stem}_LOWZ.DAT
        {stem}_FOUND.DAT
        {stem}_DES.DAT

    where stem is output_file with its .DAT extension removed.

    The x1 distribution is appended from the corresponding file in x1_dir:
        LOWZ_G10_X1.DAT  ->  _LOWZ variant
        FOUND_G10_X1.DAT ->  _FOUND variant
        DES_G10_X1.DAT   ->  _DES variant

    Parameters
    ----------
    params_dict : dict
        Keyed on internal parameter name (e.g. 'c', 'RV', 'EBV', 'beta').
        Each entry is a dict with:
            'shape'  : str   - distribution type (see SHAPEDICT keys)
            'params' : list  - flat list of shape parameters, with split bins
                               listed consecutively in (low, high, ...) order.
            'splits' : dict  - optional. Maps split variable to its threshold.
                               e.g. {'HOST_LOGMASS': 10}
                                 or {'SIM_ZCMB': 0.1, 'HOST_LOGMASS': 10}
    output_file : str
        Base output filename, e.g. 'GENPDF.DAT'. The stem is reused for all
        three variant files.
    x1_dir : str
        Directory containing the three *_G10_X1.DAT files. Defaults to the
        current working directory.
    """
    stem    = output_file.replace('.DAT', '').replace('.dat', '')
    content = build_content(params_dict)

    for tag, x1_filename in X1_FILES.items():
        variant_file = f'{stem}_{tag}.DAT'
        x1_path      = os.path.join(x1_dir, x1_filename)

        # Load x1 content
        if os.path.exists(x1_path):
            with open(x1_path, 'r') as x1f:
                x1_content = x1f.read()
        else:
            print(f'WARNING: x1 file not found: {x1_path} — {tag} variant will have no x1 PDF.')
            x1_content = f'# MISSING: {x1_filename}\n'

        with open(variant_file, 'w') as f:
            write_documentation(f, params_dict, variant_file)
            f.write(content)
            f.write(x1_content)

        print(f'Written: {variant_file}')


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
# Flat params list order follows pconv() in dust2dust.py, expanding
# INP_PARAMS with PARAMSHAPESDICT and SPLITDICT:
#
#   c    (Gaussian, no split):                [mu, std]
#   RV   (Gaussian, split HOST_LOGMASS @ 10): [mu_lo,  std_lo,  mu_hi,  std_hi]
#   EBV  (Exponential, split SIM_ZCMB @ 0.1
#                       AND HOST_LOGMASS @ 10):[Tau_Zlo_Mlo, Tau_Zlo_Mhi,
#                                               Tau_Zhi_Mlo, Tau_Zhi_Mhi]
#   beta (Gaussian, no split):                [mu, std]
# ---------------------------------------------------------------------------
if __name__ == '__main__':


    params_dict = {
        'c': {
            'shape':  'Gaussian',
            'params': [-0.0736862, 0.05236237],
        },
        'RV': {
            'shape':  'Gaussian',
            'params': [3.24740456, 0.92648388,  # HOST_LOGMASS low  (< 10)
                       1.66218622, 0.94796950],  # HOST_LOGMASS high (>= 10)
            'splits': {'HOST_LOGMASS': 10},
        },
        'EBV': {
            'shape':  'Exponential',
            'params': [0.11078764,  # SIM_ZCMB low,  HOST_LOGMASS low
                       0.13982172,  # SIM_ZCMB low,  HOST_LOGMASS high
                       0.12242190,  # SIM_ZCMB high, HOST_LOGMASS low
                       0.15028344], # SIM_ZCMB high, HOST_LOGMASS high
            'splits': {'SIM_ZCMB': 0.1, 'HOST_LOGMASS': 10},
        },
        'beta': {
            'shape':  'Gaussian',
            'params': [2.07646589-0.15, 0.21728215],
        },
    }

    write_genpdf(params_dict, output_file='BETABAR_DOWN_1SIG.DAT', x1_dir='.')