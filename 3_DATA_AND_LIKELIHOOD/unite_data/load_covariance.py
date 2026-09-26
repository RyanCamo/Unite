# This standalone function is provided to ease the use of the inverse covariance
# matrix with other analysis and parameter-fitting software.

import numpy as np

def build_covariance(filename):
    """Load and build a covariance matrix from an upper-triangular
    inverse covariance file.
    
    Parameters
    ----------
    filename : str
        Path to the .npz file containing the upper-triangular inverse
        covariance matrix.

    Returns
    -------
    C : ndarray
        Covariance matrix.
    """
    print("Loading covariance from {}".format(filename))

    d = np.load(filename)

    # The first entry contains the size of the covariance matrix.
    n = int(d[d.files[0]])

    # Reconstruct the symmetric inverse covariance matrix from
    # its stored upper-triangular elements.
    inv_cov = np.zeros((n, n))
    rows, cols = np.triu_indices(n)
    inv_cov[rows, cols] = d[d.files[1]]
    inv_cov[cols, rows] = inv_cov[rows, cols]

    # Invert the inverse covariance matrix to obtain the covariance.
    C = np.linalg.inv(inv_cov)

    return C