"""Analytic Hierarchy Process (AHP) weights, used in Model B."""
import numpy as np

# Saaty's random consistency index for matrices of size n
RANDOM_INDEX = {1: 0.0, 2: 0.0, 3: 0.58, 4: 0.90, 5: 1.12, 6: 1.24, 7: 1.32, 8: 1.41, 9: 1.45}


def ahp_weights(matrix):
    """Return (weights, lambda_max, consistency_ratio) for a pairwise comparison matrix.

    The weights are the principal eigenvector, normalized to sum to 1.
    A consistency ratio below 0.1 is conventionally acceptable.
    """
    a = np.asarray(matrix, dtype=float)
    n = a.shape[0]
    eigvals, eigvecs = np.linalg.eig(a)
    i = np.argmax(eigvals.real)
    w = np.abs(eigvecs[:, i].real)
    w /= w.sum()
    lam = eigvals[i].real
    ci = (lam - n) / (n - 1) if n > 1 else 0.0
    cr = ci / RANDOM_INDEX[n] if RANDOM_INDEX[n] else 0.0
    cr = max(cr, 0.0)  # rounding can make a perfectly consistent matrix slightly negative
    return w, lam, cr


# Pairwise comparisons of (shape, material, culture) from our IMMC paper
CLIMATE_MATRICES = {
    "dry (<400 mm/yr), subtropical": [[1, 1/3, 1/2], [3, 1, 2], [2, 1/2, 1]],
    "dry (<400 mm/yr), temperate or tropical": [[1, 1/5, 1/2], [5, 1, 2], [2, 1/2, 1]],
    "wet (>400 mm/yr), subtropical": [[1, 3, 5], [1/3, 1, 2], [1/5, 1/2, 1]],
    "wet (>400 mm/yr), temperate or tropical": [[1, 1, 2], [1, 1, 2], [1/2, 1/2, 1]],
}
