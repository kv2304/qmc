"""Python version to check, time vs C++

Nuclei at (0, 0, -R/2) and (0, 0, R/2). r1 and r2 have shape (walkers, 3), in bohr.
"""

import numpy as np


def log_psi(r1, r2, R, alpha):
    """Return log psi for each walker."""
    A, B = np.array([0, 0, -R / 2]), np.array([0, 0, R / 2])
    r1A, r1B = np.linalg.norm(r1 - A, axis=-1), np.linalg.norm(r1 - B, axis=-1)
    r2A, r2B = np.linalg.norm(r2 - A, axis=-1), np.linalg.norm(r2 - B, axis=-1)
    return np.logaddexp(-alpha * (r1A + r2B), -alpha * (r1B + r2A))


def local_energy(r1, r2, R, alpha):
    """Return the local energy of each walker."""
    raise NotImplementedError


def run(R, alpha, walkers, steps, step_size, seed):
    """Return local energies, shape (steps, walkers)."""
    raise NotImplementedError
