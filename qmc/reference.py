"""Python version to check, time vs C++

Nuclei at (0, 0, -R/2) and (0, 0, R/2). r1 and r2 have shape (walkers, 3), in bohr.
"""

import numpy as np


def log_psi(r1, r2, R, alpha):
    """Return log psi for each walker."""
    raise NotImplementedError


def local_energy(r1, r2, R, alpha):
    """Return the local energy of each walker."""
    raise NotImplementedError


def run(R, alpha, walkers, steps, step_size, seed):
    """Return local energies, shape (steps, walkers)."""
    raise NotImplementedError
