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
    A, B = np.array([0, 0, -R / 2]), np.array([0, 0, R / 2])
    r1A, r1B = np.linalg.norm(r1 - A, axis=-1), np.linalg.norm(r1 - B, axis=-1)
    r2A, r2B = np.linalg.norm(r2 - A, axis=-1), np.linalg.norm(r2 - B, axis=-1)
    r12 = np.linalg.norm(r1 - r2, axis=-1)
    weight = 1 / (1 + np.exp(alpha * (r1A + r2B - r1B - r2A)))  # a / (a + b)
    laplacian_a = 2 * alpha**2 - 2 * alpha * (1 / r1A + 1 / r2B)
    laplacian_b = 2 * alpha**2 - 2 * alpha * (1 / r1B + 1 / r2A)
    kinetic = -0.5 * (weight * laplacian_a + (1 - weight) * laplacian_b)
    nuclei = 1 / R if R > 0 else 0
    return kinetic - 1 / r1A - 1 / r1B - 1 / r2A - 1 / r2B + 1 / r12 + nuclei


def run(R, alpha, walkers, steps, step_size, seed, burn_in=200):
    """Return local energies, shape (steps, walkers)."""
    rng = np.random.default_rng(seed)
    r = rng.normal(size=(2, walkers, 3))
    r[:, :, 2] += np.array([[-R / 2], [R / 2]])
    old = log_psi(*r, R, alpha)
    energies = np.empty((steps, walkers))
    for step in range(-burn_in, steps):
        trial = r + step_size * rng.normal(size=r.shape)
        new = log_psi(*trial, R, alpha)
        accept = rng.random(walkers) < np.exp(np.minimum(2 * (new - old), 0))
        r[:, accept], old[accept] = trial[:, accept], new[accept]
        if step >= 0:
            energies[step] = local_energy(*r, R, alpha)
    return energies
