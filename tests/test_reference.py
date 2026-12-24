"""Python version against known energies."""

import numpy as np
import pytest

from qmc.reference import local_energy, log_psi, run
from qmc.stats import mean_and_error


def walkers(R, count=20):
    rng = np.random.default_rng(0)
    r1, r2 = rng.normal(size=(2, count, 3))
    r1[:, 2] -= R / 2
    r2[:, 2] += R / 2
    return r1, r2


def test_electrons_can_be_swapped():
    r1, r2 = walkers(1.4)
    assert np.allclose(log_psi(r1, r2, 1.4, 1.2), log_psi(r2, r1, 1.4, 1.2))


def test_local_energy_matches_numerical_derivatives():
    R, alpha, h = 1.4, 1.2, 1e-3
    r = np.stack(walkers(R))
    f = log_psi(*r, R, alpha)
    kinetic = 0
    for electron in range(2):
        for axis in range(3):
            step = np.zeros((2, 1, 3))
            step[electron, 0, axis] = h
            up, down = log_psi(*(r + step), R, alpha), log_psi(*(r - step), R, alpha)
            kinetic -= 0.5 * ((up - 2 * f + down) / h**2 + ((up - down) / (2 * h)) ** 2)
    a, b = np.array([0, 0, -R / 2]), np.array([0, 0, R / 2])
    distance = lambda x, y: np.linalg.norm(x - y, axis=-1)
    potential = 1 / distance(r[0], r[1]) + 1 / R
    potential -= sum(1 / distance(x, nucleus) for x in r for nucleus in (a, b))
    assert np.allclose(local_energy(*r, R, alpha), kinetic + potential, atol=1e-3)


def test_far_apart_is_two_hydrogen_atoms():
    assert np.allclose(local_energy(*walkers(1000), 1000, 1), -1, atol=1e-5)


@pytest.mark.parametrize("R, alpha, energy", [(0, 27 / 16, -2.848), (1.4, 1.17, -1.139)])
def test_known_energies(R, alpha, energy):
    mean, error = mean_and_error(run(R, alpha, walkers=2000, steps=500, step_size=0.5, seed=0))
    assert error < 0.005
    assert abs(mean - energy) < 4 * error + 0.001
