"""C++ core against NumPy."""

import numpy as np
import pytest

import qmc
from qmc import reference
from qmc.stats import mean_and_error

r1, r2 = np.random.default_rng(0).normal(size=(2, 20, 3))


def test_distance():
    assert np.isclose(qmc.distance(r1[0], r2[0]), np.linalg.norm(r1[0] - r2[0]))


@pytest.mark.parametrize("name", ["log_psi", "local_energy"])
def test_same_as_numpy(name):
    core = [getattr(qmc, name)(a, b, 1.4, 1.2) for a, b in zip(r1, r2)]
    assert np.allclose(core, getattr(reference, name)(r1, r2, 1.4, 1.2))


@pytest.mark.parametrize("R, alpha, energy", [(0, 27 / 16, -2.848), (1.4, 1.17, -1.139)])
def test_known_energies(R, alpha, energy):
    mean, error = mean_and_error(qmc.run(R, alpha, walkers=2000, steps=2000, step_size=0.5, seed=0))
    assert error < 0.003
    assert abs(mean - energy) < 4 * error + 0.001
