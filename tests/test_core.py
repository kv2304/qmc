"""C++ core against NumPy."""

import numpy as np
import pytest

import qmc
from qmc import reference

r1, r2 = np.random.default_rng(0).normal(size=(2, 20, 3))


def test_distance():
    assert np.isclose(qmc.distance(r1[0], r2[0]), np.linalg.norm(r1[0] - r2[0]))


@pytest.mark.parametrize("name", ["log_psi", "local_energy"])
def test_same_as_numpy(name):
    core = [getattr(qmc, name)(a, b, 1.4, 1.2) for a, b in zip(r1, r2)]
    assert np.allclose(core, getattr(reference, name)(r1, r2, 1.4, 1.2))
