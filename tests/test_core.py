"""C++ core against NumPy."""

import numpy as np
import qmc


def test_distance():
    a, b = np.random.default_rng(0).normal(size=(2, 3))
    assert np.isclose(qmc.distance(a, b), np.linalg.norm(a - b))
