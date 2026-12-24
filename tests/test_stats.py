"""Error bars on correlated steps."""

import numpy as np

from qmc.stats import mean_and_error


def test_error_allows_for_correlated_steps():
    rng = np.random.default_rng(0)
    means, errors = [], []
    for _ in range(200):
        x = np.zeros((200, 50))
        for i in range(1, len(x)):
            x[i] = 0.9 * x[i - 1] + rng.normal(size=50)
        mean, error = mean_and_error(x)
        means.append(mean)
        errors.append(error)
    assert np.isclose(np.mean(errors), np.std(means), rtol=0.15)
