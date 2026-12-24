"""Averages and error bars."""

import numpy as np


def mean_and_error(energies):
    """Return the mean energy and its standard error over walkers."""
    walkers = np.mean(energies, axis=0)
    return walkers.mean(), walkers.std(ddof=1) / np.sqrt(len(walkers))
