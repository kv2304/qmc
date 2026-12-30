"""Energy of the hydrogen molecule against bond length, and the time of C++ against NumPy."""

from pathlib import Path
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np

import qmc
from qmc import reference
from qmc.stats import mean_and_error

FIGURES = Path(__file__).resolve().parent.parent / "figures"
BOHR = 0.529177  # Å
BOND = 0.7414  # Å, experiment
SETTINGS = {"walkers": 2000, "steps": 2000, "step_size": 0.5}

lengths = np.linspace(0.8, 5, 22)
alphas = np.linspace(0.9, 1.5, 7)
means, errors = [], []
for i, R in enumerate(lengths):
    scan = [qmc.run(R, alpha, **SETTINGS, seed=100 * i + j).mean() for j, alpha in enumerate(alphas)]
    fine = np.linspace(alphas[0], alphas[-1], 601)
    best = fine[np.polyval(np.polyfit(alphas, scan, 3), fine).argmin()]
    mean, error = mean_and_error(qmc.run(R, best, **SETTINGS, seed=100 * i + 99))
    means.append(mean)
    errors.append(error)
    print(f"R {R:.2f} bohr, alpha {best:.2f}, energy {mean:.4f} ± {error:.4f}", flush=True)

near = lengths < 2.3
a, b, c, d = np.polyfit(lengths[near], np.array(means)[near], 3)
minimum = (-b + np.sqrt(b**2 - 3 * a * c)) / (3 * a)
print(f"bond length {minimum * BOHR:.3f} Å, experiment {BOND} Å")

plt.figure(figsize=(7, 4))
plt.errorbar(lengths * BOHR, means, errors, fmt="o-", markersize=4, label="variational Monte Carlo")
plt.axhline(-1, color="k", linestyle="--", linewidth=1, label="two separate atoms")
plt.axvline(BOND, color="C1", linestyle="--", linewidth=1, label="measured bond length")
plt.xlabel("distance between nuclei / Å")
plt.ylabel("energy / Hartree")
plt.legend()
plt.tight_layout()
plt.savefig(FIGURES / "bond.png", dpi=200)

times = {}
for name, run in {"NumPy": reference.run, "C++": qmc.run}.items():
    start = perf_counter()
    run(1.4, 1.17, 2000, 1000, 0.5, 0)
    times[name] = perf_counter() - start
    print(f"{name} {times[name]:.2f} s, {1e9 * times[name] / (2000 * 1200):.0f} ns per walker step")
print(f"{times['NumPy'] / times['C++']:.1f}x faster")
