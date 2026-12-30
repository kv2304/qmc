#pragma once
#include "core.hpp"

// nuclei at (0, 0, -R/2) and (0, 0, R/2)
struct Hydrogen {
    double R, alpha;

    Vec3 A() const { return {0, 0, -R / 2}; }
    Vec3 B() const { return {0, 0, R / 2}; }

    double log_psi(const Walker& w) const {
        const double a = -alpha * (distance(w.r1, A()) + distance(w.r2, B()));
        const double b = -alpha * (distance(w.r1, B()) + distance(w.r2, A()));
        return std::max(a, b) + std::log1p(std::exp(-std::abs(a - b)));
    }

    double local_energy(const Walker& w) const {
        const double r1A = distance(w.r1, A()), r1B = distance(w.r1, B());
        const double r2A = distance(w.r2, A()), r2B = distance(w.r2, B());
        const double weight = 1 / (1 + std::exp(alpha * (r1A + r2B - r1B - r2A)));  // a / (a + b)
        const double laplacian_a = 2 * alpha * alpha - 2 * alpha * (1 / r1A + 1 / r2B);
        const double laplacian_b = 2 * alpha * alpha - 2 * alpha * (1 / r1B + 1 / r2A);
        const double kinetic = -0.5 * (weight * laplacian_a + (1 - weight) * laplacian_b);
        const double nuclei = R > 0 ? 1 / R : 0;
        return kinetic - 1 / r1A - 1 / r1B - 1 / r2A - 1 / r2B + 1 / distance(w.r1, w.r2) + nuclei;
    }
};
