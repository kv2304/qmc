#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>

using Vec3 = std::array<double, 3>;

struct Walker {
    Vec3 r1, r2;
};

inline double distance(const Vec3& a, const Vec3& b) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return std::sqrt(x * x + y * y + z * z);
}

// Metropolis sampling of psi^2, writes the local energies one walker after another
template <class System>
void run(const System& system, int walkers, int steps, int burn_in, double step_size, std::uint64_t seed, double* energies) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal;
    std::uniform_real_distribution<double> uniform;

    const auto move = [&](Vec3 r, double size) {
        for (double& x : r) x += size * normal(rng);
        return r;
    };

    for (int i = 0; i < walkers; ++i) {
        Walker walker{move(system.A(), 1), move(system.B(), 1)};
        double log_psi = system.log_psi(walker);
        double energy = system.local_energy(walker);

        for (int step = -burn_in; step < steps; ++step) {
            const Walker trial{move(walker.r1, step_size), move(walker.r2, step_size)};
            const double trial_log_psi = system.log_psi(trial);
            if (uniform(rng) < std::exp(2 * (trial_log_psi - log_psi))) {
                walker = trial;
                log_psi = trial_log_psi;
                energy = system.local_energy(walker);
            }
            if (step >= 0) energies[std::size_t(i) * steps + step] = energy;
        }
    }
}
