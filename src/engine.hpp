#pragma once
#include <array>
#include <cmath>

using Vec3 = std::array<double, 3>;

// positions of the two electrons, in bohr
struct Walker {
    Vec3 r1, r2;
};

inline double distance(const Vec3& a, const Vec3& b) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return std::sqrt(x * x + y * y + z * z);
}

// TODO: walker loop, shared by every system
// template <class System>
// Result run(const System& sys, int walkers, int steps, double step_size, unsigned seed);
