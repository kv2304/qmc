#pragma once
#include <algorithm>
#include <array>
#include <cmath>

using Vec3 = std::array<double, 3>;

struct Walker {
    Vec3 r1, r2;
};

inline double distance(const Vec3& a, const Vec3& b) {
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return std::sqrt(x * x + y * y + z * z);
}
