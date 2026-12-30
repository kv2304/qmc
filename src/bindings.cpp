#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "core.hpp"
#include "hydrogen.hpp"

PYBIND11_MODULE(_core, m) {
    m.def("distance", &distance, "distance between two points");
    m.def("log_psi", [](const Vec3& r1, const Vec3& r2, double R, double alpha) {
        return Hydrogen{R, alpha}.log_psi({r1, r2});
    }, "log psi of one walker");
    m.def("local_energy", [](const Vec3& r1, const Vec3& r2, double R, double alpha) {
        return Hydrogen{R, alpha}.local_energy({r1, r2});
    }, "local energy of one walker");
}
