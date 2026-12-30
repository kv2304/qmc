#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "core.hpp"
#include "hydrogen.hpp"

namespace py = pybind11;
using namespace py::literals;

PYBIND11_MODULE(_core, m) {
    m.def("distance", &distance, "distance between two points");
    m.def("log_psi", [](const Vec3& r1, const Vec3& r2, double R, double alpha) {
        return Hydrogen{R, alpha}.log_psi({r1, r2});
    }, "log psi of one walker");
    m.def("local_energy", [](const Vec3& r1, const Vec3& r2, double R, double alpha) {
        return Hydrogen{R, alpha}.local_energy({r1, r2});
    }, "local energy of one walker");
    m.def("run", [](double R, double alpha, int walkers, int steps, double step_size, std::uint64_t seed, int burn_in) {
        py::array_t<double> energies({walkers, steps});
        run(Hydrogen{R, alpha}, walkers, steps, burn_in, step_size, seed, energies.mutable_data());
        return py::object(energies.attr("T"));
    }, "local energies, shape (steps, walkers)",
       "R"_a, "alpha"_a, "walkers"_a, "steps"_a, "step_size"_a, "seed"_a, "burn_in"_a = 200);
}
