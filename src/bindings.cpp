#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "core.hpp"
#include "hydrogen.hpp"

PYBIND11_MODULE(_core, m) {
    m.def("distance", &distance, "distance between two points");
}
