#pragma once
#include "engine.hpp"

// H2 with the nuclei at (0, 0, -R/2) and (0, 0, +R/2)
struct Hydrogen {
    double R, alpha;

    // TODO: double log_psi(const Walker& w) const;
    // TODO: double local_energy(const Walker& w) const;
};
