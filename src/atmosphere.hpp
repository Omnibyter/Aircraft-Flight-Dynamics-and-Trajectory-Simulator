// International Standard Atmosphere (ISA), identical to the U.S. Standard
// Atmosphere 1976 below 47 km. Altitude is geopotential (flat-earth model).
#pragma once

namespace fds {

struct AtmosphereState {
    double T;    // temperature, K
    double p;    // pressure, Pa
    double rho;  // density, kg/m^3
    double a;    // speed of sound, m/s
};

constexpr double kRho0 = 1.225;  // sea-level density, kg/m^3

// Valid from -1000 m to 47000 m; altitude is clamped to that range.
AtmosphereState isa(double h);

}  // namespace fds
