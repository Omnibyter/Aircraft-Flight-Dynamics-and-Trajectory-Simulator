// Aircraft mass, geometry, propulsion and stability-derivative data.
// Loaded from a plain-text "key value" file (see data/*.txt). SI units,
// angles in radians unless the key ends in _deg.
#pragma once
#include <string>

namespace fds {

struct Aircraft {
    std::string name = "unnamed";
    // Mass and inertia (kg, kg m^2). Products of inertia are neglected.
    double mass = 0, Ixx = 0, Iyy = 0, Izz = 0;
    // Geometry: wing area (m^2), span (m), mean aerodynamic chord (m).
    double S = 0, b = 0, c = 0;
    // Sea-level static maximum thrust (N); thrust scales with density ratio.
    double thrust_max = 0;
    // Longitudinal derivatives (per rad).
    double CL0 = 0, CLa = 0, CLq = 0, CLde = 0;
    double CD0 = 0, K = 0;  // drag polar CD = CD0 + K CL^2
    double Cm0 = 0, Cma = 0, Cmq = 0, Cmde = 0;
    // Lateral derivatives (per rad).
    double CYb = 0, Clb = 0, Clp = 0, Clr = 0, Clda = 0;
    // Control limits (rad).
    double de_min = -0.4, de_max = 0.4, da_min = -0.35, da_max = 0.35;
};

// Throws std::runtime_error on a missing file, an unknown key or a missing required key.
Aircraft load_aircraft(const std::string& path);

}  // namespace fds
