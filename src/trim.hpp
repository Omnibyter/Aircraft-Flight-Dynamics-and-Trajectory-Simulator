// Trim for steady, level, coordinated flight (straight or turning).
#pragma once
#include "aircraft.hpp"
#include "dynamics.hpp"

namespace fds {

struct Trim {
    double alpha, theta, phi;  // rad
    double q, r;               // rad/s (non-zero in a turn)
    Controls controls;
    bool feasible;  // false if throttle or a control surface is outside its limits
};

// Level flight at altitude h (m), true airspeed V (m/s) and bank angle phi (rad).
Trim trim_level(const Aircraft& ac, double h, double V, double phi = 0.0);

// State vector that starts the aircraft exactly at a trim point.
State trim_state(const Trim& t, double V, double h, double psi = 0.0);

}  // namespace fds
