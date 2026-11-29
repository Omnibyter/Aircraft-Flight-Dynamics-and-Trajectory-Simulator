// Time-stepping driver: trim, optional autopilot, control inputs, RK4 loop.
#pragma once
#include <vector>

#include "aircraft.hpp"
#include "dynamics.hpp"

namespace fds {

struct SimConfig {
    double h0 = 1500;      // initial altitude, m
    double V0 = 55;        // initial true airspeed, m/s
    double psi0 = 0;       // initial heading, rad
    double dV0 = 0;        // initial airspeed perturbation from trim, m/s
    double t_end = 60;     // s
    double dt = 0.01;      // s
    // Open-loop control steps added to the trim controls during [step_time, step_time + step_duration).
    double de_step = 0, da_step = 0;  // rad
    double step_time = 1, step_duration = 1e9;
    // Autopilot: holds bank_cmd, the initial altitude and the initial airspeed.
    bool autopilot = false;
    double bank_cmd = 0;   // rad
};

struct Sample {
    double t;
    State x;
    Controls u;
    Outputs o;
};

// Runs one deterministic simulation. Throws std::runtime_error if the
// requested trim point is outside the aircraft's control limits.
std::vector<Sample> simulate(const Aircraft& ac, const SimConfig& cfg);

}  // namespace fds
