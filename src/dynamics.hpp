// 5-DOF rigid-body equations of motion over a flat, non-rotating earth.
//
// Degrees of freedom: three translations (surge, sway, heave) plus roll and
// pitch rotations, each with its own force/moment equation. Yaw is NOT a
// dynamic degree of freedom: the yaw rate is set kinematically by the
// coordinated-flight condition r = (g sin(phi) cos(theta) + p w) / u, which
// keeps sideslip near zero (an ideal rudder / yaw damper), so heading still
// evolves when the aircraft banks.
#pragma once
#include "aircraft.hpp"
#include "math3.hpp"
#include "rk4.hpp"

namespace fds {

// State vector layout.
enum StateIndex { X_N, Y_E, Z_D, U, V, W, PHI, THETA, PSI, P, Q, kNumStates };
using State = Vector<kNumStates>;

struct Controls {
    double de = 0;        // elevator, rad (positive trailing edge down -> nose down)
    double da = 0;        // aileron, rad (sign convention of the aircraft data file)
    double throttle = 0;  // 0..1
};

// Forces, moments and derived quantities at one instant.
struct Outputs {
    double V, alpha, beta, qbar, r;  // m/s, rad, rad, Pa, rad/s
    double rho, mach;
    Vec3 force_body;                 // aerodynamic + thrust, N
    double roll_moment, pitch_moment;  // N m
    double nz;                       // load factor (positive up, 1 in level flight)
    double thrust;                   // N
};

// Clamps controls to the aircraft's limits.
Controls limit(const Aircraft& ac, Controls u);

// Aerodynamic and propulsive loads plus air data for state x.
Outputs evaluate(const Aircraft& ac, const State& x, const Controls& u);

// dx/dt for state x with controls u held constant.
State derivatives(const Aircraft& ac, const State& x, const Controls& u);

}  // namespace fds
