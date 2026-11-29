#include "trim.hpp"

#include <cmath>

#include "atmosphere.hpp"

namespace fds {

Trim trim_level(const Aircraft& ac, double h, double V, double phi) {
    const AtmosphereState atm = isa(h);
    const double qS = 0.5 * atm.rho * V * V * ac.S;
    const double W = ac.mass * kG0;
    const double n = 1.0 / std::cos(phi);
    const double psidot = kG0 * std::tan(phi) / V;

    Trim t{};
    t.phi = phi;
    double T = 0;
    // Fixed-point iteration: lift + thrust component balance n*W, thrust balances drag,
    // pitching moment is zero. Converges in a few iterations for normal flight.
    for (int it = 0; it < 100; ++it) {
        t.theta = std::atan(std::tan(t.alpha) * std::cos(phi));
        t.q = psidot * std::sin(phi) * std::cos(t.theta);
        t.r = psidot * std::cos(phi) * std::cos(t.theta);
        const double qh = t.q * ac.c / (2 * V);
        const double CL_req = (n * W - T * std::sin(t.alpha)) / qS;
        // Eliminate elevator using Cm = 0, then solve the lift equation for alpha.
        const double CL_ex = ac.CL0 + ac.CLq * qh - ac.CLde * (ac.Cm0 + ac.Cmq * qh) / ac.Cmde;
        const double CL_a = ac.CLa - ac.CLde * ac.Cma / ac.Cmde;
        t.alpha = (CL_req - CL_ex) / CL_a;
        t.controls.de = -(ac.Cm0 + ac.Cma * t.alpha + ac.Cmq * qh) / ac.Cmde;
        T = qS * (ac.CD0 + ac.K * CL_req * CL_req) / std::cos(t.alpha);
    }
    t.controls.da = -(ac.Clr * t.r * ac.b / (2 * V)) / ac.Clda;
    t.controls.throttle = T / (ac.thrust_max * atm.rho / kRho0);
    const Controls lim = limit(ac, t.controls);
    t.feasible = lim.de == t.controls.de && lim.da == t.controls.da && lim.throttle == t.controls.throttle;
    return t;
}

State trim_state(const Trim& t, double V, double h, double psi) {
    State x{};
    x[Z_D] = -h;
    x[U] = V * std::cos(t.alpha);
    x[W] = V * std::sin(t.alpha);
    x[PHI] = t.phi;
    x[THETA] = t.theta;
    x[PSI] = psi;
    x[Q] = t.q;
    return x;
}

}  // namespace fds
