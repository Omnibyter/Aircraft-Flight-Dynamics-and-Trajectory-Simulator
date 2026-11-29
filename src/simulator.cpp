#include "simulator.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "atmosphere.hpp"
#include "rk4.hpp"
#include "transforms.hpp"
#include "trim.hpp"

namespace fds {

namespace {

// Model-based PD autopilot: each loop asks for an angular acceleration with
// chosen natural frequency and damping, then converts it to a surface
// deflection using the aircraft's own control derivative. That keeps the same
// gains usable for very different aircraft.
Controls autopilot(const Aircraft& ac, const State& x, const SimConfig& cfg) {
    const Outputs o = evaluate(ac, x, Controls{});
    const double qbar = std::max(o.qbar, 1.0);
    const Vec3 rates = euler_rates(x[PHI], x[THETA], {x[P], x[Q], o.r});
    const Vec3 v_ned = transpose(dcm_body_from_ned(x[PHI], x[THETA], x[PSI])) * Vec3{x[U], x[V], x[W]};
    const double h = -x[Z_D], hdot = -v_ned.z;

    constexpr double w_roll = 2.0, w_pitch = 3.0, zeta = 0.7;
    // Feed-forward from the trim for level flight at the current bank angle and speed.
    const Trim turn = trim_level(ac, h, std::max(o.V, 1.0), x[PHI]);
    Controls u = turn.controls;
    const double roll_acc = w_roll * w_roll * (cfg.bank_cmd - x[PHI]) - 2 * zeta * w_roll * rates.x;
    u.da += ac.Ixx * roll_acc / (qbar * ac.S * ac.b * ac.Clda);

    // Altitude hold through a pitch-attitude command around the turn-trim attitude.
    const double theta_cmd = std::clamp(turn.theta + 0.01 * (cfg.h0 - h) - 0.05 * hdot, -0.3, 0.3);
    const double pitch_acc = w_pitch * w_pitch * (theta_cmd - x[THETA]) - 2 * zeta * w_pitch * rates.y;
    u.de += ac.Iyy * pitch_acc / (qbar * ac.S * ac.c * ac.Cmde);

    // Airspeed hold: proportional thrust change (0.5 m/s^2 per m/s of error).
    const double thrust_avail = ac.thrust_max * o.rho / kRho0;
    u.throttle += ac.mass * 0.5 * (cfg.V0 - o.V) / thrust_avail;
    return u;
}

}  // namespace

std::vector<Sample> simulate(const Aircraft& ac, const SimConfig& cfg) {
    if (cfg.dt <= 0 || cfg.t_end <= 0) throw std::runtime_error("dt and t_end must be positive");
    const Trim trim = trim_level(ac, cfg.h0, cfg.V0);
    if (!trim.feasible)
        throw std::runtime_error("no feasible trim for " + ac.name + " at h=" + std::to_string(cfg.h0) +
                                 " m, V=" + std::to_string(cfg.V0) + " m/s (control or throttle limit)");

    State x = trim_state(trim, cfg.V0 + cfg.dV0, cfg.h0, cfg.psi0);
    const int steps = static_cast<int>(std::lround(cfg.t_end / cfg.dt));
    std::vector<Sample> out;
    out.reserve(steps + 1);

    for (int i = 0; i <= steps; ++i) {
        const double t = i * cfg.dt;
        Controls u = cfg.autopilot ? autopilot(ac, x, cfg) : trim.controls;
        if (t >= cfg.step_time && t < cfg.step_time + cfg.step_duration) {
            u.de += cfg.de_step;
            u.da += cfg.da_step;
        }
        u = limit(ac, u);
        out.push_back({t, x, u, evaluate(ac, x, u)});
        if (i == steps) break;
        // Controls are held constant across the step (zero-order hold).
        x = rk4_step([&](double, const State& s) { return derivatives(ac, s, u); }, t, x, cfg.dt);
        if (!std::isfinite(x[U])) throw std::runtime_error("simulation diverged at t=" + std::to_string(t));
        if (-x[Z_D] < 0) break;  // ground contact ends the run; the caller sees a shorter record
    }
    return out;
}

}  // namespace fds
