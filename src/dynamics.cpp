#include "dynamics.hpp"

#include <algorithm>
#include <cmath>

#include "atmosphere.hpp"
#include "transforms.hpp"

namespace fds {

Controls limit(const Aircraft& ac, Controls u) {
    u.de = std::clamp(u.de, ac.de_min, ac.de_max);
    u.da = std::clamp(u.da, ac.da_min, ac.da_max);
    u.throttle = std::clamp(u.throttle, 0.0, 1.0);
    return u;
}

Outputs evaluate(const Aircraft& ac, const State& x, const Controls& u) {
    Outputs o{};
    const AtmosphereState atm = isa(-x[Z_D]);
    const AirData ad = air_data({x[U], x[V], x[W]});
    o.V = ad.V;
    o.alpha = ad.alpha;
    o.beta = ad.beta;
    o.rho = atm.rho;
    o.mach = ad.V / atm.a;
    o.qbar = 0.5 * atm.rho * ad.V * ad.V;
    // Coordinated-flight yaw rate (the kinematic 6th axis): the r that gives zero
    // sideslip acceleration, from v_dot = p w - r u + g sin(phi) cos(theta) = 0.
    o.r = (kG0 * std::sin(x[PHI]) * std::cos(x[THETA]) + x[P] * x[W]) / std::max(x[U], 1.0);

    // Non-dimensional body rates.
    const double inv2V = 1.0 / (2.0 * std::max(ad.V, 1.0));
    const double ph = x[P] * ac.b * inv2V, qh = x[Q] * ac.c * inv2V, rh = o.r * ac.b * inv2V;

    // Linear stability-derivative model.
    const double CL = ac.CL0 + ac.CLa * ad.alpha + ac.CLq * qh + ac.CLde * u.de;
    const double CD = ac.CD0 + ac.K * CL * CL;
    const double CY = ac.CYb * ad.beta;
    const double Cl = ac.Clb * ad.beta + ac.Clp * ph + ac.Clr * rh + ac.Clda * u.da;
    const double Cm = ac.Cm0 + ac.Cma * ad.alpha + ac.Cmq * qh + ac.Cmde * u.de;

    const double qS = o.qbar * ac.S;
    const Vec3 aero_wind{-qS * CD, qS * CY, -qS * CL};
    o.thrust = u.throttle * ac.thrust_max * atm.rho / kRho0;
    o.force_body = transpose(dcm_wind_from_body(ad.alpha, ad.beta)) * aero_wind + Vec3{o.thrust, 0, 0};
    o.roll_moment = qS * ac.b * Cl;
    o.pitch_moment = qS * ac.c * Cm;
    o.nz = -o.force_body.z / (ac.mass * kG0);
    return o;
}

State derivatives(const Aircraft& ac, const State& x, const Controls& u) {
    const Outputs o = evaluate(ac, x, u);
    const Mat3 Cbn = dcm_body_from_ned(x[PHI], x[THETA], x[PSI]);
    const Vec3 vel{x[U], x[V], x[W]};
    const Vec3 omega{x[P], x[Q], o.r};

    // Translational dynamics in body axes: m (v_dot + omega x v) = F + m g.
    const Vec3 g_body = Cbn * Vec3{0, 0, kG0};
    const Vec3 vdot = (1.0 / ac.mass) * o.force_body + g_body - cross(omega, vel);
    // Rotational dynamics for roll and pitch (principal axes).
    const double pdot = (o.roll_moment + (ac.Iyy - ac.Izz) * x[Q] * o.r) / ac.Ixx;
    const double qdot = (o.pitch_moment + (ac.Izz - ac.Ixx) * x[P] * o.r) / ac.Iyy;
    // Kinematics.
    const Vec3 att = euler_rates(x[PHI], x[THETA], omega);
    const Vec3 pos = transpose(Cbn) * vel;

    State d{};
    d[X_N] = pos.x; d[Y_E] = pos.y; d[Z_D] = pos.z;
    d[U] = vdot.x;  d[V] = vdot.y;  d[W] = vdot.z;
    d[PHI] = att.x; d[THETA] = att.y; d[PSI] = att.z;
    d[P] = pdot;    d[Q] = qdot;
    return d;
}

}  // namespace fds
