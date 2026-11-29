// Verification and validation (V&V) test cases.
//
//   vv_tests [figure_dir]
//
// Prints a Markdown results table and exits non-zero if any check fails.
// If figure_dir is given, the SVG figures used in the technical report are written there.
#include <cmath>
#include <complex>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

#include "aircraft.hpp"
#include "atmosphere.hpp"
#include "output.hpp"
#include "rk4.hpp"
#include "simulator.hpp"
#include "transforms.hpp"
#include "trim.hpp"

using namespace fds;

namespace {

int g_failures = 0;
std::string g_figdir;

// One row of the results table. tol is absolute unless rel is true.
void check(const std::string& what, double sim, double ref, double tol, bool rel, const std::string& ref_src) {
    const double err = rel ? std::abs(sim - ref) / std::abs(ref) : std::abs(sim - ref);
    const bool ok = err <= tol;
    if (!ok) ++g_failures;
    std::printf("| %s | %.6g | %.6g | %.3g%s | %.3g%s | %s | %s |\n", what.c_str(), sim, ref, rel ? 100 * err : err,
                rel ? " %" : "", rel ? 100 * tol : tol, rel ? " %" : "", ok ? "PASS" : "**FAIL**", ref_src.c_str());
}

void header(const char* title) {
    std::printf("\n### %s\n\n| Quantity | Simulated | Reference | Error | Tolerance | Result | Reference source |\n"
                "|---|---|---|---|---|---|---|\n",
                title);
}

double max_abs(const Mat3& A) {
    double m = 0;
    for (auto& r : A.m)
        for (double v : r) m = std::max(m, std::abs(v));
    return m;
}

Mat3 rot(int axis, double a) {  // frame rotation about one axis (passive)
    const double c = std::cos(a), s = std::sin(a);
    Mat3 R;
    const int i = (axis + 1) % 3, j = (axis + 2) % 3;
    R.m[axis][axis] = 1;
    R.m[i][i] = c, R.m[i][j] = s, R.m[j][i] = -s, R.m[j][j] = c;
    return R;
}

// ---------------------------------------------------------------------------
void test1_atmosphere() {
    header("Test 1 (verification): ISA atmosphere vs U.S. Standard Atmosphere 1976");
    const char* src = "U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I";
    // Table values are listed by geometric altitude Z; the model uses geopotential
    // altitude H = r0 Z / (r0 + Z), r0 = 6356766 m (exact USSA-1976 relation).
    struct Row { double Z, T, p, rho; };
    const Row rows[] = {{0, 288.150, 101325.0, 1.2250},
                        {5000, 255.676, 54048.0, 0.73643},
                        {11019.1, 216.650, 22632.1, 0.36392},
                        {20063.1, 216.650, 5474.89, 0.088035},
                        {32161.9, 228.650, 868.019, 0.013225}};
    for (const auto& r : rows) {
        const auto a = isa(6356766.0 * r.Z / (6356766.0 + r.Z));
        const std::string h = "Z = " + std::to_string(static_cast<int>(std::lround(r.Z))) + " m";
        check("T at " + h + " (K)", a.T, r.T, 0.01, false, src);
        check("p at " + h + " (Pa)", a.p, r.p, 1e-4, true, src);
        check("rho at " + h + " (kg/m^3)", a.rho, r.rho, 2e-4, true, src);
    }
    check("speed of sound at Z = 0 m (m/s)", isa(0).a, 340.294, 1e-4, true, src);
}

// ---------------------------------------------------------------------------
void test2_integrator() {
    header("Test 2 (verification): RK4 order of accuracy and vacuum ballistic trajectory");
    // (a) Harmonic oscillator x'' = -x, x(0)=1: exact x(t) = cos t.
    auto err_at = [](double dt) {
        Vector<2> s{1, 0};
        const int n = static_cast<int>(std::lround(10.0 / dt));
        for (int i = 0; i < n; ++i)
            s = rk4_step([](double, const Vector<2>& y) { return Vector<2>{y[1], -y[0]}; }, i * dt, s, dt);
        return std::abs(s[0] - std::cos(10.0));
    };
    const double e1 = err_at(0.05), e2 = err_at(0.025), e3 = err_at(0.0125);
    check("observed order, dt 0.05 -> 0.025", std::log2(e1 / e2), 4.0, 0.1, false, "RK4 theory: global error O(dt^4)");
    check("observed order, dt 0.025 -> 0.0125", std::log2(e2 / e3), 4.0, 0.1, false, "RK4 theory: global error O(dt^4)");

    // (b) Full 5-DOF equations with all aerodynamics and thrust switched off: a point mass
    // launched at 100 m/s, 30 deg flight-path angle must follow the closed-form parabola.
    Aircraft ac;
    ac.mass = 1000, ac.Ixx = ac.Iyy = ac.Izz = 1, ac.S = ac.b = ac.c = 1;
    State x{};
    x[Z_D] = -1000, x[U] = 100, x[THETA] = 30 * kDeg;
    const double dt = 0.01;
    for (int i = 0; i < 1000; ++i)
        x = rk4_step([&](double, const State& s) { return derivatives(ac, s, Controls{}); }, i * dt, x, dt);
    const double t = 10;
    const char* src = "closed form: x = V0 cos(gamma0) t, h = h0 + V0 sin(gamma0) t - g0 t^2 / 2";
    check("downrange at 10 s (m)", x[X_N], 100 * std::cos(30 * kDeg) * t, 1e-6, false, src);
    check("altitude at 10 s (m)", -x[Z_D], 1000 + 100 * std::sin(30 * kDeg) * t - 0.5 * kG0 * t * t, 1e-6, false, src);
}

// ---------------------------------------------------------------------------
void test3_transforms() {
    header("Test 3 (verification): coordinate transformations");
    const double phi = 20 * kDeg, theta = -35 * kDeg, psi = 130 * kDeg;
    const Mat3 C = dcm_body_from_ned(phi, theta, psi);
    Mat3 I = transpose(C) * C;
    for (int i = 0; i < 3; ++i) I.m[i][i] -= 1;
    check("max abs(C^T C - I)", max_abs(I), 0, 1e-14, false, "orthonormal rotation matrix");
    check("det C", det(C), 1, 1e-14, false, "proper rotation");
    // Independent build from elementary rotations: C = R1(phi) R2(theta) R3(psi).
    Mat3 D = rot(0, phi) * rot(1, theta) * rot(2, psi);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) D.m[i][j] -= C.m[i][j];
    check("max abs(C - R1 R2 R3)", max_abs(D), 0, 1e-14, false, "3-2-1 Euler sequence definition");
    const Vec3 east_in_body = dcm_body_from_ned(0, 0, 90 * kDeg) * Vec3{0, 1, 0};
    check("heading 90 deg: east -> body x", east_in_body.x, 1, 1e-14, false, "geometry");
    const Vec3 g_body = dcm_body_from_ned(0, 30 * kDeg, 0) * Vec3{0, 0, 1};
    check("pitch 30 deg: gravity body x", g_body.x, -0.5, 1e-14, false, "-sin(theta)");
    const Vec3 v{50, -7, 12};
    check("NED -> body -> NED round trip", norm(transpose(C) * (C * v) - v), 0, 1e-12, false, "C^-1 = C^T");
    const Vec3 rates = euler_rates(10 * kDeg, 0, {0.1, 0.2, 0.3});
    check("Euler rate theta_dot (rad/s)", rates.y, 0.2 * std::cos(10 * kDeg) - 0.3 * std::sin(10 * kDeg), 1e-14,
          false, "theta_dot = q cos(phi) - r sin(phi)");
    const AirData ad = air_data({100, 5, 10});
    check("alpha from (u,v,w)=(100,5,10) (deg)", ad.alpha / kDeg, std::atan(0.1) / kDeg, 1e-12, false, "atan(w/u)");
    check("beta from (u,v,w)=(100,5,10) (deg)", ad.beta / kDeg, std::asin(5 / std::sqrt(10125.0)) / kDeg, 1e-12,
          false, "asin(v/V)");
    // Wind axes: the airspeed vector must map to (V, 0, 0).
    const Vec3 vw = dcm_wind_from_body(ad.alpha, ad.beta) * Vec3{100, 5, 10};
    check("body -> wind: lateral + vertical residual", std::hypot(vw.y, vw.z), 0, 1e-12, false, "wind x along V");
}

// ---------------------------------------------------------------------------
// Mean period of upward zero crossings of y after t_start (linear interpolation).
// Informational row: printed for comparison, not pass/fail.
void info(const std::string& what, double sim, double ref, const std::string& ref_src) {
    std::printf("| %s | %.6g | %.6g | %s | n/a | INFO | %s |\n", what.c_str(), sim, ref,
                std::isnan(ref) ? "n/a" : (std::to_string(100 * (sim - ref) / ref).substr(0, 5) + " %").c_str(),
                ref_src.c_str());
}

// Eigenvalues of the longitudinal Jacobian (u, w, q, theta, altitude) at straight, level trim.
// Characteristic polynomial by Faddeev-LeVerrier, roots by Durand-Kerner.
std::vector<std::complex<double>> longitudinal_eigenvalues(const Aircraft& ac, double h, double V) {
    const Trim tr = trim_level(ac, h, V);
    const State x0 = trim_state(tr, V, h);
    const int idx[] = {U, W, Q, THETA, Z_D};
    constexpr int n = 5;
    double A[n][n];
    for (int j = 0; j < n; ++j) {
        const double eps = 1e-6 * std::max(1.0, std::abs(x0[idx[j]]));
        State xp = x0, xm = x0;
        xp[idx[j]] += eps, xm[idx[j]] -= eps;
        const State fp = derivatives(ac, xp, tr.controls), fm = derivatives(ac, xm, tr.controls);
        for (int i = 0; i < n; ++i) A[i][j] = (fp[idx[i]] - fm[idx[i]]) / (2 * eps);
    }
    double c[n + 1], M[n][n] = {}, AM[n][n];
    c[n] = 1;
    for (int k = 1; k <= n; ++k) {
        for (int i = 0; i < n; ++i) M[i][i] += c[n - k + 1];  // M_k = A M_{k-1} + c I (A M done below)
        double tr_am = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                AM[i][j] = 0;
                for (int l = 0; l < n; ++l) AM[i][j] += A[i][l] * M[l][j];
            }
        for (int i = 0; i < n; ++i) tr_am += AM[i][i];
        c[n - k] = -tr_am / k;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) M[i][j] = AM[i][j];
    }
    std::vector<std::complex<double>> z(n);
    for (int i = 0; i < n; ++i) z[i] = std::pow(std::complex<double>(0.4, 0.9), i);
    for (int it = 0; it < 500; ++it)
        for (int i = 0; i < n; ++i) {
            std::complex<double> num = c[n], den = 1;
            for (int k = n - 1; k >= 0; --k) num = num * z[i] + c[k];
            for (int j = 0; j < n; ++j)
                if (j != i) den *= z[i] - z[j];
            z[i] -= num / den;
        }
    return z;
}

double mean_period(const std::vector<double>& t, const std::vector<double>& y, double t_start) {
    std::vector<double> crossings;
    for (std::size_t i = 1; i < y.size(); ++i)
        if (t[i] > t_start && y[i - 1] < 0 && y[i] >= 0)
            crossings.push_back(t[i - 1] + (t[i] - t[i - 1]) * (-y[i - 1]) / (y[i] - y[i - 1]));
    if (crossings.size() < 2) return NAN;
    return (crossings.back() - crossings.front()) / (crossings.size() - 1);
}

void test4_cessna172() {
    header("Test 4 (verification + validation): Cessna 172 trim, phugoid, roll mode, top speed");
    const Aircraft ac = load_aircraft(DATA_DIR "/cessna172.txt");
    const double h = 1524, V = 55;  // 5000 ft, 107 kt

    // (a) Trim must be a true equilibrium of the equations of motion.
    SimConfig cfg;
    cfg.h0 = h, cfg.V0 = V, cfg.t_end = 60;
    auto run = simulate(ac, cfg);
    check("trimmed flight: altitude change in 60 s (m)", -run.back().x[Z_D] - h, 0, 0.5, false, "equilibrium");
    check("trimmed flight: airspeed change in 60 s (m/s)", run.back().o.V - V, 0, 0.05, false, "equilibrium");

    // (b) Phugoid excited by +3 m/s, controls fixed.
    cfg.dV0 = 3, cfg.t_end = 300;
    run = simulate(ac, cfg);
    std::vector<double> t, dv, alt, vel;
    for (const auto& s : run) t.push_back(s.t), dv.push_back(s.o.V - V), alt.push_back(-s.x[Z_D]), vel.push_back(s.o.V);
    const double T_sim = mean_period(t, dv, 20);
    const auto eig = longitudinal_eigenvalues(ac, h, V);
    std::complex<double> ph{0, 1e9}, sp{0, 0};  // lowest- and highest-frequency oscillatory roots
    for (auto z : eig)
        if (z.imag() > 1e-6) {
            if (z.imag() < ph.imag()) ph = z;
            if (z.imag() > sp.imag()) sp = z;
        }
    check("phugoid period (s)", T_sim, 2 * kPi / ph.imag(), 0.03, true,
          "eigenvalues of the linearised model (finite-difference Jacobian)");
    info("phugoid period (s)", T_sim, kPi * std::sqrt(2.0) * V / kG0,
         "Lanchester approximation pi sqrt(2) V / g (neglects pitch dynamics)");
    info("short-period damping ratio", -sp.real() / std::abs(sp), NAN, "from linearised model, no reference");
    if (!g_figdir.empty()) {
        write_svg_plot(g_figdir + "/t4_c172_phugoid_altitude.svg", "Cessna 172 phugoid (+3 m/s, controls fixed)",
                       "time (s)", "altitude (m)", t, {{"h", alt}});
        write_svg_plot(g_figdir + "/t4_c172_phugoid_airspeed.svg", "Cessna 172 phugoid (+3 m/s, controls fixed)",
                       "time (s)", "V (m/s)", t, {{"V", vel}});
    }

    // (c) Roll subsidence: 2 deg aileron step (negative aileron rolls right for this data set).
    cfg = SimConfig{};
    cfg.h0 = h, cfg.V0 = V, cfg.t_end = 3, cfg.dt = 0.001, cfg.da_step = -2 * kDeg, cfg.step_time = 0.5;
    run = simulate(ac, cfg);
    const auto atm = isa(h);
    const double qbar = 0.5 * atm.rho * V * V;
    const double Lp = qbar * ac.S * ac.b * ac.b * ac.Clp / (2 * V);  // N m s
    const double tau = -ac.Ixx / Lp;
    const double p_ss = -ac.Clda * cfg.da_step / ac.Clp * 2 * V / ac.b;
    double p_at = 0, t63 = NAN;
    std::vector<double> tr, pr, pa;
    for (const auto& s : run) {
        if (std::isnan(t63) && s.t >= cfg.step_time && s.x[P] >= 0.632 * p_ss) t63 = s.t - cfg.step_time;
        if (std::abs(s.t - (cfg.step_time + 10 * tau)) < 0.5 * cfg.dt) p_at = s.x[P];
        tr.push_back(s.t), pr.push_back(s.x[P] / kDeg);
        pa.push_back(s.t < cfg.step_time ? 0 : p_ss * (1 - std::exp(-(s.t - cfg.step_time) / tau)) / kDeg);
    }
    const char* roll_src = "single-DOF roll approximation (e.g. Nelson, Flight Stability and Automatic Control)";
    check("roll-mode time constant (s)", t63, tau, 0.10, true, roll_src);
    check("roll rate 10 tau after step (deg/s)", p_at / kDeg, p_ss / kDeg, 0.05, true, roll_src);
    if (!g_figdir.empty())
        write_svg_plot(g_figdir + "/t4_c172_roll_mode.svg", "Cessna 172 roll response to 2 deg aileron step",
                       "time (s)", "roll rate p (deg/s)", tr, {{"simulated", pr}, {"1-DOF analytic", pa}});

    // (d) Validation: maximum level speed at sea level, full throttle, vs the pilot's handbook.
    double lo = 30, hi = 120;
    for (int i = 0; i < 60; ++i) {
        const double mid = 0.5 * (lo + hi);
        (trim_level(ac, 0, mid).controls.throttle < 1 ? lo : hi) = mid;
    }
    check("max level speed at sea level (kt)", lo / 0.514444, 125, 0.15, true,
          "Cessna 172N Pilot's Operating Handbook (1978), Sec. 1: 125 KTAS");
}

// ---------------------------------------------------------------------------
void test5_f16_turn() {
    header("Test 5 (verification + validation): F-16 60 deg level coordinated turn and thrust lapse");
    const Aircraft ac = load_aircraft(DATA_DIR "/f16.txt");
    SimConfig cfg;
    cfg.h0 = 3000, cfg.V0 = 150, cfg.t_end = 60, cfg.autopilot = true, cfg.bank_cmd = 60 * kDeg;
    const auto run = simulate(ac, cfg);

    // Steady window 30..60 s. The analytic relations use the wind-axis bank angle mu
    // (bank of the lift vector about the velocity), which differs from the Euler roll
    // angle phi when alpha and theta are non-zero: sin(mu) cos(gamma) = sin(phi) cos(theta) for beta = 0.
    double n = 0, sum_rate_ref = 0, sum_nz = 0, sum_nz_ref = 0, sum_R_ref = 0, max_dh = 0, sum_V = 0, sum_phi = 0;
    double psi0 = 0, t0 = 0, psi1 = 0, t1 = 0, psi_unwrapped = 0, prev = run.front().x[PSI];
    std::vector<double> e, nn, t, nz, nz_ref;
    for (const auto& s : run) {
        double d = s.x[PSI] - prev;
        prev = s.x[PSI];
        psi_unwrapped += std::remainder(d, 2 * kPi);
        const Vec3 v_ned = transpose(dcm_body_from_ned(s.x[PHI], s.x[THETA], s.x[PSI])) * Vec3{s.x[U], s.x[V], s.x[W]};
        const double gamma = std::asin(-v_ned.z / s.o.V);
        const double mu = std::asin(std::sin(s.x[PHI]) * std::cos(s.x[THETA]) / std::cos(gamma));
        e.push_back(s.x[Y_E]), nn.push_back(s.x[X_N]), t.push_back(s.t);
        nz.push_back(norm(s.o.force_body) / (ac.mass * kG0)), nz_ref.push_back(1 / std::cos(mu));
        if (s.t < 30) continue;
        if (n == 0) psi0 = psi_unwrapped, t0 = s.t;
        psi1 = psi_unwrapped, t1 = s.t;
        const double tm = std::tan(mu);
        sum_rate_ref += kG0 * tm / s.o.V;
        sum_nz += nz.back(), sum_nz_ref += nz_ref.back();
        sum_R_ref += s.o.V * s.o.V / (kG0 * tm);
        sum_V += s.o.V, sum_phi += s.x[PHI];
        max_dh = std::max(max_dh, std::abs(-s.x[Z_D] - cfg.h0));
        ++n;
    }
    const double rate = (psi1 - psi0) / (t1 - t0);
    const char* src = "steady level turn: psi_dot = g tan(mu)/V, n = 1/cos(mu), R = V^2/(g tan(mu))";
    check("bank angle held (deg)", sum_phi / n / kDeg, 60, 0.5, false, "autopilot command");
    check("turn rate (deg/s)", rate / kDeg, sum_rate_ref / n / kDeg, 0.01, true, src);
    check("load factor norm(F_aero+thrust) / W", sum_nz / n, sum_nz_ref / n, 0.01, true, src);
    check("turn radius (m)", (sum_V / n) / rate, sum_R_ref / n, 0.01, true, src);
    check("altitude deviation, max (m)", max_dh, 0, 5, false, "autopilot altitude hold");

    // Validation of the propulsion assumption T ~ rho: military thrust at 10,000 ft, Mach 0.
    const double T_model = ac.thrust_max * isa(3048).rho / kRho0;
    check("military thrust at 10,000 ft, M 0 (N)", T_model, 9150 * 4.448222, 0.05, true,
          "NASA TP-1538 / Stevens & Lewis engine table: 9150 lbf");

    if (!g_figdir.empty()) {
        write_svg_plot(g_figdir + "/t5_f16_turn_groundtrack.svg", "F-16 60 deg bank turn: ground track", "east (m)",
                       "north (m)", e, {{"track", nn}}, true);
        write_svg_plot(g_figdir + "/t5_f16_turn_load_factor.svg", "F-16 60 deg bank turn: load factor", "time (s)",
                       "load factor (g)", t, {{"simulated norm(F)/W", nz}, {"1/cos(mu)", nz_ref}});
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc > 1) {
        g_figdir = argv[1];
        std::filesystem::create_directories(g_figdir);
    }
    std::printf("## V&V results\n");
    test1_atmosphere();
    test2_integrator();
    test3_transforms();
    test4_cessna172();
    test5_f16_turn();
    std::printf("\n%s: %d check(s) failed\n", g_failures ? "FAILED" : "ALL PASSED", g_failures);
    return g_failures ? 1 : 0;
}
