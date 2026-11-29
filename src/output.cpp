#include "output.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>

namespace fds {

namespace {
std::ofstream open_out(const std::string& path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    return f;
}

// "Nice" tick spacing (1, 2 or 5 times a power of ten) giving about n ticks.
double tick_step(double span, int n) {
    const double raw = span / n, mag = std::pow(10.0, std::floor(std::log10(raw)));
    const double r = raw / mag;
    return (r < 1.5 ? 1 : r < 3.5 ? 2 : r < 7.5 ? 5 : 10) * mag;
}

std::string fmt(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%g", std::abs(v) < 1e-12 ? 0.0 : v);
    return buf;
}
}  // namespace

void write_csv(const std::string& path, const std::vector<Sample>& run) {
    auto f = open_out(path);
    f << "t_s,north_m,east_m,alt_m,V_mps,mach,alpha_deg,beta_deg,phi_deg,theta_deg,psi_deg,"
         "p_dps,q_dps,r_dps,nz,de_deg,da_deg,throttle,thrust_N\n";
    char buf[512];
    for (const auto& s : run) {
        const auto& x = s.x;
        std::snprintf(buf, sizeof buf,
                      "%.3f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.2f\n",
                      s.t, x[X_N], x[Y_E], -x[Z_D], s.o.V, s.o.mach, s.o.alpha / kDeg, s.o.beta / kDeg,
                      x[PHI] / kDeg, x[THETA] / kDeg, x[PSI] / kDeg, x[P] / kDeg, x[Q] / kDeg, s.o.r / kDeg, s.o.nz,
                      s.u.de / kDeg, s.u.da / kDeg, s.u.throttle, s.o.thrust);
        f << buf;
    }
}

void write_svg_plot(const std::string& path, const std::string& title, const std::string& xlabel,
                    const std::string& ylabel, const std::vector<double>& xs, const std::vector<Series>& series,
                    bool equal_axes) {
    if (xs.empty()) throw std::runtime_error("nothing to plot for " + path);
    const double W = 720, H = 420, L = 80, R = 20, T = 40, B = 60;
    double x0 = *std::min_element(xs.begin(), xs.end()), x1 = *std::max_element(xs.begin(), xs.end());
    double y0 = 1e300, y1 = -1e300;
    for (const auto& s : series)
        for (double v : s.y) y0 = std::min(y0, v), y1 = std::max(y1, v);
    // Pad flat or nearly flat data so tiny numerical noise is not magnified.
    const double pad = std::max({1e-6, 0.05 * (y1 - y0), 1e-3 * std::max(std::abs(y0), std::abs(y1))});
    y0 -= pad, y1 += pad;
    if (x1 <= x0) x1 = x0 + 1;
    if (equal_axes) {  // widen whichever range is too small for equal scales
        const double sx = (x1 - x0) / (W - L - R), sy = (y1 - y0) / (H - T - B), s = std::max(sx, sy);
        const double cx = 0.5 * (x0 + x1), cy = 0.5 * (y0 + y1);
        x0 = cx - 0.5 * s * (W - L - R), x1 = cx + 0.5 * s * (W - L - R);
        y0 = cy - 0.5 * s * (H - T - B), y1 = cy + 0.5 * s * (H - T - B);
    }
    auto px = [&](double v) { return L + (v - x0) / (x1 - x0) * (W - L - R); };
    auto py = [&](double v) { return H - B - (v - y0) / (y1 - y0) * (H - T - B); };

    auto f = open_out(path);
    f << "<svg xmlns='http://www.w3.org/2000/svg' width='" << W << "' height='" << H
      << "' font-family='sans-serif' font-size='12'>\n<rect width='100%' height='100%' fill='white'/>\n";
    f << "<text x='" << W / 2 << "' y='24' text-anchor='middle' font-size='15'>" << title << "</text>\n";
    // Grid and tick labels.
    const double xs_step = tick_step(x1 - x0, 8), ys_step = tick_step(y1 - y0, 6);
    for (double v = std::ceil(x0 / xs_step) * xs_step; v <= x1 + 1e-9; v += xs_step)
        f << "<line x1='" << px(v) << "' y1='" << T << "' x2='" << px(v) << "' y2='" << H - B
          << "' stroke='#e5e5e5'/><text x='" << px(v) << "' y='" << H - B + 16 << "' text-anchor='middle'>"
          << fmt(v) << "</text>\n";
    for (double v = std::ceil(y0 / ys_step) * ys_step; v <= y1 + 1e-9; v += ys_step)
        f << "<line x1='" << L << "' y1='" << py(v) << "' x2='" << W - R << "' y2='" << py(v)
          << "' stroke='#e5e5e5'/><text x='" << L - 6 << "' y='" << py(v) + 4 << "' text-anchor='end'>"
          << fmt(v) << "</text>\n";
    f << "<rect x='" << L << "' y='" << T << "' width='" << W - L - R << "' height='" << H - T - B
      << "' fill='none' stroke='#444'/>\n";
    f << "<text x='" << (L + W - R) / 2 << "' y='" << H - 18 << "' text-anchor='middle'>" << xlabel << "</text>\n";
    f << "<text transform='translate(18," << (T + H - B) / 2 << ") rotate(-90)' text-anchor='middle'>" << ylabel
      << "</text>\n";
    // Data lines and legend (colour-blind-safe palette).
    const char* colors[] = {"#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00"};
    f << "<rect x='" << W - R - 156 << "' y='" << T + 6 << "' width='150' height='" << 16 * series.size() + 4
      << "' fill='white' fill-opacity='0.85'/>\n";
    for (std::size_t k = 0; k < series.size(); ++k) {
        const char* c = colors[k % 5];
        f << "<polyline fill='none' stroke='" << c << "' stroke-width='1.8' points='";
        // Thin to at most ~2000 points to keep files small.
        const std::size_t n = std::min(xs.size(), series[k].y.size()), stride = std::max<std::size_t>(1, n / 2000);
        for (std::size_t i = 0; i < n; i += stride) f << px(xs[i]) << ',' << py(series[k].y[i]) << ' ';
        f << "'/>\n";
        const double ly = T + 16 + 16 * k;
        f << "<line x1='" << W - R - 150 << "' y1='" << ly << "' x2='" << W - R - 130 << "' y2='" << ly
          << "' stroke='" << c << "' stroke-width='2'/><text x='" << W - R - 125 << "' y='" << ly + 4 << "'>"
          << series[k].label << "</text>\n";
    }
    f << "</svg>\n";
}

void write_standard_plots(const std::string& prefix, const std::string& name, const std::vector<Sample>& run) {
    std::vector<double> t, n, e, h, V, phi, theta, alpha;
    for (const auto& s : run) {
        t.push_back(s.t);
        n.push_back(s.x[X_N]);
        e.push_back(s.x[Y_E]);
        h.push_back(-s.x[Z_D]);
        V.push_back(s.o.V);
        phi.push_back(s.x[PHI] / kDeg);
        theta.push_back(s.x[THETA] / kDeg);
        alpha.push_back(s.o.alpha / kDeg);
    }
    write_svg_plot(prefix + "_altitude.svg", name + ": altitude", "time (s)", "altitude (m)", t, {{"h", h}});
    write_svg_plot(prefix + "_airspeed.svg", name + ": true airspeed", "time (s)", "V (m/s)", t, {{"V", V}});
    write_svg_plot(prefix + "_attitude.svg", name + ": attitude and angle of attack", "time (s)", "angle (deg)", t,
                   {{"roll phi", phi}, {"pitch theta", theta}, {"alpha", alpha}});
    write_svg_plot(prefix + "_groundtrack.svg", name + ": ground track", "east (m)", "north (m)", e, {{"track", n}}, true);
}

}  // namespace fds
