// Command-line front end: flightsim --aircraft data/cessna172.txt [options]
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <string>

#include "aircraft.hpp"
#include "output.hpp"
#include "simulator.hpp"

using namespace fds;

static void usage() {
    std::puts(
        "Usage: flightsim --aircraft FILE [options]\n"
        "  --alt M          initial altitude, m (default 1500)\n"
        "  --speed MPS      initial true airspeed, m/s (default 55)\n"
        "  --heading DEG    initial heading, deg (default 0 = north)\n"
        "  --dv MPS         airspeed perturbation from trim, m/s (excites the phugoid)\n"
        "  --time S         duration, s (default 60)\n"
        "  --dt S           RK4 time step, s (default 0.01)\n"
        "  --elevator DEG   elevator step added to trim (positive = nose down)\n"
        "  --aileron DEG    aileron step added to trim\n"
        "  --step-time S    when the control step starts (default 1)\n"
        "  --step-dur S     how long the control step lasts (default: rest of run)\n"
        "  --bank DEG       engage autopilot: hold this bank angle, altitude and speed\n"
        "  --out PREFIX     output prefix for CSV and SVG files (default out/run)\n"
        "  --print-every S  console print interval, s (default 5)");
}

int main(int argc, char** argv) {
    std::string aircraft_file, out = "out/run";
    SimConfig cfg;
    double print_every = 5;
    try {
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "-h" || a == "--help") return usage(), 0;
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + a);
            const std::string v = argv[++i];
            auto num = [&] {
                std::size_t pos;
                const double d = std::stod(v, &pos);
                if (pos != v.size() || !std::isfinite(d)) throw std::runtime_error("bad number for " + a + ": " + v);
                return d;
            };
            if (a == "--aircraft") aircraft_file = v;
            else if (a == "--alt") cfg.h0 = num();
            else if (a == "--speed") cfg.V0 = num();
            else if (a == "--heading") cfg.psi0 = num() * kDeg;
            else if (a == "--dv") cfg.dV0 = num();
            else if (a == "--time") cfg.t_end = num();
            else if (a == "--dt") cfg.dt = num();
            else if (a == "--elevator") cfg.de_step = num() * kDeg;
            else if (a == "--aileron") cfg.da_step = num() * kDeg;
            else if (a == "--step-time") cfg.step_time = num();
            else if (a == "--step-dur") cfg.step_duration = num();
            else if (a == "--bank") cfg.autopilot = true, cfg.bank_cmd = num() * kDeg;
            else if (a == "--out") out = v;
            else if (a == "--print-every") print_every = num();
            else throw std::runtime_error("unknown option " + a);
        }
        if (aircraft_file.empty()) throw std::runtime_error("--aircraft is required");
        if (std::abs(cfg.bank_cmd) > 75 * kDeg) throw std::runtime_error("--bank must be within +/-75 deg");
        if (cfg.V0 <= 0 || cfg.h0 < 0) throw std::runtime_error("--speed must be > 0 and --alt >= 0");

        const Aircraft ac = load_aircraft(aircraft_file);
        const auto run = simulate(ac, cfg);

        std::printf("%s  h0=%.0f m  V0=%.1f m/s  dt=%.4f s\n", ac.name.c_str(), cfg.h0, cfg.V0, cfg.dt);
        std::printf("%8s %10s %10s %9s %8s %8s %8s %8s %8s %6s\n", "t[s]", "north[m]", "east[m]", "alt[m]",
                    "V[m/s]", "alpha", "phi", "theta", "psi", "nz");
        const int every = std::max(1, static_cast<int>(std::lround(print_every / cfg.dt)));
        for (std::size_t i = 0; i < run.size(); ++i) {
            if (i % every && i + 1 != run.size()) continue;
            const auto& s = run[i];
            std::printf("%8.2f %10.1f %10.1f %9.1f %8.2f %8.2f %8.2f %8.2f %8.2f %6.3f\n", s.t, s.x[X_N], s.x[Y_E],
                        -s.x[Z_D], s.o.V, s.o.alpha / kDeg, s.x[PHI] / kDeg, s.x[THETA] / kDeg, s.x[PSI] / kDeg,
                        s.o.nz);
        }
        if (run.back().t + 0.5 * cfg.dt < cfg.t_end) std::printf("Run ended early: ground contact.\n");

        const auto dir = std::filesystem::path(out).parent_path();
        if (!dir.empty()) std::filesystem::create_directories(dir);
        write_csv(out + ".csv", run);
        write_standard_plots(out, ac.name, run);
        std::printf("Wrote %s.csv and %s_{altitude,airspeed,attitude,groundtrack}.svg\n", out.c_str(), out.c_str());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        usage();
        return 1;
    }
    return 0;
}
