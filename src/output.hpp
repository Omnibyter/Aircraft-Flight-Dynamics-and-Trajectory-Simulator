// Result output: CSV time history and dependency-free SVG line plots.
#pragma once
#include <string>
#include <vector>

#include "simulator.hpp"

namespace fds {

// One row per time step, SI units with angles in degrees.
void write_csv(const std::string& path, const std::vector<Sample>& run);

struct Series {
    std::string label;
    std::vector<double> y;
};

// Writes a single-panel line chart; all series share xs. equal_axes uses the
// same scale on both axes (for ground tracks).
void write_svg_plot(const std::string& path, const std::string& title, const std::string& xlabel,
                    const std::string& ylabel, const std::vector<double>& xs, const std::vector<Series>& series,
                    bool equal_axes = false);

// Writes <prefix>_altitude.svg, _airspeed.svg, _attitude.svg and _groundtrack.svg.
void write_standard_plots(const std::string& prefix, const std::string& name, const std::vector<Sample>& run);

}  // namespace fds
