#include "atmosphere.hpp"

#include <algorithm>
#include <cmath>

#include "math3.hpp"

namespace fds {

namespace {
constexpr double kR = 287.05287;  // specific gas constant of dry air, J/(kg K)
constexpr double kGamma = 1.4;
struct Layer {
    double h_base, lapse;  // m, K/m
};
// USSA-1976 layers up to the stratopause.
constexpr Layer kLayers[] = {{0, -0.0065}, {11000, 0.0}, {20000, 0.001}, {32000, 0.0028}, {47000, 0.0}};
}  // namespace

AtmosphereState isa(double h) {
    h = std::clamp(h, -1000.0, 47000.0);
    double T = 288.15, p = 101325.0;
    for (int i = 0; i < 4; ++i) {
        const double top = kLayers[i + 1].h_base;
        // The first layer also covers negative altitudes.
        const double dh = std::min(h, top) - kLayers[i].h_base;
        const double L = kLayers[i].lapse;
        const double T_end = T + L * dh;
        p = (L == 0.0) ? p * std::exp(-kG0 * dh / (kR * T)) : p * std::pow(T_end / T, -kG0 / (kR * L));
        T = T_end;
        if (h <= top) break;
    }
    return {T, p, p / (kR * T), std::sqrt(kGamma * kR * T)};
}

}  // namespace fds
