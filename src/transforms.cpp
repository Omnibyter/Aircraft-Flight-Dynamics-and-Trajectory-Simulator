#include "transforms.hpp"

#include <algorithm>
#include <cmath>

namespace fds {

Mat3 dcm_body_from_ned(double phi, double theta, double psi) {
    const double cf = std::cos(phi), sf = std::sin(phi);
    const double ct = std::cos(theta), st = std::sin(theta);
    const double cp = std::cos(psi), sp = std::sin(psi);
    Mat3 C;
    C.m[0][0] = ct * cp;                 C.m[0][1] = ct * sp;                 C.m[0][2] = -st;
    C.m[1][0] = sf * st * cp - cf * sp;  C.m[1][1] = sf * st * sp + cf * cp;  C.m[1][2] = sf * ct;
    C.m[2][0] = cf * st * cp + sf * sp;  C.m[2][1] = cf * st * sp - sf * cp;  C.m[2][2] = cf * ct;
    return C;
}

Mat3 dcm_wind_from_body(double alpha, double beta) {
    const double ca = std::cos(alpha), sa = std::sin(alpha);
    const double cb = std::cos(beta), sb = std::sin(beta);
    Mat3 C;
    C.m[0][0] = ca * cb;   C.m[0][1] = sb;  C.m[0][2] = sa * cb;
    C.m[1][0] = -ca * sb;  C.m[1][1] = cb;  C.m[1][2] = -sa * sb;
    C.m[2][0] = -sa;       C.m[2][1] = 0;   C.m[2][2] = ca;
    return C;
}

Vec3 euler_rates(double phi, double theta, Vec3 w) {
    const double cf = std::cos(phi), sf = std::sin(phi);
    const double ct = std::cos(theta), tt = std::tan(theta);
    return {w.x + tt * (w.y * sf + w.z * cf), w.y * cf - w.z * sf, (w.y * sf + w.z * cf) / ct};
}

AirData air_data(Vec3 v) {
    const double V = norm(v);
    if (V < 1e-9) return {0, 0, 0};
    return {V, std::atan2(v.z, v.x), std::asin(std::clamp(v.y / V, -1.0, 1.0))};
}

}  // namespace fds
