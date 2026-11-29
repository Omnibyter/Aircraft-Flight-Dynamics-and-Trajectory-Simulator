// Coordinate transformations between the flat-earth NED frame, the body
// frame and the wind frame, plus Euler-angle kinematics.
//
// NED: x north, y east, z down (inertial under the flat-earth approximation).
// Body: x forward through the nose, y out the right wing, z down.
// Euler angles use the aerospace 3-2-1 sequence (yaw psi, pitch theta, roll phi).
#pragma once
#include "math3.hpp"

namespace fds {

// Direction cosine matrix that maps NED components into body components.
Mat3 dcm_body_from_ned(double phi, double theta, double psi);

// Maps body components into wind-axis components (x along the airspeed).
Mat3 dcm_wind_from_body(double alpha, double beta);

// Euler-angle rates [phi_dot, theta_dot, psi_dot] from body rates p, q, r.
// Singular at theta = +/-90 deg.
Vec3 euler_rates(double phi, double theta, Vec3 pqr);

struct AirData {
    double V, alpha, beta;  // m/s, rad, rad
};
// Airspeed, angle of attack and sideslip from body-axis air-relative velocity.
AirData air_data(Vec3 v_body);

}  // namespace fds
