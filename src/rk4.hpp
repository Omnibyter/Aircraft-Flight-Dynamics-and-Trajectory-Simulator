// Classical fourth-order Runge-Kutta step for a fixed-size state vector.
#pragma once
#include <array>
#include <cstddef>

namespace fds {

template <std::size_t N>
using Vector = std::array<double, N>;

template <std::size_t N>
Vector<N> axpy(const Vector<N>& x, double a, const Vector<N>& k) {
    Vector<N> r;
    for (std::size_t i = 0; i < N; ++i) r[i] = x[i] + a * k[i];
    return r;
}

// f(t, x) returns dx/dt. Advances x from t to t + dt.
template <std::size_t N, class F>
Vector<N> rk4_step(F&& f, double t, const Vector<N>& x, double dt) {
    const Vector<N> k1 = f(t, x);
    const Vector<N> k2 = f(t + 0.5 * dt, axpy(x, 0.5 * dt, k1));
    const Vector<N> k3 = f(t + 0.5 * dt, axpy(x, 0.5 * dt, k2));
    const Vector<N> k4 = f(t + dt, axpy(x, dt, k3));
    Vector<N> r;
    for (std::size_t i = 0; i < N; ++i) r[i] = x[i] + dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return r;
}

}  // namespace fds
