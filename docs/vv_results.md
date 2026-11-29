## V&V results

### Test 1 (verification): ISA atmosphere vs U.S. Standard Atmosphere 1976

| Quantity | Simulated | Reference | Error | Tolerance | Result | Reference source |
|---|---|---|---|---|---|---|
| T at Z = 0 m (K) | 288.15 | 288.15 | 0 | 0.01 | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| p at Z = 0 m (Pa) | 101325 | 101325 | 0 % | 0.01 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| rho at Z = 0 m (kg/m^3) | 1.225 | 1.225 | 1.48e-06 % | 0.02 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| T at Z = 5000 m (K) | 255.676 | 255.676 | 0.000457 | 0.01 | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| p at Z = 5000 m (Pa) | 54048.3 | 54048 | 0.000485 % | 0.01 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| rho at Z = 5000 m (kg/m^3) | 0.736429 | 0.73643 | 0.000188 % | 0.02 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| T at Z = 11019 m (K) | 216.65 | 216.65 | 2.84e-14 | 0.01 | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| p at Z = 11019 m (Pa) | 22631.9 | 22632.1 | 0.00077 % | 0.01 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| rho at Z = 11019 m (kg/m^3) | 0.363916 | 0.36392 | 0.00115 % | 0.02 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| T at Z = 20063 m (K) | 216.65 | 216.65 | 2.84e-14 | 0.01 | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| p at Z = 20063 m (Pa) | 5474.9 | 5474.89 | 0.000141 % | 0.01 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| rho at Z = 20063 m (kg/m^3) | 0.088035 | 0.088035 | 1.3e-05 % | 0.02 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| T at Z = 32162 m (K) | 228.65 | 228.65 | 3.19e-06 | 0.01 | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| p at Z = 32162 m (Pa) | 868.016 | 868.019 | 0.000324 % | 0.01 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| rho at Z = 32162 m (kg/m^3) | 0.013225 | 0.013225 | 0.000218 % | 0.02 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |
| speed of sound at Z = 0 m (m/s) | 340.294 | 340.294 | 3.52e-06 % | 0.01 % | PASS | U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), Table I |

### Test 2 (verification): RK4 order of accuracy and vacuum ballistic trajectory

| Quantity | Simulated | Reference | Error | Tolerance | Result | Reference source |
|---|---|---|---|---|---|---|
| observed order, dt 0.05 -> 0.025 | 3.95027 | 4 | 0.0497 | 0.1 | PASS | RK4 theory: global error O(dt^4) |
| observed order, dt 0.025 -> 0.0125 | 3.976 | 4 | 0.024 | 0.1 | PASS | RK4 theory: global error O(dt^4) |
| downrange at 10 s (m) | 866.025 | 866.025 | 4e-11 | 1e-06 | PASS | closed form: x = V0 cos(gamma0) t, h = h0 + V0 sin(gamma0) t - g0 t^2 / 2 |
| altitude at 10 s (m) | 1009.67 | 1009.67 | 1.44e-11 | 1e-06 | PASS | closed form: x = V0 cos(gamma0) t, h = h0 + V0 sin(gamma0) t - g0 t^2 / 2 |

### Test 3 (verification): coordinate transformations

| Quantity | Simulated | Reference | Error | Tolerance | Result | Reference source |
|---|---|---|---|---|---|---|
| max abs(C^T C - I) | 1.11022e-16 | 0 | 1.11e-16 | 1e-14 | PASS | orthonormal rotation matrix |
| det C | 1 | 1 | 0 | 1e-14 | PASS | proper rotation |
| max abs(C - R1 R2 R3) | 0 | 0 | 0 | 1e-14 | PASS | 3-2-1 Euler sequence definition |
| heading 90 deg: east -> body x | 1 | 1 | 0 | 1e-14 | PASS | geometry |
| pitch 30 deg: gravity body x | -0.5 | -0.5 | 5.55e-17 | 1e-14 | PASS | -sin(theta) |
| NED -> body -> NED round trip | 7.16072e-15 | 0 | 7.16e-15 | 1e-12 | PASS | C^-1 = C^T |
| Euler rate theta_dot (rad/s) | 0.144867 | 0.144867 | 0 | 1e-14 | PASS | theta_dot = q cos(phi) - r sin(phi) |
| alpha from (u,v,w)=(100,5,10) (deg) | 5.71059 | 5.71059 | 8.88e-16 | 1e-12 | PASS | atan(w/u) |
| beta from (u,v,w)=(100,5,10) (deg) | 2.84822 | 2.84822 | 0 | 1e-12 | PASS | asin(v/V) |
| body -> wind: lateral + vertical residual | 1.31839e-16 | 0 | 1.32e-16 | 1e-12 | PASS | wind x along V |

### Test 4 (verification + validation): Cessna 172 trim, phugoid, roll mode, top speed

| Quantity | Simulated | Reference | Error | Tolerance | Result | Reference source |
|---|---|---|---|---|---|---|
| trimmed flight: altitude change in 60 s (m) | 0 | 0 | 0 | 0.5 | PASS | equilibrium |
| trimmed flight: airspeed change in 60 s (m/s) | 0 | 0 | 0 | 0.05 | PASS | equilibrium |
| phugoid period (s) | 29.1033 | 29.5489 | 1.51 % | 3 % | PASS | eigenvalues of the linearised model (finite-difference Jacobian) |
| phugoid period (s) | 29.1033 | 24.9176 | 16.79 % | n/a | INFO | Lanchester approximation pi sqrt(2) V / g (neglects pitch dynamics) |
| short-period damping ratio | 0.570667 | nan | n/a | n/a | INFO | from linearised model, no reference |
| roll-mode time constant (s) | 0.098 | 0.0978909 | 0.111 % | 10 % | PASS | single-DOF roll approximation (e.g. Nelson, Flight Stability and Automatic Control) |
| roll rate 10 tau after step (deg/s) | 7.88622 | 7.63555 | 3.28 % | 5 % | PASS | single-DOF roll approximation (e.g. Nelson, Flight Stability and Automatic Control) |
| max level speed at sea level (kt) | 132.858 | 125 | 6.29 % | 15 % | PASS | Cessna 172N Pilot's Operating Handbook (1978), Sec. 1: 125 KTAS |

### Test 5 (verification + validation): F-16 60 deg level coordinated turn and thrust lapse

| Quantity | Simulated | Reference | Error | Tolerance | Result | Reference source |
|---|---|---|---|---|---|---|
| bank angle held (deg) | 60.2516 | 60 | 0.252 | 0.5 | PASS | autopilot command |
| turn rate (deg/s) | 6.48055 | 6.48047 | 0.00122 % | 1 % | PASS | steady level turn: psi_dot = g tan(mu)/V, n = 1/cos(mu), R = V^2/(g tan(mu)) |
| load factor norm(F_aero+thrust) / W | 1.99883 | 1.99883 | 0.000115 % | 1 % | PASS | steady level turn: psi_dot = g tan(mu)/V, n = 1/cos(mu), R = V^2/(g tan(mu)) |
| turn radius (m) | 1326.69 | 1326.7 | 0.00122 % | 1 % | PASS | steady level turn: psi_dot = g tan(mu)/V, n = 1/cos(mu), R = V^2/(g tan(mu)) |
| altitude deviation, max (m) | 0.105207 | 0 | 0.105 | 5 | PASS | autopilot altitude hold |
| military thrust at 10,000 ft, M 0 (N) | 41652.4 | 40701.2 | 2.34 % | 5 % | PASS | NASA TP-1538 / Stevens & Lewis engine table: 9150 lbf |

ALL PASSED: 0 check(s) failed
