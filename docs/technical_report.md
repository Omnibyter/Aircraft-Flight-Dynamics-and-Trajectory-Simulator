# Technical report: a 5-DOF aircraft flight dynamics and trajectory simulator in C++

Project: Aircraft Flight Dynamics and Trajectory Simulator  
Author: Joseph (Omnibyter)  
Date: 29 November 2026  
Software version: the commit this report is stored with

## Abstract

This report describes a modular, deterministic C++17 simulator of aircraft flight dynamics over a flat earth. The
model has five degrees of freedom: three translations plus roll and pitch, with yaw set by a coordinated-flight
constraint. It uses the International Standard Atmosphere, a linear stability-derivative aerodynamic model, and
fourth-order Runge-Kutta integration. Two aircraft are modelled from documented reference data: a Cessna 172 and an
F-16. All 43 automated checks in the five verification and validation (V&V) test cases pass.
The atmosphere matches the U.S. Standard Atmosphere 1976 tables to within 0.002 %. RK4 shows its theoretical
fourth-order convergence. The rigid-body equations reproduce a closed-form ballistic trajectory to round-off, the roll-mode
time constant to 0.1 % and the steady-turn relations to 0.001 %. Against published aircraft data, the Cessna 172 top speed
is 6.3 % above the pilot's handbook value and the F-16 engine thrust lapse is within 2.3 % of the NASA table. Both
differences come from the simplified thrust model.

## 1. Introduction

### 1.1 Purpose and scope

The simulator is an educational tool. It is meant to show how the main parts of a flight simulation fit together:
atmosphere, reference frames, aerodynamic loads, equations of motion and numerical integration. Each part is kept
short enough to read and check by hand. The requirements were:

1. A modular C++ simulator with 5 degrees of freedom including pitch and roll, that outputs values and a plot.
2. RK4 numerical integration, coordinate transformations and aerodynamic force models.
3. Five V&V test cases using documented reference data for aircraft such as the Cessna 172 and F-16.
4. A GitHub repository with README, source code, tests and usage instructions.
5. This technical report.

Fixed modelling choices: ISA atmosphere, flat-earth approximation, deterministic behaviour (no noise, turbulence or
random numbers).

### 1.2 Definition of the five degrees of freedom

"5-DOF" has more than one meaning in the literature. The definition used here is:

| DOF | Motion | Governing equation |
|---|---|---|
| 1, 2, 3 | Surge, sway and heave (translation) | Newton's second law in body axes |
| 4 | Roll | Roll-moment equation |
| 5 | Pitch | Pitch-moment equation |

Yaw is not a dynamic degree of freedom. The yaw rate is computed at each instant from the coordinated-flight
condition, which holds sideslip at zero. Physically this is an aircraft with an ideal rudder or yaw damper that keeps
the turn-and-slip ball centred. Heading still changes when the aircraft banks, so turning trajectories are
reproduced. Directional (weathercock) stability, adverse yaw, the Dutch roll mode and the spiral mode are not
modelled.

## 2. Mathematical model

### 2.1 Reference frames and transformations

- NED frame (inertial under the flat-earth approximation): x north, y east, z down. Altitude h = -z.
- Body frame: x forward through the nose, y out the right wing, z down through the belly.
- Wind frame: x along the air-relative velocity.

The body attitude is given by 3-2-1 Euler angles (yaw psi, pitch theta, roll phi). The direction cosine matrix
from NED to body is

```
C_bn = R1(phi) R2(theta) R3(psi) =
[ ct cp              ct sp              -st   ]
[ sf st cp - cf sp   sf st sp + cf cp   sf ct ]
[ cf st cp + sf sp   cf st sp - sf cp   cf ct ]
```

with c = cos, s = sin, f = phi, t = theta, p = psi. Its transpose maps body to NED.

Air data come from the body velocity (u, v, w): V = |(u, v, w)|, alpha = atan2(w, u), beta = asin(v / V). The
body-to-wind matrix is

```
C_wb = [  ca cb   sb   sa cb ]
       [ -ca sb   cb  -sa sb ]
       [ -sa      0    ca    ]
```

The Euler-angle rates follow from the body rates (p, q, r):

```
phi_dot   = p + tan(theta) (q sin(phi) + r cos(phi))
theta_dot = q cos(phi) - r sin(phi)
psi_dot   = (q sin(phi) + r cos(phi)) / cos(theta)
```

These are singular at theta = +/-90 deg. That is acceptable for the flight conditions this tool covers.

### 2.2 Equations of motion

State vector (11 elements): x = [x_N, y_E, z_D, u, v, w, phi, theta, psi, p, q].

Translational dynamics in body axes, with F the aerodynamic plus thrust force and g_b = C_bn (0, 0, g0):

```
(u_dot, v_dot, w_dot) = F / m + g_b - (p, q, r) x (u, v, w)
```

Rotational dynamics for roll and pitch, assuming principal axes (products of inertia neglected):

```
p_dot = (L + (Iyy - Izz) q r) / Ixx
q_dot = (M + (Izz - Ixx) p r) / Iyy
```

Coordinated-flight yaw rate: the value of r that makes v_dot = 0 when sideslip is zero (side force neglected):

```
r = (g0 sin(phi) cos(theta) + p w) / u
```

Position kinematics: (x_N, y_E, z_D)_dot = C_bn^T (u, v, w). Mass is constant and g0 = 9.80665 m/s^2.

### 2.3 Atmosphere

The ISA is implemented with the U.S. Standard Atmosphere 1976 layer structure to 47 km: lapse rates of
-6.5, 0, +1.0 and +2.8 K/km with base altitudes of 0, 11, 20 and 32 km, and sea-level values T0 = 288.15 K and
p0 = 101325 Pa. Pressure is integrated layer by layer (power law for gradient layers, exponential for isothermal
layers), with R = 287.05287 J/(kg K) and gamma = 1.4. The input altitude is geopotential. On a flat earth the
difference from geometric altitude is ignored in the dynamics, but it is accounted for when comparing with the
tables in Test 1.

### 2.4 Aerodynamic model

Linear stability derivatives with nondimensional rates p_hat = p b / 2V, q_hat = q c / 2V, r_hat = r b / 2V:

```
CL = CL0 + CLa alpha + CLq q_hat + CLde de
CD = CD0 + K CL^2                          (parabolic drag polar)
CY = CYb beta
Cl = Clb beta + Clp p_hat + Clr r_hat + Clda da
Cm = Cm0 + Cma alpha + Cmq q_hat + Cmde de
```

Lift, drag and side force act in the wind frame as (-D, Y, -L) = q_bar S (-CD, CY, -CL) and are rotated into body
axes with C_wb^T. Moments are L = q_bar S b Cl and M = q_bar S c Cm.

### 2.5 Propulsion

Thrust acts along the body x axis: T = throttle * T_max * rho / rho0, with T_max the sea-level static value. This
is a reasonable first approximation for a turbofan at low Mach number (validated in Test 5). For a propeller it
overestimates thrust at high speed (see Test 4d).

### 2.6 Trim

Steady, level, coordinated flight at altitude h, airspeed V and bank angle phi is found by fixed-point
iteration on alpha. Elevator is eliminated with Cm = 0. Lift plus the thrust component then balances the load
factor n W, where n = 1 / cos(phi). Thrust balances drag: T cos(alpha) = D. For a turn, the pitch and yaw rates of
the steady turn are included, and aileron trim cancels the Clr r term. The trim reports whether the result is
within the throttle and control-surface limits. If it is not, the simulator refuses to start and says why.

### 2.7 Autopilot

An optional autopilot (enabled by `--bank`) holds a bank angle, the initial altitude and the initial airspeed. Each
loop asks for an angular acceleration with a chosen natural frequency (roll 2 rad/s, pitch 3 rad/s, damping 0.7).
That acceleration is converted to a surface deflection using the aircraft's own inertia and control derivative, so
the same gains work for both aircraft. Feed-forward comes from the turn trim at the current bank angle and speed.
Altitude is held through a pitch-attitude command, and airspeed through a proportional throttle law.

### 2.8 Numerical integration

The classical RK4 method advances the state with a fixed step (default dt = 0.01 s). Controls are held constant
over each step (zero-order hold). The integrator is a generic template over `std::array<double, N>`. The same code
integrates the aircraft and the test problems in Test 2.

## 3. Aircraft data

### 3.1 Cessna 172

Source: J. Scott and M. Selig, UIUC Applied Aerodynamics Group, *Cessna 172 Linear Model* (2000), taken from
T. Peden's FlightGear 0.7.1 C172 model. The UIUC page notes that the data are very similar to the Cessna 182 data
in Roskam, *Airplane Flight Dynamics and Automatic Flight Controls, Part I* (1995), pp. 480-482. The values were
converted from imperial to SI units. No flight condition is published with this set.

| Parameter | Value | Parameter | Value |
|---|---|---|---|
| Mass | 1043.26 kg (2300 lb) | S, b, c | 16.165 m^2, 10.912 m, 1.4935 m |
| Ixx, Iyy, Izz | 1285.3, 1824.9, 2666.9 kg m^2 | T_max | 1556.9 N (350 lbf) |
| CL0, CLa, CLq, CLde | 0.31, 5.143, 3.9, 0.43 | CD0, K | 0.031, 0.054 |
| Cm0, Cma, Cmq, Cmde | -0.015, -0.89, -12.4, -1.28 | CYb | -0.31 |
| Clb, Clp, Clr, Clda | -0.089, -0.47, 0.096, -0.178 | Limits | de -23/+28 deg, da -15/+20 deg |

### 3.2 F-16

Source: the NASA TP-1538 wind-tunnel data (Nguyen et al., 1979) as published in Stevens, Lewis and Johnson,
*Aircraft Control and Simulation*. The tables were read from the open-source AeroBenchVVPython port of that model.
The source model uses nonlinear lookup tables. For this linear simulator they were linearised over alpha = 0 to
10 deg with beta and elevator near zero. The centre of gravity is placed at 0.30 c (the tables are referenced to
0.35 c) so that the bare airframe is statically stable without the F-16's fly-by-wire system.

| Derivative | Value | How it was obtained |
|---|---|---|
| CL0, CLa | 0.100, 3.58 /rad | CL = -CZ cos(alpha) + CX sin(alpha) from the CZ and CX tables at alpha = 0 and 10 deg |
| CD0, K | 0.0196, 0.144 | Polar fit through the alpha = 0 and 10 deg points (CD = -CX cos(alpha) - CZ sin(alpha)) |
| CLde | 0.435 /rad | CZ elevator term -0.19 (de / 25 deg) |
| CLq | 30 /rad | CZq damping table, mean of alpha = 0 and 5 deg (-28.9, -31.4) |
| Cm0, Cma | -0.014, -0.164 /rad | Cm table plus the CG shift term CZ (0.35 - 0.30), fitted over 0 to 10 deg |
| Cmq | -5.24 /rad | Cmq damping table, alpha = 0 and 5 deg |
| Cmde | -0.544 /rad | Cm table slope between de = -12 and +12 deg at alpha = 0 |
| CYb | -1.146 /rad | CY = -0.02 beta (deg) |
| Clb | -0.115 /rad | Cl table at beta = 5 deg, alpha about 2.5 deg |
| Clp, Clr | -0.43, 0.088 /rad | Damping tables, alpha = 0 to 5 deg |
| Clda | -0.1475 /rad | dlda table at beta = 0, per 20 deg of aileron |

Mass 9294.2 kg (20,490 lb), Ixx/Iyy/Izz = 12,875 / 75,674 / 85,552 kg m^2 (Ixz = 982 slug ft^2 neglected),
S = 27.871 m^2, b = 9.144 m, c = 3.4503 m. T_max = 56,403 N, which is military power at sea level and Mach 0
(12,680 lbf) in the engine table. These linear values are approximations made for this project. They are valid
roughly for alpha < 12 deg and Mach < 0.6.

## 4. Software design

| Module | Responsibility |
|---|---|
| `math3.hpp` | `Vec3` and `Mat3` types and operations |
| `atmosphere.*` | ISA model |
| `transforms.*` | DCMs, Euler-rate kinematics, air data |
| `aircraft.*` | Aircraft data structure and text-file loader with validation |
| `dynamics.*` | Aerodynamic and thrust loads, 5-DOF state derivative |
| `rk4.hpp` | Generic RK4 step |
| `trim.*` | Level straight or turning trim |
| `simulator.*` | Time loop, control steps, autopilot, ground-contact stop |
| `output.*` | CSV and SVG writers (no plotting library needed) |
| `main.cpp` | Command-line interface |
| `tests/vv_tests.cpp` | V&V suite |

The modules form a strict layering, with no module depending on one above it: atmosphere and transforms depend only
on `math3`; dynamics depends on those plus aircraft; trim and simulator build on dynamics; output and the command
line sit on top. Aircraft are data files, so adding one needs no recompilation. Bad input (missing keys, unknown
keys, infeasible trim, invalid numbers on the command line) produces an error message and a non-zero exit code. The
only external requirements are a C++17 compiler and CMake.

## 5. Verification and validation

Verification asks whether the equations are solved correctly. Validation asks whether they are the right equations
for the real aircraft. Each test case has numeric pass/fail criteria with tolerances set before the results were
compared. Rows marked INFO are printed for comparison only. The full output is in [vv_results.md](vv_results.md).
All 43 checks pass.

### Test 1: ISA atmosphere (verification)

Temperature, pressure and density were compared with the U.S. Standard Atmosphere 1976 tables at geometric
altitudes of 0, 5, 11.02, 20.06 and 32.16 km. The last three are the layer bases at 11, 20 and 32 km geopotential.
The largest errors are 0.0008 % in pressure and 0.0012 % in density, against tolerances of 0.01 % and 0.02 %. Sea
level speed of sound is 340.294 m/s, which matches the table.

### Test 2: RK4 integrator and equations of motion (verification)

(a) Order of accuracy: the harmonic oscillator x'' = -x was integrated to t = 10 s with dt = 0.05, 0.025 and
0.0125 s. The observed order, log2(e(dt) / e(dt/2)), is 3.95 and 3.98, which is consistent with the theoretical
value of 4.

(b) Ballistic trajectory: with aerodynamics and thrust set to zero, the full 5-DOF equations (body-axis velocities,
gravity rotated into body axes, DCM back to NED) must reproduce a vacuum parabola. A 100 m/s launch at 30 deg
matches the closed-form downrange and altitude after 10 s to within 4e-11 m. RK4 is exact for a
quadratic solution, so the residual is round-off, and the gravity term and frame transformations agree with each
other.

### Test 3: coordinate transformations (verification)

The DCM is orthonormal and has determinant +1 to within 1e-16. It is identical to the product of three elementary
rotations R1(phi) R2(theta) R3(psi) built independently in the test. Single-axis cases (heading 90 deg maps east to
body x; pitch 30 deg gives a gravity body-x component of -sin(30 deg)) are exact. A round trip from NED to body and
back has 7e-15 error. The Euler rates and the alpha and beta calculations match their formulas. The airspeed vector
maps to (V, 0, 0) in wind axes.

### Test 4: Cessna 172 (verification and validation)

Flight condition: 1524 m (5000 ft), 55 m/s (107 kt).

| Check | Simulated | Reference | Error | Tolerance |
|---|---|---|---|---|
| Altitude change in 60 s of trimmed flight | 0 m | 0 m | 0 | 0.5 m |
| Airspeed change in 60 s of trimmed flight | 0 m/s | 0 | 0 | 0.05 m/s |
| Phugoid period (+3 m/s start, controls fixed) | 29.10 s | 29.55 s (linearised model) | 1.5 % | 3 % |
| Phugoid period vs Lanchester's approximation (INFO) | 29.10 s | 24.92 s | 16.8 % | none |
| Roll-mode time constant, 2 deg aileron step | 0.0980 s | 0.0979 s | 0.11 % | 10 % |
| Roll rate 10 time constants after the step | 7.89 deg/s | 7.64 deg/s | 3.3 % | 5 % |
| Maximum level speed at sea level, full throttle | 132.9 kt | 125 kt (Cessna 172N POH) | 6.3 % | 15 % |

#### Trim

Altitude and airspeed do not change in 60 s, so the trim solution is an exact equilibrium of the
nonlinear equations of motion.

#### Phugoid

The reference period comes from the eigenvalues of the model linearised by finite differences at
trim. The state is (u, w, q, theta, h); the characteristic polynomial is computed by Faddeev-LeVerrier and solved
by Durand-Kerner. The nonlinear simulation agrees to 1.5 %. The remaining difference comes from the finite
amplitude and from measuring a damped period. Lanchester's classic approximation, T = pi sqrt(2) V / g, is 17 %
shorter. That is expected because it neglects pitch dynamics and drag, so it is shown for information only. The
short-period damping ratio from the linear model is 0.57.

![Cessna 172 phugoid](figures/t4_c172_phugoid_altitude.svg)

#### Roll mode

The single-DOF roll approximation gives tau = -Ixx / L_p with L_p = q_bar S b^2 Clp / (2V), and
p_ss = -(Clda da / Clp)(2V / b). The simulated time constant matches to 0.1 %. The roll rate is 3.3 % higher than
p_ss one second after the step because the bank angle is building up and dihedral effect and yaw-rate coupling
(Clr r) begin to act. The single-DOF model leaves these out.

![Cessna 172 roll mode](figures/t4_c172_roll_mode.svg)

#### Top speed (validation)

Bisection on trim speed at sea level with throttle = 1 gives 132.9 kt. The Cessna 172N
Pilot's Operating Handbook gives 125 KTAS. The 6.3 % overestimate is expected: the constant-thrust model ignores the
fall-off of propeller thrust with airspeed, and the 350 lbf value is a static thrust.

### Test 5: F-16 (verification and validation)

Flight condition: 3000 m, 150 m/s (Mach 0.46). The autopilot commands 60 deg of bank while holding altitude and
speed. Results are averaged over the steady part of the turn, t = 30 to 60 s.

The steady-turn relations use the wind-axis bank angle mu, which is the bank of the lift vector about the velocity
vector. When alpha and theta are not zero, mu differs from the Euler roll angle phi. For beta = 0,
sin(mu) cos(gamma) = sin(phi) cos(theta). Here phi = 60.25 deg and mu = 59.98 deg. Using phi directly gives an
apparent turn-rate error of about 1 %, all of it caused by putting the wrong angle into the formulas.

| Check | Simulated | Reference | Error | Tolerance |
|---|---|---|---|---|
| Bank angle held | 60.25 deg | 60 deg | 0.25 deg | 0.5 deg |
| Turn rate | 6.4806 deg/s | g tan(mu) / V = 6.4805 deg/s | 0.001 % | 1 % |
| Load factor (aero + thrust force / weight) | 1.99883 | 1 / cos(mu) = 1.99883 | 0.0001 % | 1 % |
| Turn radius | 1326.69 m | V^2 / (g tan(mu)) = 1326.70 m | 0.001 % | 1 % |
| Maximum altitude deviation | 0.11 m | 0 | 0.11 m | 5 m |
| Military thrust at 10,000 ft, Mach 0 (validation) | 41,652 N | 40,701 N (9150 lbf, NASA TP-1538 table) | 2.3 % | 5 % |

Agreement to 0.001 % with the steady-turn relations verifies the coupling between translational
dynamics, roll and pitch dynamics, the coordinated yaw rate and the Euler kinematics. The thrust check validates the
T proportional to rho assumption against the source engine table.

![F-16 ground track](figures/t5_f16_turn_groundtrack.svg)
![F-16 load factor](figures/t5_f16_turn_load_factor.svg)

## 6. Limitations

| Assumption | Effect | When it matters |
|---|---|---|
| Flat, non-rotating earth | No Coriolis effect or earth curvature | Long range or high speed (well above 100 km or Mach 2) |
| Coordinated yaw (5 DOF) | No sideslip dynamics, Dutch roll, spiral mode or adverse yaw | Engine-out, crosswind and rudder studies |
| Linear aerodynamics | No stall, no post-stall behaviour, no compressibility | High alpha (above about 12 to 15 deg) or Mach above about 0.6 |
| No alpha-dot terms | Slightly lower short-period damping | Fast pitch manoeuvres |
| Products of inertia neglected | No roll-yaw inertial coupling | Large F-16 manoeuvres (Ixz is about 1.6 % of Izz) |
| Thrust along x, proportional to rho, speed-independent | Overestimates propeller thrust at speed | Propeller aircraft performance (Test 4d) |
| Constant mass | No fuel burn | Long simulations |
| F-16 without fly-by-wire, CG moved to 0.30 c | Stable bare airframe; not the real aircraft's handling | Any comparison with real F-16 handling qualities |

## 7. Conclusions

All five requirements in section 1.1 are met and all 43 V&V checks pass. The verification cases agree with theory
to round-off, or to RK4's fourth-order accuracy in the convergence test. Against published Cessna 172 and F-16 data
the model is within a few percent, and the two largest differences trace back to the constant-thrust model
(section 6).

Possible extensions are a sixth (yaw) degree of freedom with Cn derivatives and a rudder; a propeller thrust model
T = eta P / V; nonlinear lookup-table aerodynamics (the F-16 tables are already referenced); and a Mach-dependent
drag rise.

## References

1. *U.S. Standard Atmosphere, 1976.* NOAA, NASA and USAF, Washington DC, 1976.
2. Stevens, B. L., Lewis, F. L. and Johnson, E. N., *Aircraft Control and Simulation*, 3rd ed., Wiley, 2016.
3. Nguyen, L. T. et al., *Simulator Study of Stall/Post-Stall Characteristics of a Fighter Airplane With Relaxed
   Longitudinal Static Stability*, NASA TP-1538, 1979.
4. Bak, S. et al., AeroBenchVVPython (Python port of the Stevens and Lewis F-16 model),
   https://github.com/stanleybak/AeroBenchVVPython
5. Scott, J. and Selig, M., *Cessna 172 Linear Model*, UIUC Applied Aerodynamics Group, 2000. FlightGear
   `Aircraft-uiuc/models/cessna172/linear.html`.
6. Roskam, J., *Airplane Flight Dynamics and Automatic Flight Controls, Part I*, DARcorporation, 1995.
7. Cessna Aircraft Company, *Cessna Model 172N Pilot's Operating Handbook*, 1978, Section 1 (performance
   specifications).
8. Nelson, R. C., *Flight Stability and Automatic Control*, 2nd ed., McGraw-Hill, 1998.
