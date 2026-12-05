# Technical report: a 5-DOF aircraft flight dynamics and trajectory simulator in C++

Project: Aircraft Flight Dynamics and Trajectory Simulator  
Author: Joseph (Omnibyter)  
Date: 29 November 2026  
Software version: the commit this report is stored with

## Abstract

This report documents the development of a modular, deterministic flight dynamics simulator written in C++17 that models aircraft flying on a flat earth surface. In total, 5 degrees of freedom are modeled: 3 translations, and roll and
pitch. Yaw is not a dynamic degree of freedom and is instead computed from the aircraft’s coordinated flight path. The simulator models the International Standard Atmosphere and uses a linear, stability-derivative-based aerodynamic model.
Flight dynamics are integrated using fourth-order Runge-Kutta integration. In addition to the general simulator, two specific aircraft are modeled using reference data from published sources. The verification and validation of the simulator
consists of 5 test cases with a total of 43 automated checks, which all pass. The atmosphere model agrees with the U.S. Standard Atmosphere 1976 tables to within 0.002 %. The RK4 integration shows its expected fourth-order convergence. The
rigid-body dynamics are verified to reproduce a closed-form solution for a ballistic trajectory to within round-off error, and the roll mode is verified to have the correct time constant to within 0.1 %. Steady-turns are verified to agree
with the closed-form solution to within 0.001 %. comparing simulated aircraft performance to published data for the two aircraft modeled, the top-end speed of the Cessna 172 is 6.3 % above the value published in the Cessna 172 Pilot’s
Operating Handbook, and the F-16 engine thrust-lapse is within 2.3 % of the NASA-provided table of thrust vs. altitude, using a simplified thrust model.

## 1. Introduction

### 1.1 Purpose and scope

This is an educational simulator, meaning that the fundamental parts of a flight simulator (atmosphere, reference frames, 
forces and moments of aerodynamic influence, equations of motion, numerical integration) have been kept very short to even enable a manual verification. Requirements were:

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

There are no dynamics in the yaw. Instead the yaw rate is computed based on the aircraft’s coordination. Hence the aircraft models assume an ideal rudder or even a perfect yaw damper as it keeps the turn-and-slip ball in the center. However,
the heading will change due to the banking of the aircraft. Consequently the simulator reproduces the turning trajectories of real aircraft, while there is no model for directional (weathercock) stability, adverse yaw, Dutch roll or even
spiral mode.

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

For the ISA, a simple model of the U.S. Standard Atmosphere 1976 is implemented, extending up to 47 km height in 4 gradient layers and 3 isothermal layers, with the corresponding temperature decrease and increase in kelvin per km, as well as
base altitudes in km above geopotential height. The constants for computation of pressure from height are standard gas constant R = 287.05287 J/(kg K) and adiabatic index gamma = 1.4. The input height is geopotential, and although in the
dynamics, as in a flat earth model, the difference between geopotential and geometric altitude is ignored, this difference is, however, accounted for in Test 1, when comparing with the tables of the U.S. Standard Atmosphere 1976 for
computation of atmosphere values.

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

First we find steady, level, and coordinated flight at constant altitude h, constant airspeed V, and constant bank angle phi by using a fixed-point iteration on alpha. From the equation for lift plus thrust component in the x-direction, we
get load factor n W = 1/cos(phi). The thrust T has to equal drag D. For a turn, we include pitch and yaw rates of steady turns in the trim equation. For trim of roll modes, aileron trim cancels term Clr r. Trimming reports whether the
current operating point is within given limits for throtle and control surfaces. If not, the program refuses to start simulation for current input and explains failure.

### 2.7 Autopilot

The optional autopilot (added with --bank) holds initial altitude and airspeed and keeps the bank angle chosen on the command line. The angular acceleration for the chosen natural frequency and damping factor (2.0 rad/s, 3.0 rad/s, 0.7) is
converted to surface deflection by the inverse of the matrix of inertia for the aircraft and the control derivative, keeping the same gains for both aircraft. A feed-forward term is added for the turn trim at current bank angle and
airspeed. Altitude is controlled by a pitch-attitude command and airspeed by a simple proportional throttle law.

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

In strict layers, no module depends on the module above it. Therefore “atmosphere and transforms” depends only on “math3”. “Dynamics” depends then only on “atmosphere and transforms” in addition to “math3”, whereas “trim and simulator”
depends only on “dynamics” in addition to “math3”, and “output” and the “command line interface” sit on top on `math3`; dynamics depends on those plus aircraft; trim and simulator depend on dynamics; output depends on trim
plus the command line. All source files are within the src/ directory. Aircraft are data files in JSON or yaml format. Thus, new aircraft can be added without any recompilation, by adding corresponding files to the appropriate sub-dirs
within the aircraft/ directory. External requirements for build are C++17 compiler and CMake. 

## 5. Verification and validation

Verification of the implemented mathematical functions checks if they correctly solve the equations assigned to them. Validation of the flight model equations checks if the assigned equations correctly model the real aircraft.
for the real aircraft. Each test case was set up with numeric pass/fail criteria and associated tolerances before actual results where compared.
compared. The INFO rows are only used for output comparison. The full output is in [vv_results.md](vv_results.md).
All 43 checks pass.

### Test 1: ISA atmosphere (verification)

Temperature, pressure and density are tested against the U.S. Standard Atmosphere 1976 tables at a series of geometric altitudes. For comparison with the U.S. Standard Atmosphere 1976 table the following geometric altitudes have been 
selected: 0 km, 5 km, 11.02 km, 20.06 km and 32.16 km. Note that the last three are the layer bases at 11 km geopotential, 20 km geopotential and 32 km geopotential respectively. The biggest deviations are 0.0008 % for pressure and 0.0012 %
for density. Given a tolerance of 0.01 %/0.02 % for the above two quantities, all of them are within the given bounds. The speed of sound at sea level is 340.294 m/s, matching the table’s value for this quantity.

### Test 2: RK4 integrator and equations of motion (verification)

(a) Order of accuracy: the harmonic oscillator x'' = -x was integrated to t = 10 s with dt = 0.05, 0.025 and
0.0125 s. The observed order, log2(e(dt) / e(dt/2)), is 3.95 and 3.98, which is consistent with the theoretical
value of 4.

(b) Ballsitic trajectory: As thrust and drag are set to zero, the complete set of 5-DOF equations (velocities in bodyaxes, gravity in bodyaxes, DCM in NED-inertial-space) has to reproduce the parabolic trajectory of a projectile in vacuum.
A 100 m/s launch at 30 deg matches the closed-form downrange and altitude curves over a 10 second time period to within 4e-11 m. RK4 is exact for a quadratic solution so the only remaining error is due to round-off. The gravity term and the 
frame transformations agree with each other as well.

### Test 3: coordinate transformations (verification)

This DCM is orthonormal (it has right vectors and determinant +1) within 1e-16, identical to the product of the following three elementary rotations: rotations R1(phi) R2(theta) R3(psi) (as used in the test code) for Single-axis cases 
(heading 90 deg maps east to body x; pitch 30 deg gives a gravity body-x component of -sin(30 deg)) are exact. A round trip from NED to body and The round trip from NED to body coordinates and back had a maximum error of 7e-15. All Euler 
rates as well as alpha and beta are correctly calculated according to their respective formulas.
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

The reference period is given by the eigenvalues of the model linearized by finite differences at trim. The state is (u, w, q, theta, h); the characteristic polynomial is computed by Faddeev-LeVerrier and solved
by Durand-Kerner. The difference to the nonlinear simulation is about 1.5 %. The remaining difference stems from the finite amplitude and from measuring a damped period. Lanchester's classic approximation, T = pi sqrt(2) V / g, is 17 % short of the true value for this classic approximation by Lanchester, which does not take into account the pitch dynamics and the drag. The short-period damping ratio from the linear model is 0.57.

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

The steady-turn relations above use the wind-axis bank angle mu, which is the bank of the lift vector about the velocity vector. If alpha and theta are not zero, then mu is not equal to the Euler roll angle phi. For the case of beta = 0, 
sin(mu) cos(gamma) = sin(phi) cos(theta). From the above plot, for phi = 60.25 deg then mu = 59.98 deg. Thus, using phi directly results in an apparent turn-rate error of about 1%, and this error results solely from using the wrong angle in 
the steady-turn relations above.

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

All requirements in section 1.1 have been met and all 43 V&V tests have been checked. The verification activities in the verification cases agree with the theoretical values for round-off errors or for RK4 as fourth-order Runge-Kutta 
method in the convergence test. In comparison with the published data for Cessna 172 and F-16 the model agrees within a few percent. The two biggest deviations are caused by the constant-thrust model in section 6.

Adding a sixth degree of freedom (yaw) to the airplane model, with appropriate Cn derivatives, and a corresponding rudder would make an interesting extension. Implementing a propeller thrust model T = eta P / V would also be very relevant. 
Nonlinear lookup-table aerodynamics as have been published for the F-16 in section 6 could be another option, and last but not least, a Mach-dependent drag rise could also be modeled.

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
