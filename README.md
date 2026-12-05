# Aircraft Flight Dynamics and Trajectory Simulator

A small, modular C++17 simulator of aircraft flight dynamics and trajectory with
5 degrees of freedom, including pitch and roll. It is meant for teaching, so every run is
deterministic, nothing beyond a compiler and CMake is needed, and the code is short enough to read end to end.

- Equations of motion: rigid body over a flat, non-rotating earth.
- Atmosphere: International Standard Atmosphere (U.S. Standard Atmosphere 1976, 0 to 47 km).
- Aerodynamics: linear stability-derivative model (lift, drag polar, side force, roll and pitch moments).
- Integration: classical fourth-order Runge-Kutta (RK4) with a fixed time step.
- Output: a console table of values, a CSV time history, and SVG plots.
- Aircraft included: Cessna 172 and F-16, from documented reference data.
- V&V: 5 verification and validation test cases (43 automated checks), documented in the
  [technical report](docs/technical_report.md).

## What "5 DOF" means here

| DOF | Motion | How it is modelled |
|---|---|---|
| 1-3 | Translation (surge, sway, heave) | Full force equations in body axes |
| 4 | Roll | Roll-moment equation (aileron, roll damping, dihedral effect) |
| 5 | Pitch | Pitch-moment equation (elevator, static stability, pitch damping) |
| (6) | Yaw | Not a dynamic DOF. The yaw rate is set by the coordinated-flight condition (zero sideslip, as if an ideal rudder kept the ball centred), so heading still changes in a banked turn. |

## Build

Requires CMake 3.16+ and a C++17 compiler (GCC, Clang or MSVC). No other dependencies.

```bash
cmake -S . -B build
cmake --build build --config Release
```

This produces `build\Release\flightsim` (the simulator) and `build\Release\vv_tests` (the V&V suite).

## Usage

```bash
# Straight and level, trimmed Cessna 172 at 5000 ft and 55 m/s
.\build\Release\flightsim.exe --aircraft data\cessna172.txt --alt 1524 --speed 55 --time 60

# Phugoid: start 3 m/s faster than trim with the controls fixed
.\build\Release\flightsim.exe --aircraft data\cessna172.txt --alt 1524 --speed 55 --dv 3 --time 300

# Roll response to a 2 deg aileron step at t = 1 s
.\build\Release\flightsim.exe --aircraft data\cessna172.txt --aileron -2 --time 10

# F-16 level 60 deg bank turn, autopilot holding bank, altitude and speed
.\build\Release\flightsim.exe --aircraft data\f16.txt --alt 3000 --speed 150 --bank 60 --time 60 --out out/f16_turn
```

| Option | Meaning | Default |
|---|---|---|
| `--aircraft FILE` | Aircraft data file (required) | |
| `--alt M` | Initial altitude, m | 1500 |
| `--speed MPS` | Initial true airspeed, m/s (the aircraft starts trimmed) | 55 |
| `--heading DEG` | Initial heading, deg (0 = north) | 0 |
| `--dv MPS` | Airspeed perturbation from trim | 0 |
| `--time S` | Duration, s | 60 |
| `--dt S` | RK4 time step, s | 0.01 |
| `--elevator DEG` | Elevator step added to trim (positive = trailing edge down = nose down) | 0 |
| `--aileron DEG` | Aileron step added to trim (for both data files, negative rolls right) | 0 |
| `--step-time S`, `--step-dur S` | Start and length of the control step | 1, rest of run |
| `--bank DEG` | Engage the autopilot: hold this bank angle, the initial altitude and airspeed (limit 75 deg) | off |
| `--out PREFIX` | Output prefix | `out/run` |
| `--print-every S` | Console print interval | 5 |

### Output

- Console: a table of time, position, altitude, airspeed, angle of attack, roll, pitch, heading and load factor.
- `PREFIX.csv`: every time step (time, north/east/altitude, V, Mach, alpha, beta, phi, theta, psi, p, q, r, nz,
  elevator, aileron, throttle, thrust). Angles in degrees, everything else SI.
- `PREFIX_altitude.svg`, `PREFIX_airspeed.svg`, `PREFIX_attitude.svg`, `PREFIX_groundtrack.svg`: plots that open
  in any web browser.

![Cessna 172 30 deg turn ground track](docs/figures/example_c172_turn_groundtrack.svg)

## Verification and validation

```bash
.\build\Release\vv_tests.exe                # prints a Markdown results table, exit code 0 if all pass
.\build\Release\vv_tests.exe docs\figures   # also regenerates the report figures
ctest --test-dir build -C Release          # same suite through CTest
```

| # | Test case | Type | Reference |
|---|---|---|---|
| 1 | ISA atmosphere at 5 altitudes | Verification | U.S. Standard Atmosphere 1976 tables |
| 2 | RK4 order of accuracy; vacuum ballistic trajectory through the full equations of motion | Verification | Theory; closed-form solution |
| 3 | Coordinate transformations (DCM, Euler rates, wind angles) | Verification | Analytic identities |
| 4 | Cessna 172: trim equilibrium, phugoid, roll mode, top speed | Verification + validation | Linearised model; 1-DOF roll theory; Cessna 172N handbook |
| 5 | F-16: 60 deg level coordinated turn; engine thrust lapse | Verification + validation | Steady-turn relations; NASA TP-1538 engine table |

Latest results: [docs/vv_results.md](docs/vv_results.md). Discussion: [technical report](docs/technical_report.md).

## Repository layout

```
CMakeLists.txt          build: library fdsim, flightsim, vv_tests
src/
  math3.hpp             Vec3 / Mat3
  atmosphere.*          ISA model
  transforms.*          NED, body and wind frames; Euler kinematics; air data
  aircraft.*            aircraft data and file loader
  dynamics.*            aerodynamic forces/moments and 5-DOF equations of motion
  rk4.hpp               generic RK4 step
  trim.*                trim for level straight or turning flight
  simulator.*           time loop, control steps, autopilot
  output.*              CSV and SVG plot writers
  main.cpp              command-line interface
tests/vv_tests.cpp      the 5 V&V test cases
data/                   cessna172.txt, f16.txt (sources documented in each file)
docs/                   technical report, V&V results, figures
```

## Adding an aircraft

Copy `data/cessna172.txt`, change the values, and pass the new file with `--aircraft`. Keys are listed in
`src/aircraft.hpp`. Units are SI and derivatives are per radian; keys ending in `_deg` are in degrees.
The loader rejects unknown keys and reports missing required ones.

## Assumptions and limits

Flat, non-rotating earth; constant mass; principal-axis inertia (products of inertia neglected); linear
aerodynamics (no stall, no Mach effects, no alpha-dot terms); thrust along the body x axis and proportional to air
density; coordinated (zero-sideslip) yaw. See section 6 of the technical report for what each one means for results.
