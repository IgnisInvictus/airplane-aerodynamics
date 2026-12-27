# Airplane Aerodynamics — 6-DOF Compressible Flight Simulator (C++17)

A dependency-free **C++17 6-DOF rigid-body flight simulator** modeling a light supersonic fighter/trainer (T-38 / F-5 class) across **subsonic, transonic, supersonic, and post-stall** regimes using **Blade Element Theory (BET)**, quaternions, RK4 integration, a 7-layer US Standard Atmosphere, a damped Newton-Raphson trim solver, and a linearized flight-dynamics eigenmode analyzer.

---

## Highlights

- **Zero external C++ dependencies** — pure standard C++17 built with CMake (`aero_core` static library + `airplane_sim` CLI + `aero_tests` test suite).
- **7-layer US Standard Atmosphere 1976** (`-5 km` to `86 km`) with continuous hydrostatic temperature, density, and speed of sound across all layer boundaries.
- **Compressible Blade Element Theory (BET)** over 20 discrete strips (swept tapered wings, all-moving horizontal stabilator, and vertical fin/rudder) with precomputed strip caches:
  - DATCOM/Polhamus subsonic lift-curve slope using half-chord sweep ($\Lambda_{c/2}$).
  - Ackeret linearized supersonic lift-curve slope with finite-AR tip Mach-cone loss.
  - $C^1$-continuous cubic Hermite blending across Mach `0.85–1.20`.
  - Korn drag-divergence + transonic/supersonic thickness wave drag, Sears-Haack-style area-ruled fuselage wave drag, high-AoA crossflow drag, and Munk slender-body destabilizing pitch/yaw moment.
  - Supersonic aerodynamic center aft shift ("Mach tuck", `25% → 50%` chord).
  - Wing-on-tail downwash with first-order wake convection lag ($\tau = l_t / V$).
  - Mach-dependent sigmoid stall blending into a flat-plate post-stall model.
  - Jones simple-sweep sideslip coupling ($C_{l_\beta}$) and signed orthogonal wind-axis force decomposition (lift, drag, side force).
- **Full 6-DOF Rigid-Body Dynamics & RK4 Integrator** at 200 Hz (`dt = 0.005 s`):
  - Unit-quaternion attitude kinematics (no gimbal lock during integration).
  - Coupled inertia tensor including product of inertia $I_{xz}$.
  - First-order turbojet spool-up/spool-down lag with density lapse and Mach ram-pressure recovery.
  - First-order control-surface hydraulic actuator lag with slew-rate limiting.
  - Steady NED wind vector and 1-cosine vertical gust modeling.
- **Damped 3D Newton-Raphson Trim Solver** solving $(\dot{u}, \dot{w}, \dot{q}) = (0, 0, 0)$ for steady level, climb, or descent flight-path angles ($\gamma$) using boundary-safe finite-difference Jacobians, Armijo-style backtracking line search, and diagnostic failure reporting.
- **Linearization & Flight-Dynamics Eigenmode Analyzer** (`--analyze`): numerically extracts longitudinal (`A_lon`, `B_lon`) and lateral-directional (`A_lat`, `B_lat`) state-space matrices and computes eigenvalues via Householder Hessenberg reduction + Francis double-shift QR iteration to classify **Short Period, Phugoid, Dutch Roll, Roll Subsidence, and Spiral** modes.

---

## Project Structure

```text
airplane_aerodynamics/
├── CMakeLists.txt              # Library, warning interface target, CLI & CTest config
├── include/
│   ├── constants.hpp           # Physical constants, unit conversions, smoothstep & Hermite
│   ├── vec3.hpp                # 3D vector math
│   ├── quaternion.hpp          # Unit quaternion (Body FRD <-> Inertial NED) & Euler helpers
│   ├── atmosphere.hpp          # US Standard Atmosphere 1976 interface
│   ├── aero.hpp                # BET strip/aircraft definitions, cache, validation & aero solver API
│   ├── dynamics.hpp            # 6-DOF rigid-body state, actuators, wake lag, propulsion & RK4 API
│   ├── trim.hpp                # Damped steady-flight trim solver & state builder API
│   └── linearize.hpp           # 4x4 QR eigensolver & flight-dynamics mode analyzer API
├── src/
│   ├── atmosphere.cpp          # 7-layer ISA implementation
│   ├── aero.cpp                # Supersonic trainer geometry, fuselage, downwash & BET solver
│   ├── dynamics.cpp            # 6-DOF EOM, jet thrust, actuator/wake dynamics, RK4 stepping
│   ├── trim.cpp                # Damped 3x3 Newton-Raphson trim solver
│   ├── linearize.cpp           # Hessenberg/Francis QR eigensolver & linearization
│   └── main.cpp                # Demo flight profile, autopilot, CLI, wind/gust & CSV export
├── tests/
│   └── test_aero.cpp           # Unit & physics-invariant test suite (CTest)
├── scripts/
│   └── plot_telemetry.py       # Optional matplotlib 3x2 telemetry & ground-track dashboard
└── .github/workflows/ci.yml    # GitHub Actions CI (Linux GCC/Clang, Windows MSVC, ASan/UBSan)
```

---

## Coordinate Frames & Sign Conventions

```text
      Body Frame (FRD)                       Inertial Frame (NED)
          +X (Forward / Nose)                    +X (North)
         /                                      /
        o -----> +Y (Right Wing)               o -----> +Y (East)
        |                                      |
        v                                      v
       +Z (Down)                              +Z (Down, Altitude = -posNED.z)
```

| Quantity / Control | Positive (`+`) Convention |
| --- | --- |
| Roll ($\phi$, $p$, $M_x$) | Right wing down |
| Pitch ($\theta$, $q$, $M_y$) | Nose up |
| Yaw ($\psi$, $r$, $M_z$) | Nose right (clockwise from North) |
| Angle of Attack ($\alpha$) | `atan2(velAirBody.z, velAirBody.x)` (nose above relative wind) |
| Elevator (`ctrl.elevator`) | Trailing edge down → nose-down pitch moment (`-My`) |
| Aileron (`ctrl.aileron`) | Right roll command → right wing down (`+Mx`) |
| Rudder (`ctrl.rudder`) | Trailing edge left → nose-left yaw moment (`-Mz`) |
| Throttle (`ctrl.throttle`) | `[0.0, 1.0]` commanded (lagged by engine spool dynamics) |

---

## Build, Run & Test

### Prerequisites
- CMake `>= 3.16`
- A C++17 compiler (GCC, Clang, or MSVC)
- *(Optional)* Python 3 + `matplotlib` for plotting CSV telemetry

### Build & Run Tests
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DAERO_WERROR=ON
cmake --build build --config Release
ctest --test-dir build --output-on-failure -C Release
```

*(On Windows with MSYS2/MinGW + Ninja, you can pass `-G Ninja` to `cmake -S . -B build`.)*

### Run the Simulation
```bash
# Default 75-second demo (Trim -> Banked Turn -> Supersonic Dash -> High-AoA Stall -> Recovery)
./build/airplane_sim

# Print linearized flight-dynamics eigenmodes and export 20 Hz CSV telemetry
./build/airplane_sim --analyze --csv output/telemetry.csv

# Steady crosswind + 1-cosine vertical gust encounter
./build/airplane_sim --wind-e 15 --gust-amp 6 --gust-time 15 --csv output/gust.csv

# Plot telemetry (requires matplotlib)
python scripts/plot_telemetry.py output/telemetry.csv --out output/flight_profile.png
```

### CLI Options
```text
--alt <meters>        Initial cruise altitude in meters (default: 9000, range: [-5000, 86000])
--mach <value>        Initial cruise Mach number (default: 0.75, range: [0.05, 5.0])
--gamma <deg>         Initial flight-path angle in degrees (default: 0, range: [-45, 45])
--dt <seconds>        RK4 integration timestep (default: 0.005, range: [1e-5, 0.1])
--duration <seconds>  Total simulation duration (default: 75, range: [0, 100000])
--wind-n <m/s>        Steady North wind component (default: 0)
--wind-e <m/s>        Steady East wind component (default: 0)
--wind-d <m/s>        Steady Down wind component (default: 0)
--gust-amp <m/s>      1-cosine vertical gust amplitude (default: 0)
--gust-time <seconds> Vertical gust start time (default: 15)
--analyze             Print linearized flight-dynamics eigenmodes
--csv <path>          Export flight telemetry to a CSV file
--csv-dt <seconds>    Telemetry CSV sampling interval (default: 0.05)
--quiet               Suppress console telemetry table
-h, --help            Show help message
```

---

## Known Modeling Assumptions & Limitations

To keep the solver fast and self-contained, a few higher-order aerodynamic effects remain simplified:
- **Simplified downwash factor** — wing-on-tail downwash uses a single representative factor (`0.35`) with Mach and stall attenuation plus first-order wake lag rather than a spanwise horseshoe-vortex wake sheet.
- **No store/gear/flap configuration or fuel-burn mass variation** — mass and inertia tensor remain constant throughout the flight.
- **Geopotential height approximation** — `sampleAtmosphere()` treats geometric altitude directly as geopotential altitude (negligible error within normal atmospheric flight altitudes).
- **Rigid airframe** — no aeroelastic wing twist, flutter, or control reversal.

---

## Quick Glossary (For Non-Aerospace Readers)

- **6-DOF (Six Degrees of Freedom):** Motion in 3D translation ($x, y, z$) plus 3D rotation (roll, pitch, yaw).
- **Blade Element Theory (BET):** Slicing each wing/tail into strips, computing local airflow velocity (including rotation $\boldsymbol{\omega} \times \mathbf{r}$), and summing every strip's lift, drag, and torque about the center of gravity.
- **Trim:** Finding the exact angle of attack, elevator deflection, and throttle where all forces and pitching moments cancel out so the aircraft flies straight hands-off.
- **Eigenmodes (Short Period, Phugoid, Dutch Roll, Roll Subsidence, Spiral):** The natural oscillation and decay patterns of an aircraft after a small disturbance—used by flight-dynamics engineers to evaluate handling qualities.
- **Wave Drag & Mach Tuck:** Near Mach 1, shock waves form over the wings and fuselage, causing a sharp drag spike (wave drag) and shifting the wing's lift center backward (Mach tuck), which pitches the nose down.
- **RK4 (4th-Order Runge-Kutta):** A classic numerical integrator that samples derivatives four times per timestep to keep the trajectory accurate over long simulations.
