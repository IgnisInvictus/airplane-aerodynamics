# Airplane Aerodynamics — 6-DOF Compressible Flight Simulator (C++17)

A dependency-free **C++17 6-DOF rigid-body flight simulator** modeling a light supersonic fighter/trainer (T-38 / F-5 class) across **subsonic, transonic, supersonic, and post-stall** regimes using **Blade Element Theory (BET)**, quaternions, RK4 integration, a 7-layer US Standard Atmosphere, and a Newton-Raphson longitudinal trim solver.

---

## Highlights

- **Zero external C++ dependencies** — pure standard C++17 built with CMake (`aero_core` static library + `airplane_sim` CLI + `aero_tests` test suite).
- **7-layer US Standard Atmosphere 1976** (`-5 km` to `86 km`) with continuous hydrostatic temperature, density, and speed of sound across all layer boundaries.
- **Compressible Blade Element Theory (BET)** over 20 discrete strips (swept tapered wings, all-moving horizontal stabilator, and vertical fin/rudder):
  - DATCOM/Polhamus subsonic lift-curve slope using half-chord sweep ($\Lambda_{c/2}$).
  - Ackeret linearized supersonic lift-curve slope with finite-AR tip Mach-cone loss.
  - $C^1$-continuous cubic Hermite blending across Mach `0.85–1.20`.
  - Korn drag-divergence + transonic/supersonic thickness wave drag, plus Sears-Haack-style area-ruled fuselage wave drag and high-AoA crossflow drag.
  - Supersonic aerodynamic center aft shift ("Mach tuck", `25% → 50%` chord).
  - Mach-dependent sigmoid stall blending into a flat-plate post-stall model.
  - Jones simple-sweep sideslip coupling ($C_{l_\beta}$).
- **Full 6-DOF Rigid-Body Dynamics & RK4 Integrator** at 200 Hz (`dt = 0.005 s`):
  - Unit-quaternion attitude kinematics (no gimbal lock during integration).
  - Coupled inertia tensor including product of inertia $I_{xz}$.
  - First-order turbojet spool-up/spool-down lag with density lapse and Mach ram-pressure recovery.
- **3D Newton-Raphson Longitudinal Trim Solver** solving $(\dot{u}, \dot{w}, \dot{q}) = (0, 0, 0)$ via central finite-difference Jacobians and partial-pivoted Gaussian elimination (converges to $\sim 10^{-15}$ residual at Mach `0.75`, `9000 m`).

---

## Project Structure

```text
airplane_aerodynamics/
├── CMakeLists.txt              # Library, CLI executable, and CTest configuration
├── include/
│   ├── constants.hpp           # Physical constants, unit conversions, smoothstep & Hermite
│   ├── vec3.hpp                # 3D vector math
│   ├── quaternion.hpp          # Unit quaternion (Body FRD <-> Inertial NED) & Euler helpers
│   ├── atmosphere.hpp          # US Standard Atmosphere 1976 interface
│   ├── aero.hpp                # BET strip/aircraft definitions, validation & aero solver API
│   ├── dynamics.hpp            # 6-DOF rigid-body state, propulsion & RK4 integrator API
│   └── trim.hpp                # Longitudinal level-flight trim solver API
├── src/
│   ├── atmosphere.cpp          # 7-layer ISA implementation
│   ├── aero.cpp                # Supersonic trainer geometry, fuselage & BET solver
│   ├── dynamics.cpp            # 6-DOF EOM, jet thrust model, RK4 stepping
│   ├── trim.cpp                # 3x3 Newton-Raphson trim solver
│   └── main.cpp                # Demo flight profile, autopilot, CLI & CSV telemetry export
├── tests/
│   └── test_aero.cpp           # Unit & physics invariant test suite (CTest)
├── scripts/
│   └── plot_telemetry.py       # Optional matplotlib telemetry visualizer
└── .github/workflows/ci.yml    # GitHub Actions CI (Linux + Windows)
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
| Angle of Attack ($\alpha$) | `atan2(velBody.z, velBody.x)` (nose above velocity vector) |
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
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build --output-on-failure -C Release
```

*(On Windows with MSYS2/MinGW + Ninja, you can pass `-G Ninja` to `cmake -S . -B build`.)*

### Run the Simulation
```bash
# Default 75-second demo (Trim -> Banked Turn -> Mach 1.27 Dash -> High-AoA Stall -> Recovery)
./build/airplane_sim

# Export 20 Hz telemetry to CSV
./build/airplane_sim --csv output/telemetry.csv

# Plot telemetry (requires matplotlib)
python scripts/plot_telemetry.py output/telemetry.csv --out output/flight_profile.png
```

### CLI Options
```text
--alt <meters>        Initial cruise altitude in meters (default: 9000)
--mach <value>        Initial cruise Mach number (default: 0.75)
--dt <seconds>        RK4 integration timestep (default: 0.005)
--duration <seconds>  Total simulation duration (default: 75)
--csv <path>          Export flight telemetry to a CSV file
--csv-dt <seconds>    Telemetry CSV sampling interval (default: 0.05)
--quiet               Suppress console telemetry table
-h, --help            Show help message
```

---

## Known Modeling Assumptions & Limitations

To keep the solver fast and self-contained, a few higher-order aerodynamic effects are intentionally simplified:
- **No wing-on-tail downwash ($\epsilon$)** or dynamic wake lag between the main wing and horizontal stabilator.
- **Zero fuselage pitching moment ($C_{m_\alpha}$)** — fuselage crossflow drag acts through the CG without a destabilizing nose moment arm.
- **Geopotential height approximation** — `sampleAtmosphere()` treats geometric altitude directly as geopotential altitude (negligible error within normal atmospheric flight altitudes).
- **Undamped Newton trim** — `solveLongitudinalTrim()` uses direct clamped Newton steps; it converges rapidly across standard cruise envelopes, though extreme low-speed/stall-edge operating points would benefit from a line search or Levenberg-Marquardt damping.

---

## Quick Glossary (For Non-Aerospace Readers)

- **6-DOF (Six Degrees of Freedom):** Motion in 3D translation ($x, y, z$) plus 3D rotation (roll, pitch, yaw).
- **Blade Element Theory (BET):** Slicing each wing/tail into strips, computing local airflow velocity (including rotation $\boldsymbol{\omega} \times \mathbf{r}$), and summing every strip's lift, drag, and torque about the center of gravity.
- **Trim:** Finding the exact angle of attack, elevator deflection, and throttle where all forces and pitching moments cancel out so the aircraft flies straight and level hands-off.
- **Wave Drag & Mach Tuck:** Near Mach 1, shock waves form over the wings and fuselage, causing a sharp drag spike (wave drag) and shifting the wing's lift center backward (Mach tuck), which pitches the nose down.
- **RK4 (4th-Order Runge-Kutta):** A classic numerical integrator that samples derivatives four times per timestep to keep the trajectory accurate over long simulations.
