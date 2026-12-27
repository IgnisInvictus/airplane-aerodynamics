#pragma once

#include <string>
#include <vector>

#include "atmosphere.hpp"
#include "constants.hpp"
#include "vec3.hpp"

namespace aero {

// ============================================================================
// Compressible Aerodynamics Helpers (Subsonic -> Transonic -> Supersonic)
// ============================================================================
double halfChordSweepFromQuarter(double quarterSweepRad, double cRoot,
                                 double cTip, double panelSpan);
double liftSlopeSubsonic(double mach, double ar, double halfChordSweepRad);
double liftSlopeSupersonic(double mach, double ar);
double compressibleLiftSlope(double mach, double ar, double halfChordSweepRad);
double computeStallMachScale(double mach);
double computeStripWaveDrag(double mach, double sweepRad, double thicknessRatio, double clMag);

// ============================================================================
// Blade Element Theory (BET) Surface Strip Definition & Aircraft Parameters
// ============================================================================
struct AeroStrip {
    Vec3 posACSubsonic;        // Subsonic aerodynamic center (~25% chord) relative to CG in FRD [m]
    Vec3 forwardDir;           // Unit vector toward leading edge (chord line) in FRD
    Vec3 upDir;                // Unit vector toward positive-lift normal in FRD

    double area = 0.0;         // Strip planform area S_i [m^2]
    double chord = 1.0;        // Local chord c_i [m]
    double aspectRatio = 4.0;  // Parent lifting surface aspect ratio
    double oswaldEff = 0.80;   // Span efficiency factor
    double thicknessRatio = 0.05; // t/c ratio
    double sweepRad = 0.0;     // Quarter-chord sweep angle Lambda_c/4 [rad]
    double sweepHalfChordRad = 0.0; // Half-chord sweep angle Lambda_c/2 [rad] (for DATCOM CL_alpha)
    double sweepSign = 0.0;    // Signed aft-sweep direction along spanAxis (+1 right, -1 left, 0 fin/unswept)

    double cl0 = 0.0;          // Zero-AoA lift coefficient (camber)
    double cm0 = 0.0;          // Zero-lift pitching moment coefficient about strip AC
    double cd0 = 0.010;        // Strip profile skin-friction drag coefficient
    double cn90 = 1.95;        // Separated flat-plate normal force coefficient at 90 deg AoA
    double alphaStallPos = 0.25;  // Positive stall transition midpoint [rad]
    double alphaStallNeg = -0.25; // Negative stall transition midpoint [rad]
    double stallBlendRate = 40.0; // Sigmoid transition steepness [1/rad]

    // Control surface deflection gains: delta_alpha = gain * control_rad
    double elevatorGain = 0.0;
    double aileronGain = 0.0;
    double rudderGain = 0.0;

    // Fraction of wing downwash angle seen at this strip (0 for wing/fin, >0 for tail)
    double downwashFactor = 0.0;
};

struct AeroStripCache {
    Vec3 spanAxis;
    double cosSweep = 1.0;
    double sinSweep = 0.0;
    double kInducedSub = 0.0;
};

struct AircraftParams {
    // Mass & Inertia Tensor (kg, kg*m^2) — light supersonic fighter/trainer (T-38/F-5 class)
    double mass = 5400.0;
    double ixx = 4800.0;
    double iyy = 26000.0;
    double izz = 29500.0;
    double ixz = 600.0;

    // Propulsion (Supersonic Afterburning Turbojet with First-Order Spool Lag)
    double maxThrustSL = 46000.0;    // Sea-level static max thrust [N]
    double thrustOffsetZ = 0.0;      // Engine vertical offset from CG (+Z = below CG) [m]
    double engineSpoolUpTau = 2.0;   // Spool-up lag time constant [s] (~4-6 s idle to full AB)
    double engineSpoolDownTau = 1.2; // Spool-down lag time constant [s]

    // Control Surface Actuator Dynamics (first-order lag + slew-rate limit)
    double actuatorTau = 0.05;                           // [s]
    double maxActuatorRateRadPerSec = degToRad(60.0);    // [rad/s]

    // Fuselage / Parasitic Body Aerodynamics (area-ruled supersonic fuselage)
    double fuselageRefArea = 1.55;      // Max fuselage cross-sectional area [m^2]
    double fuselageLength = 14.0;       // Fuselage length [m]
    double fuselageCd0 = 0.09;          // Subsonic fuselage zero-lift drag (ref: fuselageRefArea)
    double fuselageWaveCdPeak = 0.11;   // Peak area-ruled transonic body wave drag
    double fuselageCrossflowCd = 0.70;  // Slender-body crossflow drag coeff at high alpha/beta
    double fuselageMomentArmX = 1.8;    // Munk slender-body destabilizing moment arm ahead of CG [m]

    // Wing-on-tail wake geometry
    double tailMomentArmX = 4.65;       // Distance aft of wing AC for wake lag tau = l_t / V [m]
    double mainWingAspectRatio = 3.8;   // Reference wing aspect ratio

    // Discretized aerodynamic strips (Left/Right Wing, Left/Right Stabilator, Vertical Fin)
    std::vector<AeroStrip> strips;
    std::vector<AeroStripCache> stripCache;

    // Precompute invariant per-strip geometry & induced-drag constants
    void buildStripCache();

    // Build a symmetric T-38 / F-5-like supersonic aircraft discretized into BET strips
    static AircraftParams makeSupersonicTrainer();
};

struct ControlInputs {
    double throttle = 0.0;  // [0.0, 1.0]
    double elevator = 0.0;  // [rad] + = TE down (nose down)
    double aileron = 0.0;   // [rad] + = right roll command
    double rudder = 0.0;    // [rad] + = TE left (nose left)
};

struct Wrench {
    Vec3 force;   // [N]   in FRD Body Frame
    Vec3 moment;  // [N*m] in FRD Body Frame
};

struct AeroDiagnostics {
    Wrench wrench;
    double mach = 0.0;
    double dynamicPressure = 0.0; // [Pa]
    double totalLift = 0.0;       // [N] signed wind-axis lift (+ upward)
    double totalDrag = 0.0;       // [N] wind-axis drag (+ aft)
    double totalSideForce = 0.0;  // [N] signed wind-axis side force (+ right)
    double totalWaveDrag = 0.0;   // [N]
    double avgStallWeight = 0.0;
};

// ============================================================================
// Validation & BET + Compressible Supersonic Aerodynamics Solver
// ============================================================================
bool validateAircraftParams(const AircraftParams& p, std::string* errorOut = nullptr);

double computeSteadyDownwashRad(const Vec3& velAirBody,
                                const Atmosphere& atm,
                                const AircraftParams& p);

Wrench computeFuselageWrenchBody(const Vec3& velAirBody,
                                 const Atmosphere& atm,
                                 const AircraftParams& p,
                                 double& outWaveDragForce);

AeroDiagnostics computeAeroBET(const Vec3& velAirBody,
                               const Vec3& omegaBody,
                               const Atmosphere& atm,
                               const ControlInputs& ctrl,
                               const AircraftParams& p,
                               double tailDownwashRad = 0.0);

} // namespace aero
